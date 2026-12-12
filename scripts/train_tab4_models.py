"""Offline OECD-Compliant Training Pipeline for Bio-Impact Analyzer Tab 4 Models.

Downloads (with local caching) curated Therapeutics Data Commons (TDC) ADMET and
Toxicity datasets directly from Harvard Dataverse (avoiding legacy `pkg_resources`
dependency issues in PyTDC with setuptools >= 82), applies mandatory 3-stage
ChEMBL structure curation + Fourches post-desalt InChIKey deduplication BEFORE
splitting, evaluates every endpoint on paired 70/10/20 Bemis-Murcko Scaffold and
Zheng et al. (2026) Structural-Frontier splits with imbalanced-aware metrics and
Y-scrambling, fits Dual-Axis Applicability Domain gates, and serializes compact
offline `.joblib` bundles plus a Piir et al. (2018) 4-part OECD provenance manifest.

Wiki Traceability:
- wiki/qsar-modeling-and-oecd-principles.md
- wiki/applicability-domain-and-splitting.md
- wiki/scaffold-splits-admet-failures-2026.md
- wiki/chemical-structure-curation-rdkit.md
- wiki/molecular-ml-benchmarks-tdc-moleculenet.md
- wiki/admet-prediction-platforms.md
- wiki/herg-cardiotoxicity.md
- wiki/falcon-cano-herg-xgboost.md
- wiki/dili-hepatotoxicity.md
- wiki/mutagenicity-ames-and-toxicophores.md
- wiki/acute-toxicity-ld50-ghs-and-protox.md
- wiki/adverse-outcome-pathways-aop.md
- wiki/clinical-toxicity-clintox-and-sider.md
- wiki/off-target-prediction-sea-and-safety44.md
- wiki/bowes-2012-safety44-profiling.md
- wiki/wang-2016-improving-sea-target-prediction.md
- wiki/target-prediction-similarity-ml-2020.md
- wiki/drug-drug-interaction-prediction.md
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import hashlib
import json
import logging
import math
import os
from pathlib import Path
import platform
import sys
import time
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import joblib
import numpy as np
import pandas as pd
import requests
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors
from scipy.stats import spearmanr
from sklearn.metrics import (
    average_precision_score,
    balanced_accuracy_score,
    f1_score,
    matthews_corrcoef,
    mean_absolute_error,
    r2_score,
    roc_auc_score,
    root_mean_squared_error,
)
from sklearn.preprocessing import RobustScaler, StandardScaler
from xgboost import XGBClassifier, XGBRegressor

# Ensure repository root is importable when invoked as `python scripts/train_tab4_models.py`
REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from qsar.applicability_domain import DualAxisAD
from qsar.curation import curate_smiles, deduplicate_dataset
from qsar.features import (
    DESCRIPTOR_NAMES,
    check_topliss_costello,
    compute_morgan_fp,
    compute_rdkit_2d_descriptors,
    prune_collinear_descriptors,
)
from qsar.splitting import (
    scaffold_split,
    structural_frontier_split,
    y_scrambling_check,
)

RDLogger.DisableLog("rdApp.*")

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%H:%M:%S",
)
logger = logging.getLogger("train_tab4_models")

# ---------------------------------------------------------------------------
# TDC Harvard Dataverse IDs (extracted directly from PyTDC==1.1.15 metadata.py)
# and verified MoleculeNet DeepChem S3 fallback URLs.
# ---------------------------------------------------------------------------
DATAVERSE_BASE_URL = "https://dataverse.harvard.edu/api/access/datafile/"

TDC_DATAVERSE_IDS: Dict[str, int] = {
    # ADMET (11 endpoints)
    "caco2_wang": 4259569,
    "hia_hou": 4259591,
    "pgp_broccatelli": 4259597,
    "bbb_martins": 4259566,
    "vdss_lombardo": 4267387,
    "cyp2c9_veith": 4259577,
    "cyp2d6_veith": 4259580,
    "cyp3a4_veith": 4259582,
    "half_life_obach": 4266799,
    "clearance_microsome_az": 4266186,
    "clearance_hepatocyte_az": 4266187,
    # Toxicity (6 endpoints + CardioTox hERG supplement)
    "herg": 4259588,
    "herg_karim": 6822246,
    "dili": 4259585,
    "ames": 4259564,
    "ld50_zhu": 4267146,
    "tox21": 4259612,
    "clintox": 4259572,
}

MOLECULENET_FALLBACK_URLS: Dict[str, str] = {
    "bbb_martins": "https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/BBBP.csv",
    "tox21": "https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/tox21.csv.gz",
    "clintox": "https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/clintox.csv.gz",
}

TOX21_ASSAYS: Tuple[str, ...] = (
    "NR-AR",
    "NR-AR-LBD",
    "NR-AhR",
    "NR-Aromatase",
    "NR-ER",
    "NR-ER-LBD",
    "NR-PPAR-gamma",
    "SR-ARE",
    "SR-ATAD5",
    "SR-HSE",
    "SR-MMP",
    "SR-p53",
)

MODEL_VERSION = "tab4-v1.0.0"

# ---------------------------------------------------------------------------
# Endpoint Registry (17 output artifact bundles: 11 ADMET + 6 Toxicity)
# ---------------------------------------------------------------------------
ENDPOINT_SPECS: Dict[str, Dict[str, Any]] = {
    # --- ADMET: Absorption (3) ---
    "caco2_wang": {
        "subdir": "admet",
        "tdc_name": "caco2_wang",
        "display_name": "Caco-2 Permeability (Wang)",
        "category": "Absorption",
        "task_type": "regression",
        "units": "log10(cm/s)",
        "target_transform": "identity",
    },
    "hia_hou": {
        "subdir": "admet",
        "tdc_name": "hia_hou",
        "display_name": "Human Intestinal Absorption (Hou)",
        "category": "Absorption",
        "task_type": "classification",
        "units": "probability",
        "target_transform": "binary",
    },
    "pgp_broccatelli": {
        "subdir": "admet",
        "tdc_name": "pgp_broccatelli",
        "display_name": "P-glycoprotein Inhibition (Broccatelli)",
        "category": "Absorption",
        "task_type": "classification",
        "units": "probability",
        "target_transform": "binary",
    },
    # --- ADMET: Distribution (2) ---
    "bbb_martins": {
        "subdir": "admet",
        "tdc_name": "bbb_martins",
        "display_name": "Blood-Brain Barrier Penetration (Martins)",
        "category": "Distribution",
        "task_type": "classification",
        "units": "probability",
        "target_transform": "binary",
    },
    "vdss_lombardo": {
        "subdir": "admet",
        "tdc_name": "vdss_lombardo",
        "display_name": "Volume of Distribution at Steady State (Lombardo)",
        "category": "Distribution",
        "task_type": "regression",
        "units": "L/kg",
        "target_transform": "log10",
    },
    # --- ADMET: Metabolism / CYP450 (3) ---
    "cyp2c9_veith": {
        "subdir": "admet",
        "tdc_name": "cyp2c9_veith",
        "display_name": "CYP2C9 Inhibition (Veith)",
        "category": "Metabolism",
        "task_type": "classification",
        "units": "probability",
        "target_transform": "binary",
    },
    "cyp2d6_veith": {
        "subdir": "admet",
        "tdc_name": "cyp2d6_veith",
        "display_name": "CYP2D6 Inhibition (Veith)",
        "category": "Metabolism",
        "task_type": "classification",
        "units": "probability",
        "target_transform": "binary",
    },
    "cyp3a4_veith": {
        "subdir": "admet",
        "tdc_name": "cyp3a4_veith",
        "display_name": "CYP3A4 Inhibition (Veith)",
        "category": "Metabolism",
        "task_type": "classification",
        "units": "probability",
        "target_transform": "binary",
    },
    # --- ADMET: Excretion (3) ---
    "half_life_obach": {
        "subdir": "admet",
        "tdc_name": "half_life_obach",
        "display_name": "Elimination Half-Life (Obach)",
        "category": "Excretion",
        "task_type": "regression",
        "units": "hours",
        "target_transform": "log10",
    },
    "clearance_microsome_az": {
        "subdir": "admet",
        "tdc_name": "clearance_microsome_az",
        "display_name": "Microsomal Clearance (AstraZeneca)",
        "category": "Excretion",
        "task_type": "regression",
        "units": "uL/min/mg",
        "target_transform": "log10",
    },
    "clearance_hepatocyte_az": {
        "subdir": "admet",
        "tdc_name": "clearance_hepatocyte_az",
        "display_name": "Hepatocyte Clearance (AstraZeneca)",
        "category": "Excretion",
        "task_type": "regression",
        "units": "uL/min/10^6 cells",
        "target_transform": "log10",
    },
    # --- Toxicity (6) ---
    "herg": {
        "subdir": "toxicity",
        "tdc_name": "herg_karim",  # Merged with tdc 'herg' (<10 uM cutoff) via InChIKey dedup
        "display_name": "hERG Potassium Channel Blockade (IC50 <= 10 uM)",
        "category": "Cardiotoxicity",
        "task_type": "classification",
        "units": "probability",
        "target_transform": "binary",
        "special": "herg_mbds_ise",
    },
    "dili": {
        "subdir": "toxicity",
        "tdc_name": "dili",
        "display_name": "Drug-Induced Liver Injury (DILIrank/DILIst)",
        "category": "Hepatotoxicity",
        "task_type": "classification",
        "units": "probability",
        "target_transform": "binary",
    },
    "ames": {
        "subdir": "toxicity",
        "tdc_name": "ames",
        "display_name": "Ames Bacterial Mutagenicity (Xu/Hansen)",
        "category": "Genotoxicity",
        "task_type": "classification",
        "units": "probability",
        "target_transform": "binary",
    },
    "ld50_zhu": {
        "subdir": "toxicity",
        "tdc_name": "ld50_zhu",
        "display_name": "Acute Oral Toxicity LD50 (Zhu)",
        "category": "Acute Toxicity",
        "task_type": "regression",
        "units": "-log10(mol/kg)",
        "target_transform": "neg_log10_mol_per_kg",
        "special": "ld50_analog_index",
    },
    "tox21": {
        "subdir": "toxicity",
        "tdc_name": "tox21",
        "display_name": "Tox21 12-Pathway AOP Panel (7 NR + 5 SR)",
        "category": "AOP / Nuclear Receptor & Stress Response",
        "task_type": "classification",
        "units": "probability",
        "target_transform": "binary",
        "special": "tox21_panel",
    },
    "clintox": {
        "subdir": "toxicity",
        "tdc_name": "clintox",
        "display_name": "Clinical Trial Toxicity (ClinTox CT_TOX)",
        "category": "Clinical Toxicity",
        "task_type": "classification",
        "units": "probability",
        "target_transform": "binary",
    },
}


# ---------------------------------------------------------------------------
# Dataset Download & Loading Utilities (Harvard Dataverse + MoleculeNet fallback)
# ---------------------------------------------------------------------------
def download_tdc_file(tdc_name: str, cache_dir: Path, timeout: int = 90) -> Path:
    """Download a TDC `.tab` dataset directly from Harvard Dataverse with local caching."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    target_path = cache_dir / f"{tdc_name}.tab"
    if target_path.exists() and target_path.stat().st_size > 200:
        return target_path

    fid = TDC_DATAVERSE_IDS.get(tdc_name)
    if fid is not None:
        url = f"{DATAVERSE_BASE_URL}{fid}"
        logger.info("Downloading TDC '%s' (Dataverse ID %d) -> %s", tdc_name, fid, target_path)
        try:
            resp = requests.get(url, timeout=timeout)
            resp.raise_for_status()
            if len(resp.content) < 200 or b"Service Unavailable" in resp.content[:512]:
                raise RuntimeError(f"Dataverse returned invalid/unavailable payload for {tdc_name}")
            target_path.write_bytes(resp.content)
            return target_path
        except Exception as exc:
            logger.warning("Dataverse download failed for '%s': %s", tdc_name, exc)

    # Verified MoleculeNet fallback for supported endpoints
    fallback_url = MOLECULENET_FALLBACK_URLS.get(tdc_name)
    if fallback_url is not None:
        fb_ext = ".csv.gz" if fallback_url.endswith(".gz") else ".csv"
        fb_path = cache_dir / f"{tdc_name}_moleculenet{fb_ext}"
        logger.info("Falling back to MoleculeNet URL for '%s': %s", tdc_name, fallback_url)
        resp = requests.get(fallback_url, timeout=timeout)
        resp.raise_for_status()
        fb_path.write_bytes(resp.content)
        return fb_path

    raise RuntimeError(f"Unable to download dataset '{tdc_name}' from Dataverse or fallback URL.")


def _detect_smiles_and_target_cols(
    df: pd.DataFrame, endpoint: str
) -> Tuple[str, Optional[str]]:
    """Detect SMILES and target column names across TDC `.tab` and MoleculeNet `.csv` schemas."""
    smiles_candidates = ["Drug", "X", "smiles", "SMILES"]
    smiles_col = next((c for c in smiles_candidates if c in df.columns), None)
    if smiles_col is None:
        raise ValueError(f"Could not locate SMILES column in {endpoint}: {list(df.columns)}")

    if endpoint == "tox21":
        return smiles_col, None

    if endpoint == "clintox" and "CT_TOX" in df.columns:
        return smiles_col, "CT_TOX"
    if endpoint == "bbb_martins" and "p_np" in df.columns:
        return smiles_col, "p_np"

    for cand in ("Y", "y", "label", "target"):
        if cand in df.columns:
            return smiles_col, cand

    raise ValueError(f"Could not locate target column in {endpoint}: {list(df.columns)}")


def load_raw_dataset(endpoint: str, cache_dir: Path) -> Tuple[pd.DataFrame, str, Optional[str], Dict[str, Any]]:
    """Load raw TDC DataFrame(s) for an endpoint.

    For `herg`, merges TDC `herg` (Wang et al. <10 uM) and `herg_karim` (CardioTox <10 uM)
    prior to post-desalt InChIKey deduplication for broader chemical-space coverage.
    """
    spec = ENDPOINT_SPECS[endpoint]
    if endpoint == "herg":
        p_karim = download_tdc_file("herg_karim", cache_dir)
        p_herg = download_tdc_file("herg", cache_dir)
        df_k = pd.read_csv(p_karim, sep="\t")
        df_h = pd.read_csv(p_herg, sep="\t")
        sc_k, tc_k = _detect_smiles_and_target_cols(df_k, "herg_karim")
        sc_h, tc_h = _detect_smiles_and_target_cols(df_h, "herg")
        df = pd.concat(
            [
                df_k[[sc_k, tc_k]].rename(columns={sc_k: "smiles", tc_k: "y"}),
                df_h[[sc_h, tc_h]].rename(columns={sc_h: "smiles", tc_h: "y"}),
            ],
            ignore_index=True,
        )
        source_meta = {
            "source_datasets": ["TDC herg_karim (CardioTox <10 uM)", "TDC herg (Wang <10 uM)"],
            "dataverse_file_ids": [TDC_DATAVERSE_IDS["herg_karim"], TDC_DATAVERSE_IDS["herg"]],
        }
        return df, "smiles", "y", source_meta

    tdc_name = spec["tdc_name"]
    path = download_tdc_file(tdc_name, cache_dir)
    if path.suffix == ".tab":
        df = pd.read_csv(path, sep="\t")
    else:
        df = pd.read_csv(path)
    smiles_col, target_col = _detect_smiles_and_target_cols(df, endpoint)
    source_meta = {
        "source_datasets": [f"TDC {tdc_name}"],
        "dataverse_file_ids": [TDC_DATAVERSE_IDS.get(tdc_name)],
    }
    return df, smiles_col, target_col, source_meta


# ---------------------------------------------------------------------------
# Curated Dataset Caching & Mandatory Post-Desalt InChIKey Deduplication
# ---------------------------------------------------------------------------
def _curate_single_endpoint_worker(
    endpoint: str,
    cache_dir_str: str,
    task_type: str,
) -> Tuple[str, str, Dict[str, Any]]:
    """ProcessPool worker running mandatory `qsar.curation.deduplicate_dataset`."""
    cache_dir = Path(cache_dir_str)
    curated_dir = cache_dir / "curated"
    curated_dir.mkdir(parents=True, exist_ok=True)
    csv_path = curated_dir / f"{endpoint}.csv"
    stats_path = curated_dir / f"{endpoint}.stats.json"

    df_raw, smiles_col, target_col, source_meta = load_raw_dataset(endpoint, cache_dir)
    sig_str = f"{endpoint}:{len(df_raw)}:{smiles_col}:{target_col}:{task_type}"
    sig_hash = hashlib.sha256(sig_str.encode("utf-8")).hexdigest()[:16]

    if csv_path.exists() and stats_path.exists():
        try:
            saved_stats = json.loads(stats_path.read_text(encoding="utf-8"))
            if saved_stats.get("_cache_sig") == sig_hash:
                saved_stats.update(source_meta)
                return endpoint, str(csv_path), saved_stats
        except Exception:
            pass

    assert target_col is not None
    curated_df, stats = deduplicate_dataset(
        df_raw[[smiles_col, target_col]].rename(columns={smiles_col: "smiles", target_col: "y"}),
        smiles_col="smiles",
        target_col="y",
        task_type=task_type,
        reject_score_6=True,
    )
    if task_type == "classification":
        curated_df["y"] = pd.to_numeric(curated_df["y"], errors="coerce").astype(int)
    else:
        curated_df["y"] = pd.to_numeric(curated_df["y"], errors="coerce").astype(float)

    keep_cols = ["standardized_smiles", "inchikey", "inchikey_connectivity", "y"]
    curated_df[keep_cols].to_csv(csv_path, index=False)

    stats["_cache_sig"] = sig_hash
    stats.update(source_meta)
    stats_path.write_text(json.dumps(stats, indent=2), encoding="utf-8")
    return endpoint, str(csv_path), stats


def _curate_smiles_chunk(smiles_list: List[str]) -> List[Tuple[bool, bool, str, str, str, bool]]:
    """Worker helper to curate a chunk of SMILES via `qsar.curation.curate_smiles`."""
    out: List[Tuple[bool, bool, str, str, str, bool]] = []
    for smi in smiles_list:
        c = curate_smiles(smi, reject_score_6=True)
        out.append(
            (
                c.is_valid,
                c.exclude_flag,
                c.standardized_smiles,
                c.inchikey,
                c.inchikey_connectivity,
                c.salts_stripped,
            )
        )
    return out


def curate_tox21_panel(
    cache_dir: Path, max_workers: int = 4
) -> Tuple[Dict[str, pd.DataFrame], Dict[str, Dict[str, Any]], Dict[str, Any]]:
    """Curate Tox21 shared SMILES once via 3-stage ChEMBL pipeline and Fourches-deduplicate
    each of the 12 assays on post-desalt Standard InChIKey BEFORE any train/val/test split.
    """
    curated_dir = cache_dir / "curated"
    curated_dir.mkdir(parents=True, exist_ok=True)
    panel_csv = curated_dir / "tox21_curated_base.csv"
    panel_meta_path = curated_dir / "tox21_curated_base.stats.json"

    df_raw, smiles_col, _, source_meta = load_raw_dataset("tox21", cache_dir)
    sig_hash = hashlib.sha256(f"tox21:{len(df_raw)}:{smiles_col}".encode("utf-8")).hexdigest()[:16]

    base_df: Optional[pd.DataFrame] = None
    base_stats: Dict[str, Any] = {}
    if panel_csv.exists() and panel_meta_path.exists():
        try:
            saved = json.loads(panel_meta_path.read_text(encoding="utf-8"))
            if saved.get("_cache_sig") == sig_hash:
                base_df = pd.read_csv(panel_csv)
                base_stats = saved
        except Exception:
            base_df = None

    if base_df is None:
        raw_smiles = ["" if pd.isna(s) else str(s) for s in df_raw[smiles_col].tolist()]
        n_total = len(raw_smiles)
        n_chunks = max(1, min(max_workers, 6))
        chunk_size = math.ceil(n_total / n_chunks)
        chunks = [raw_smiles[i : i + chunk_size] for i in range(0, n_total, chunk_size)]

        results: List[Tuple[bool, bool, str, str, str, bool]] = []
        if n_chunks > 1:
            with ProcessPoolExecutor(max_workers=n_chunks) as ex:
                for chunk_res in ex.map(_curate_smiles_chunk, chunks):
                    results.extend(chunk_res)
        else:
            results = _curate_smiles_chunk(raw_smiles)

        valid_mask = [r[0] and bool(r[3]) for r in results]
        n_excl = sum(1 for r in results if r[1])
        n_invalid = sum(1 for ok in valid_mask if not ok)
        n_salts = sum(1 for r in results if r[0] and bool(r[3]) and r[5])

        work_df = df_raw.copy()
        work_df["standardized_smiles"] = [r[2] for r in results]
        work_df["inchikey"] = [r[3] for r in results]
        work_df["inchikey_connectivity"] = [r[4] for r in results]
        work_df["salts_stripped"] = [r[5] for r in results]
        base_df = work_df[valid_mask].reset_index(drop=True)

        base_stats = {
            "_cache_sig": sig_hash,
            "n_input_raw_compounds": n_total,
            "n_valid_before_dedup": int(len(base_df)),
            "n_invalid_dropped": int(n_invalid),
            "n_excluded_inorganic_organometallic": int(n_excl),
            "n_salts_stripped": int(n_salts),
            "pipeline_backend": "chembl_structure_pipeline",
        }
        base_df.to_csv(panel_csv, index=False)
        panel_meta_path.write_text(json.dumps(base_stats, indent=2), encoding="utf-8")

    # Apply exact Fourches post-desalt InChIKey deduplication (majority vote; exact ties dropped)
    # independently for each of the 12 Tox21 assays.
    assay_dfs: Dict[str, pd.DataFrame] = {}
    assay_stats: Dict[str, Dict[str, Any]] = {}
    for assay in TOX21_ASSAYS:
        if assay not in base_df.columns:
            raise ValueError(f"Expected Tox21 assay column '{assay}' not found in dataset.")
        sub = base_df[base_df[assay].notna()].copy()
        sub["y"] = pd.to_numeric(sub[assay], errors="coerce")
        sub = sub[sub["y"].notna()].copy()
        sub["y"] = sub["y"].astype(int)

        dedup_rows: List[Dict[str, Any]] = []
        n_dup_groups = 0
        n_dup_removed = 0
        n_ties = 0
        for _, grp in sub.groupby("inchikey", sort=False):
            n_g = len(grp)
            parent_rows = grp[grp["salts_stripped"] == False]  # noqa: E712
            rep = (parent_rows.iloc[0] if len(parent_rows) > 0 else grp.iloc[0])
            if n_g == 1:
                dedup_rows.append(
                    {
                        "standardized_smiles": rep["standardized_smiles"],
                        "inchikey": rep["inchikey"],
                        "inchikey_connectivity": rep["inchikey_connectivity"],
                        "y": int(rep["y"]),
                    }
                )
                continue
            n_dup_groups += 1
            counts = grp["y"].value_counts()
            if len(counts) > 1 and int(counts.iloc[0]) == int(counts.iloc[1]):
                n_ties += 1
                n_dup_removed += n_g
                continue
            dedup_rows.append(
                {
                    "standardized_smiles": rep["standardized_smiles"],
                    "inchikey": rep["inchikey"],
                    "inchikey_connectivity": rep["inchikey_connectivity"],
                    "y": int(counts.index[0]),
                }
            )
            n_dup_removed += n_g - 1

        adf = pd.DataFrame(dedup_rows)
        pos_n = int((adf["y"] == 1).sum())
        neg_n = int((adf["y"] == 0).sum())
        assay_dfs[assay] = adf
        assay_stats[assay] = {
            "n_input_assay_labeled": int(df_raw[assay].notna().sum()),
            "n_valid_before_dedup": int(len(sub)),
            "n_duplicate_groups": int(n_dup_groups),
            "n_duplicate_rows_removed": int(n_dup_removed),
            "n_ties_dropped": int(n_ties),
            "n_output": int(len(adf)),
            "positive_count": pos_n,
            "negative_count": neg_n,
            "positive_rate": round(pos_n / max(len(adf), 1), 4),
            "imbalance_ratio": round(max(pos_n, neg_n) / max(min(pos_n, neg_n), 1), 2),
            "dedup_key": "inchikey",
            "pipeline_backend": base_stats.get("pipeline_backend", "chembl_structure_pipeline"),
        }

    return assay_dfs, assay_stats, {**base_stats, **source_meta}


# ---------------------------------------------------------------------------
# Feature Computation, Leak-Free Transform & Target Transforms
# ---------------------------------------------------------------------------
def _featurize_chunk_worker(
    args: Tuple[List[str], int, int]
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """ProcessPool worker for batch Morgan + RDKit 2D descriptor computation."""
    smiles_chunk, radius, nbits = args
    n = len(smiles_chunk)
    n_desc = len(DESCRIPTOR_NAMES)
    morgan = np.zeros((n, nbits), dtype=np.uint8)
    physchem = np.full((n, n_desc), np.nan, dtype=np.float32)
    mws = np.zeros(n, dtype=np.float32)

    for i, smi in enumerate(smiles_chunk):
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        morgan[i] = compute_morgan_fp(mol, radius=radius, nbits=nbits)
        physchem[i] = compute_rdkit_2d_descriptors(mol, descriptor_names=DESCRIPTOR_NAMES)
        mws[i] = float(Descriptors.MolWt(mol))
    return morgan, physchem, mws


def compute_raw_features(
    smiles_list: Sequence[str],
    radius: int = 2,
    nbits: int = 2048,
    max_workers: int = 6,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute ECFP4 uint8 bits, raw RDKit 2D descriptors float32, and MW array."""
    n = len(smiles_list)
    smi_list = list(smiles_list)
    if n >= 2000 and max_workers > 1:
        n_workers = min(max_workers, os.cpu_count() or 1, 6)
        chunk_sz = math.ceil(n / n_workers)
        tasks = [
            (smi_list[i : i + chunk_sz], radius, nbits)
            for i in range(0, n, chunk_sz)
        ]
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            parts = list(ex.map(_featurize_chunk_worker, tasks))
        morgan = np.vstack([p[0] for p in parts])
        physchem = np.vstack([p[1] for p in parts])
        mws = np.concatenate([p[2] for p in parts])
        return morgan, physchem, mws

    return _featurize_chunk_worker((smi_list, radius, nbits))


def fit_descriptor_preprocessor(
    physchem_train: np.ndarray,
    collinearity_r2: float = 0.8,
) -> Tuple[np.ndarray, List[int], RobustScaler, np.ndarray]:
    """Fit median imputation, Dearden collinearity pruning (r^2 > 0.8), and RobustScaler
    STRICTLY on the training fold to prevent data leakage.
    """
    train_arr = np.asarray(physchem_train, dtype=np.float64)
    # Replace non-finite values with NaN before computing column medians
    train_arr = np.where(np.isfinite(train_arr), train_arr, np.nan)
    with np.errstate(all="ignore"):
        medians = np.nanmedian(train_arr, axis=0)
    medians = np.where(np.isfinite(medians), medians, 0.0).astype(np.float32)

    imputed_full = np.where(np.isfinite(train_arr), train_arr, medians[None, :])
    selected_indices = prune_collinear_descriptors(
        imputed_full.astype(np.float32), threshold_r2=collinearity_r2
    )
    if not selected_indices:
        selected_indices = list(range(train_arr.shape[1]))

    selected_train = imputed_full[:, selected_indices]
    scaler = RobustScaler()
    scaled_train = scaler.fit_transform(selected_train)
    scaled_train = np.clip(np.nan_to_num(scaled_train, nan=0.0, posinf=0.0, neginf=0.0), -1e6, 1e6).astype(
        np.float32
    )
    return medians, selected_indices, scaler, scaled_train


def transform_features(
    morgan_bits: np.ndarray,
    physchem_raw: np.ndarray,
    desc_medians: np.ndarray,
    selected_indices: Sequence[int],
    desc_scaler: RobustScaler,
) -> np.ndarray:
    """Transform (morgan_bits, physchem_raw) into model input matrix X using train-fitted preprocessors."""
    arr = np.asarray(physchem_raw, dtype=np.float64)
    arr = np.where(np.isfinite(arr), arr, desc_medians[None, :])
    sel = arr[:, list(selected_indices)]
    scaled = desc_scaler.transform(sel)
    scaled = np.clip(np.nan_to_num(scaled, nan=0.0, posinf=0.0, neginf=0.0), -1e6, 1e6).astype(np.float32)
    return np.hstack([morgan_bits.astype(np.float32), scaled]).astype(np.float32)


def apply_target_transform(y: np.ndarray, transform: str) -> np.ndarray:
    arr = np.asarray(y, dtype=np.float64)
    if transform == "log10":
        return np.log10(np.clip(arr, 1e-6, None))
    if transform == "log1p":
        return np.log1p(np.clip(arr, 0.0, None))
    return arr


def invert_target_transform(y_t: np.ndarray, transform: str) -> np.ndarray:
    arr = np.asarray(y_t, dtype=np.float64)
    if transform == "log10":
        return np.power(10.0, np.clip(arr, -10.0, 10.0))
    if transform == "log1p":
        return np.expm1(np.clip(arr, -10.0, 20.0))
    return arr


# ---------------------------------------------------------------------------
# Metrics, Threshold Tuning & Model Builders
# ---------------------------------------------------------------------------
def tune_classification_threshold(y_val: np.ndarray, p_val: np.ndarray) -> float:
    """Select probability threshold on validation fold maximizing balanced accuracy / MCC."""
    if len(np.unique(y_val)) < 2:
        return 0.5
    pos_rate = float(np.mean(y_val == 1))
    if pos_rate < 0.15:
        grid = np.linspace(0.05, 0.60, 45)
    else:
        grid = np.linspace(0.15, 0.85, 36)
    best_thr = 0.5
    best_score = -1.0
    for thr in grid:
        preds = (p_val >= thr).astype(int)
        bacc = balanced_accuracy_score(y_val, preds)
        mcc = matthews_corrcoef(y_val, preds)
        score = 0.6 * bacc + 0.4 * ((mcc + 1.0) / 2.0)
        if score > best_score:
            best_score = score
            best_thr = float(thr)
    return round(best_thr, 4)


def compute_classification_metrics(
    y_true: np.ndarray,
    y_prob: np.ndarray,
    threshold: float = 0.5,
) -> Dict[str, Any]:
    y_t = np.asarray(y_true, dtype=int)
    y_p = np.asarray(y_prob, dtype=float)
    y_hat = (y_p >= threshold).astype(int)
    n_pos = int((y_t == 1).sum())
    n_neg = int((y_t == 0).sum())

    tp = int(((y_t == 1) & (y_hat == 1)).sum())
    tn = int(((y_t == 0) & (y_hat == 0)).sum())
    fp = int(((y_t == 0) & (y_hat == 1)).sum())
    fn = int(((y_t == 1) & (y_hat == 0)).sum())

    se = tp / max(tp + fn, 1)
    sp = tn / max(tn + fp, 1)

    if len(np.unique(y_t)) >= 2:
        roc = float(roc_auc_score(y_t, y_p))
        prc = float(average_precision_score(y_t, y_p))
        bacc = float(balanced_accuracy_score(y_t, y_hat))
        mcc = float(matthews_corrcoef(y_t, y_hat))
        f1 = float(f1_score(y_t, y_hat, zero_division=0))
    else:
        roc = float("nan")
        prc = float("nan")
        bacc = float("nan")
        mcc = 0.0
        f1 = 0.0

    return {
        "roc_auc": round(roc, 4) if math.isfinite(roc) else None,
        "prc_auc": round(prc, 4) if math.isfinite(prc) else None,
        "mcc": round(mcc, 4) if math.isfinite(mcc) else None,
        "balanced_accuracy": round(bacc, 4) if math.isfinite(bacc) else None,
        "f1": round(f1, 4),
        "sensitivity": round(se, 4),
        "specificity": round(sp, 4),
        "threshold": round(float(threshold), 4),
        "n_test": int(len(y_t)),
        "n_pos_test": n_pos,
        "n_neg_test": n_neg,
        "positive_rate_test": round(n_pos / max(len(y_t), 1), 4),
    }


def compute_regression_metrics(
    y_true_raw: np.ndarray,
    y_pred_transformed: np.ndarray,
    target_transform: str,
) -> Dict[str, Any]:
    yt_t = apply_target_transform(y_true_raw, target_transform)
    yp_t = np.asarray(y_pred_transformed, dtype=float)
    mae_t = float(mean_absolute_error(yt_t, yp_t))
    rmse_t = float(root_mean_squared_error(yt_t, yp_t))
    r2_t = float(r2_score(yt_t, yp_t)) if len(yt_t) > 1 else float("nan")
    sp_res = spearmanr(yt_t, yp_t)
    rho = float(sp_res.statistic) if sp_res.statistic is not None and math.isfinite(sp_res.statistic) else 0.0

    out: Dict[str, Any] = {
        "mae": round(mae_t, 4),
        "rmse": round(rmse_t, 4),
        "spearman": round(rho, 4),
        "r2": round(r2_t, 4) if math.isfinite(r2_t) else None,
        "n_test": int(len(yt_t)),
        "metric_scale": target_transform,
    }
    if target_transform in ("log10", "log1p"):
        yp_raw = invert_target_transform(yp_t, target_transform)
        out["mae_raw_units"] = round(float(mean_absolute_error(y_true_raw, yp_raw)), 4)
        out["rmse_raw_units"] = round(float(root_mean_squared_error(y_true_raw, yp_raw)), 4)
    return out


def build_xgb_model(
    task_type: str,
    n_samples: int,
    y_train: Optional[np.ndarray],
    mode: str,
    seed: int,
    is_tox21: bool = False,
) -> Any:
    """Construct compact, fast XGBoost estimator calibrated for <5 ms/model inference."""
    if mode == "quick":
        n_est = 60
        max_depth = 5
    elif is_tox21:
        n_est = 120
        max_depth = 5
    elif n_samples > 5000:
        n_est = 160
        max_depth = 6
    else:
        n_est = 180
        max_depth = 6

    common = dict(
        n_estimators=n_est,
        max_depth=max_depth,
        learning_rate=0.06,
        subsample=0.8,
        colsample_bytree=0.5,
        min_child_weight=3,
        reg_lambda=2.0,
        tree_method="hist",
        n_jobs=-1,
        random_state=seed,
        verbosity=0,
    )

    if task_type == "classification":
        spw = 1.0
        if y_train is not None:
            pos = int((y_train == 1).sum())
            neg = int((y_train == 0).sum())
            if pos > 0 and neg > 0:
                spw = float(np.clip(neg / pos, 0.25, 20.0))
        return XGBClassifier(
            **common,
            scale_pos_weight=spw,
            eval_metric="logloss",
        )

    return XGBRegressor(**common, objective="reg:squarederror")


def fit_mbds_herg_ensemble(
    X_train: np.ndarray,
    y_train: np.ndarray,
    mode: str,
    seed: int,
) -> List[XGBClassifier]:
    """Train Multiple Balanced Data Sampling (MBDS) XGBoost ensemble per Falcón-Cano et al. (2025).

    Partitions majority class into K balanced subsets (5 <= K <= 15 based on IR,
    or K=7 stratified balanced bags when near-balanced) each paired with minority
    samples, yielding diverse balanced base classifiers for ISE-map consensus scoring.
    """
    rng = np.random.default_rng(seed)
    pos_idx = np.where(y_train == 1)[0]
    neg_idx = np.where(y_train == 0)[0]

    if len(pos_idx) <= len(neg_idx):
        min_idx, maj_idx = pos_idx, neg_idx
    else:
        min_idx, maj_idx = neg_idx, pos_idx

    ir = len(maj_idx) / max(len(min_idx), 1)
    if mode == "quick":
        n_bags = 5
    else:
        n_bags = int(np.clip(round(ir), 7, 15)) if ir > 1.5 else 7

    n_est = 60 if mode == "quick" else 140
    models: List[XGBClassifier] = []

    perm_maj = rng.permutation(maj_idx)
    if ir >= 2.0:
        maj_chunks = np.array_split(perm_maj, n_bags)
    else:
        maj_chunks = []
        bag_size = min(len(min_idx), max(int(0.8 * len(maj_idx)), 1))
        for _ in range(n_bags):
            maj_chunks.append(rng.choice(maj_idx, size=bag_size, replace=False))

    for bag_i in range(n_bags):
        if ir >= 2.0:
            sel_min = min_idx
            sel_maj = maj_chunks[bag_i]
        else:
            bag_size = min(len(min_idx), len(maj_chunks[bag_i]))
            sel_min = rng.choice(min_idx, size=bag_size, replace=False)
            sel_maj = maj_chunks[bag_i][:bag_size]

        bag_idx = np.concatenate([sel_min, sel_maj])
        rng.shuffle(bag_idx)
        clf = XGBClassifier(
            n_estimators=n_est,
            max_depth=6,
            learning_rate=0.08,
            subsample=0.85,
            colsample_bytree=0.5,
            min_child_weight=2,
            reg_lambda=1.5,
            scale_pos_weight=1.0,
            tree_method="hist",
            n_jobs=-1,
            random_state=seed + bag_i * 17,
            eval_metric="logloss",
            verbosity=0,
        )
        clf.fit(X_train[bag_idx], y_train[bag_idx])
        clf.set_params(n_jobs=1)  # Fast single-row inference without OpenMP overhead
        models.append(clf)

    return models


def predict_mbds_proba(models: Sequence[XGBClassifier], X: np.ndarray) -> np.ndarray:
    probs = np.mean([m.predict_proba(X)[:, 1] for m in models], axis=0)
    return np.asarray(probs, dtype=float)


def fit_ise_map_calibration(
    physchem_raw: np.ndarray,
    desc_medians: np.ndarray,
    selected_indices: Sequence[int],
    seed: int = 42,
    max_ref_rows: int = 5000,
) -> Dict[str, Any]:
    """Calibrate Isometric Stratified Ensemble (ISE) map ADL 0-7 Euclidean distance thresholds
    (Falcón-Cano et al., 2025; wiki/falcon-cano-herg-xgboost.md).
    """
    arr = np.asarray(physchem_raw, dtype=np.float64)
    arr = np.where(np.isfinite(arr), arr, desc_medians[None, :])
    sel = arr[:, list(selected_indices)]

    ise_scaler = StandardScaler()
    z_all = ise_scaler.fit_transform(sel)
    z_all = np.clip(np.nan_to_num(z_all, nan=0.0, posinf=0.0, neginf=0.0), -1e2, 1e2).astype(np.float32)

    # Keep representative reference set so NN Euclidean query runs in < 2 ms offline
    rng = np.random.default_rng(seed)
    if len(z_all) > max_ref_rows:
        keep = np.sort(rng.choice(len(z_all), size=max_ref_rows, replace=False))
        ise_train_desc = z_all[keep]
    else:
        ise_train_desc = z_all

    # Compute leave-one-out 1-NN Euclidean distances on a subsample (up to 1500) to calibrate ADL 0..7 edges
    sample_n = min(len(ise_train_desc), 1500)
    sample_idx = rng.choice(len(ise_train_desc), size=sample_n, replace=False)
    sample_pts = ise_train_desc[sample_idx]
    # Vectorized squared Euclidean distances against ise_train_desc
    a2 = np.sum(sample_pts * sample_pts, axis=1, keepdims=True)
    b2 = np.sum(ise_train_desc * ise_train_desc, axis=1, keepdims=True).T
    d2 = np.maximum(a2 + b2 - 2.0 * (sample_pts @ ise_train_desc.T), 0.0)
    # Mask self-distances
    d2[np.arange(sample_n), sample_idx] = np.inf
    nn1_dists = np.sqrt(np.min(d2, axis=1))

    # 7 quantile edges on raw scaled Euclidean distance -> np.searchsorted(edges, d_min) maps into ADL 0..7
    # Matches toxicity/herg.py `_compute_ise_adl` Euclidean norm `np.linalg.norm(train_arr - q_scaled, axis=1)`.
    quantiles = [0.20, 0.35, 0.50, 0.65, 0.80, 0.90, 0.97]
    edges = np.quantile(nn1_dists, quantiles).astype(np.float32)
    # Enforce strictly non-decreasing finite edges
    for i in range(1, len(edges)):
        if edges[i] <= edges[i - 1]:
            edges[i] = edges[i - 1] + 1e-4

    return {
        "ise_scaler": ise_scaler,
        "ise_train_desc": ise_train_desc,
        "ise_adl_edges": edges.tolist(),
        "ise_descriptor_indices": [int(i) for i in selected_indices],
    }


# ---------------------------------------------------------------------------
# Split Evaluation & External AD Validation (OECD Principles 3 & 4)
# ---------------------------------------------------------------------------
def evaluate_single_split(
    split_name: str,
    train_idx: np.ndarray,
    val_idx: np.ndarray,
    test_idx: np.ndarray,
    morgan: np.ndarray,
    physchem: np.ndarray,
    y_raw: np.ndarray,
    smiles_list: Sequence[str],
    inchikeys: Sequence[str],
    task_type: str,
    target_transform: str,
    mode: str,
    seed: int,
    is_herg_mbds: bool = False,
    is_tox21: bool = False,
    run_ad_validation: bool = False,
) -> Tuple[Dict[str, Any], float, Optional[Dict[str, Any]]]:
    """Train on train_idx, tune threshold on val_idx, evaluate on held-out test_idx."""
    medians, sel_idx, scaler, _ = fit_descriptor_preprocessor(physchem[train_idx])
    X_tr = transform_features(morgan[train_idx], physchem[train_idx], medians, sel_idx, scaler)
    X_va = transform_features(morgan[val_idx], physchem[val_idx], medians, sel_idx, scaler)
    X_te = transform_features(morgan[test_idx], physchem[test_idx], medians, sel_idx, scaler)

    threshold = 0.5
    if task_type == "classification":
        y_tr = y_raw[train_idx].astype(int)
        y_va = y_raw[val_idx].astype(int)
        y_te = y_raw[test_idx].astype(int)

        if is_herg_mbds:
            ens = fit_mbds_herg_ensemble(X_tr, y_tr, mode=mode, seed=seed)
            p_va = predict_mbds_proba(ens, X_va)
            p_te = predict_mbds_proba(ens, X_te)
        else:
            model = build_xgb_model("classification", len(y_tr), y_tr, mode=mode, seed=seed, is_tox21=is_tox21)
            model.fit(X_tr, y_tr)
            p_va = model.predict_proba(X_va)[:, 1]
            p_te = model.predict_proba(X_te)[:, 1]

        threshold = tune_classification_threshold(y_va, p_va)
        metrics = compute_classification_metrics(y_te, p_te, threshold=threshold)
        test_preds = p_te
    else:
        y_tr_t = apply_target_transform(y_raw[train_idx], target_transform)
        model = build_xgb_model("regression", len(y_tr_t), None, mode=mode, seed=seed)
        model.fit(X_tr, y_tr_t)
        pred_te_t = model.predict(X_te)
        metrics = compute_regression_metrics(y_raw[test_idx], pred_te_t, target_transform)
        test_preds = pred_te_t

    ad_val_summary: Optional[Dict[str, Any]] = None
    if run_ad_validation:
        ad_split = DualAxisAD().fit(
            morgan[train_idx],
            physchem[train_idx],
            inchikeys=[inchikeys[i] for i in train_idx],
            smiles=[smiles_list[i] for i in train_idx],
            random_state=seed,
        )
        # Evaluate AD calibration on up to 500 deterministic test molecules for speed
        if len(test_idx) > 500:
            rng_ad = np.random.default_rng(seed)
            eval_pos = np.sort(rng_ad.choice(len(test_idx), size=500, replace=False))
        else:
            eval_pos = np.arange(len(test_idx))
        eval_test_idx = test_idx[eval_pos]
        eval_test_preds = test_preds[eval_pos]
        in_mask = np.zeros(len(eval_test_idx), dtype=bool)
        for j, idx in enumerate(eval_test_idx):
            res = ad_split.assess(morgan[idx], physchem[idx], top_k=3)
            in_mask[j] = bool(res.in_domain)

        n_in = int(in_mask.sum())
        n_out = int((~in_mask).sum())
        ad_val_summary = {
            "split": split_name,
            "n_test_evaluated": int(len(eval_test_idx)),
            "n_test_in_domain": n_in,
            "n_test_out_of_domain": n_out,
            "in_domain_fraction": round(n_in / max(len(eval_test_idx), 1), 4),
        }
        if task_type == "classification":
            if n_in >= 5 and len(np.unique(y_raw[eval_test_idx][in_mask])) >= 2:
                ad_val_summary["in_domain_roc_auc"] = round(
                    float(roc_auc_score(y_raw[eval_test_idx][in_mask], eval_test_preds[in_mask])), 4
                )
            if n_out >= 5 and len(np.unique(y_raw[eval_test_idx][~in_mask])) >= 2:
                ad_val_summary["out_of_domain_roc_auc"] = round(
                    float(roc_auc_score(y_raw[eval_test_idx][~in_mask], eval_test_preds[~in_mask])), 4
                )
        else:
            yt_t = apply_target_transform(y_raw[eval_test_idx], target_transform)
            if n_in >= 5:
                ad_val_summary["in_domain_mae"] = round(
                    float(mean_absolute_error(yt_t[in_mask], eval_test_preds[in_mask])), 4
                )
            if n_out >= 5:
                ad_val_summary["out_of_domain_mae"] = round(
                    float(mean_absolute_error(yt_t[~in_mask], eval_test_preds[~in_mask])), 4
                )

    return metrics, threshold, ad_val_summary


def run_fast_y_scrambling(
    X_train: np.ndarray,
    y_train: np.ndarray,
    X_val: np.ndarray,
    y_val: np.ndarray,
    task_type: str,
    n_iter: int,
    seed: int,
) -> Dict[str, Any]:
    """Run OECD Principle 4 Y-scrambling check via `qsar.splitting.y_scrambling_check`."""

    def _fit_score(X_tr: np.ndarray, y_tr: np.ndarray, X_ev: np.ndarray, y_ev: np.ndarray) -> float:
        if task_type == "classification":
            if len(np.unique(y_tr)) < 2 or len(np.unique(y_ev)) < 2:
                return 0.5
            pos = int((y_tr == 1).sum())
            neg = int((y_tr == 0).sum())
            spw = float(np.clip(neg / max(pos, 1), 0.25, 20.0))
            clf = XGBClassifier(
                n_estimators=50,
                max_depth=4,
                learning_rate=0.1,
                subsample=0.8,
                colsample_bytree=0.4,
                scale_pos_weight=spw,
                tree_method="hist",
                n_jobs=-1,
                random_state=seed,
                eval_metric="logloss",
                verbosity=0,
            )
            clf.fit(X_tr, y_tr)
            return float(roc_auc_score(y_ev, clf.predict_proba(X_ev)[:, 1]))

        reg = XGBRegressor(
            n_estimators=50,
            max_depth=4,
            learning_rate=0.1,
            subsample=0.8,
            colsample_bytree=0.4,
            tree_method="hist",
            n_jobs=-1,
            random_state=seed,
            verbosity=0,
        )
        reg.fit(X_tr, y_tr)
        return float(r2_score(y_ev, reg.predict(X_ev)))

    res = y_scrambling_check(
        _fit_score,
        X_train,
        y_train,
        X_val,
        y_val,
        task_type=task_type,
        n_iter=n_iter,
        seed=seed,
    )
    return res


# ---------------------------------------------------------------------------
# Core Single-Endpoint Trainer
# ---------------------------------------------------------------------------
def train_single_bundle(
    endpoint: str,
    df_curated: pd.DataFrame,
    curation_stats: Dict[str, Any],
    spec: Dict[str, Any],
    mode: str,
    seed: int,
    is_tox21: bool = False,
    precomputed_features: Optional[Tuple[np.ndarray, np.ndarray, np.ndarray]] = None,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Train, validate (Scaffold + Structural-Frontier + Y-scrambling + AD), and package a single bundle."""
    t0 = time.perf_counter()
    task_type = spec["task_type"]
    target_transform = spec["target_transform"]
    is_herg_mbds = spec.get("special") == "herg_mbds_ise"
    is_ld50 = spec.get("special") == "ld50_analog_index"

    work_df = df_curated.reset_index(drop=True)
    if mode == "quick" and len(work_df) > 1200:
        work_df = work_df.sample(n=1200, random_state=seed).reset_index(drop=True)
        precomputed_features = None

    smiles_list = work_df["standardized_smiles"].astype(str).tolist()
    inchikeys = work_df["inchikey"].astype(str).tolist()
    y_raw = work_df["y"].to_numpy(dtype=np.float64)

    if precomputed_features is not None:
        morgan, physchem, mws = precomputed_features
    else:
        morgan, physchem, mws = compute_raw_features(smiles_list)

    # 1. Paired OECD splits: 70/10/20 Bemis-Murcko Scaffold + 70/10/20 Zheng et al. (2026) Structural-Frontier
    # Guard against a single mega-scaffold starving the test partition (<8% samples or single class).
    sc_tr, sc_va, sc_te = scaffold_split(
        smiles_list, desc_matrix=physchem, frac=(0.7, 0.1, 0.2), max_acyclic_cell=50, seed=seed
    )
    min_test_n = max(10, int(0.08 * len(work_df)))
    for attempt in range(1, 16):
        test_ok = len(sc_te) >= min_test_n and len(sc_va) >= max(5, int(0.04 * len(work_df)))
        if test_ok and task_type == "classification":
            test_ok = len(np.unique(y_raw[sc_te])) >= 2 and len(np.unique(y_raw[sc_va])) >= 2
        if test_ok:
            break
        sc_tr, sc_va, sc_te = scaffold_split(
            smiles_list, desc_matrix=physchem, frac=(0.7, 0.1, 0.2), max_acyclic_cell=50, seed=seed + attempt
        )
    fr_tr, fr_va, fr_te = structural_frontier_split(
        smiles_list, desc_matrix=physchem, frac=(0.7, 0.1, 0.2), k_neighbors=10, max_acyclic_cell=50, seed=seed
    )

    # 2. Evaluate BOTH splits strictly leak-free
    sc_metrics, sc_thr, ad_val = evaluate_single_split(
        "scaffold",
        sc_tr,
        sc_va,
        sc_te,
        morgan,
        physchem,
        y_raw,
        smiles_list,
        inchikeys,
        task_type=task_type,
        target_transform=target_transform,
        mode=mode,
        seed=seed,
        is_herg_mbds=is_herg_mbds,
        is_tox21=is_tox21,
        run_ad_validation=True,
    )
    fr_metrics, _, _ = evaluate_single_split(
        "frontier",
        fr_tr,
        fr_va,
        fr_te,
        morgan,
        physchem,
        y_raw,
        smiles_list,
        inchikeys,
        task_type=task_type,
        target_transform=target_transform,
        mode=mode,
        seed=seed,
        is_herg_mbds=is_herg_mbds,
        is_tox21=is_tox21,
        run_ad_validation=False,
    )

    # 3. OECD Principle 4: Y-scrambling check on scaffold split
    y_scram_iter = 2 if mode == "quick" else (3 if is_tox21 else 5)
    sc_med, sc_sel, sc_scaler, _ = fit_descriptor_preprocessor(physchem[sc_tr])
    X_sc_tr = transform_features(morgan[sc_tr], physchem[sc_tr], sc_med, sc_sel, sc_scaler)
    X_sc_te = transform_features(morgan[sc_te], physchem[sc_te], sc_med, sc_sel, sc_scaler)
    y_sc_tr_eval = y_raw[sc_tr].astype(int) if task_type == "classification" else apply_target_transform(y_raw[sc_tr], target_transform)
    y_sc_te_eval = y_raw[sc_te].astype(int) if task_type == "classification" else apply_target_transform(y_raw[sc_te], target_transform)
    y_scram = run_fast_y_scrambling(
        X_sc_tr, y_sc_tr_eval, X_sc_te, y_sc_te_eval, task_type=task_type, n_iter=y_scram_iter, seed=seed
    )

    # 4. Fit FINAL production preprocessor, model(s), and Dual-Axis AD on full curated dataset
    final_medians, final_sel_idx, final_scaler, _ = fit_descriptor_preprocessor(physchem)
    X_full = transform_features(morgan, physchem, final_medians, final_sel_idx, final_scaler)
    topliss_ok, topliss_ratio = check_topliss_costello(len(work_df), len(final_sel_idx))

    models_list: Optional[List[Any]] = None
    primary_model: Any = None
    extra_fields: Dict[str, Any] = {}

    if is_herg_mbds:
        y_int = y_raw.astype(int)
        models_list = fit_mbds_herg_ensemble(X_full, y_int, mode=mode, seed=seed)
        primary_model = models_list[0]
        ise_cal = fit_ise_map_calibration(physchem, final_medians, final_sel_idx, seed=seed)
        extra_fields.update(ise_cal)
        model_name = f"MBDS-XGBoost ({len(models_list)} balanced bags) + ISE-map"
    elif task_type == "classification":
        y_int = y_raw.astype(int)
        primary_model = build_xgb_model("classification", len(y_int), y_int, mode=mode, seed=seed, is_tox21=is_tox21)
        primary_model.fit(X_full, y_int)
        primary_model.set_params(n_jobs=1)  # Fast single-row inference
        model_name = "XGBClassifier (ECFP4-2048b + RDKit2D)"
    else:
        y_t = apply_target_transform(y_raw, target_transform)
        primary_model = build_xgb_model("regression", len(y_t), None, mode=mode, seed=seed)
        primary_model.fit(X_full, y_t)
        primary_model.set_params(n_jobs=1)  # Fast single-row inference
        model_name = "XGBRegressor (ECFP4-2048b + RDKit2D)"

    if is_ld50:
        # Store compact packed fingerprint analog index for ProTox-style top-3 read-across
        # Verified unit formula: LD50_Zhu Y = -log10(mol/kg) -> mg/kg = 10^(-Y) * MW * 1000
        ld50_mg_kg = np.power(10.0, -y_raw) * mws.astype(np.float64) * 1000.0
        packed_fp = np.packbits(morgan, axis=1).astype(np.uint8)
        popcounts = (
            np.bitwise_count(packed_fp).sum(axis=-1, dtype=np.int32)
            if hasattr(np, "bitwise_count")
            else morgan.sum(axis=-1, dtype=np.int32)
        )
        extra_fields.update(
            {
                "analog_fp_packed": packed_fp,
                "analog_popcounts": popcounts,
                "analog_smiles": smiles_list,
                "analog_inchikeys": inchikeys,
                "analog_y": y_raw.astype(np.float32),
                "analog_ld50_mg_kg": ld50_mg_kg.astype(np.float32),
            }
        )

    # Fit Dual-Axis Applicability Domain on full curated training set
    ad_gate = DualAxisAD().fit(
        morgan,
        physchem,
        inchikeys=inchikeys,
        smiles=smiles_list,
        random_state=seed,
    )

    created_utc = datetime.now(timezone.utc).isoformat()
    metrics_dict = {
        "scaffold": sc_metrics,
        "frontier": fr_metrics,
        "y_scrambling": y_scram,
        "ad_validation": ad_val,
    }

    bundle: Dict[str, Any] = {
        "schema_version": 1,
        "endpoint": endpoint,
        "display_name": spec["display_name"],
        "category": spec["category"],
        "task_type": task_type,
        "units": spec["units"],
        "target_transform": target_transform,
        "model": primary_model,
        "models": models_list if models_list is not None else [primary_model],
        "feature_config": {
            "morgan_radius": 2,
            "morgan_nbits": 2048,
            "descriptor_names": list(DESCRIPTOR_NAMES),
            "selected_descriptor_indices": [int(i) for i in final_sel_idx],
            "desc_scaler": final_scaler,
            "desc_medians": final_medians.astype(np.float32),
        },
        "ad": ad_gate,
        "threshold": float(sc_thr) if task_type == "classification" else 0.5,
        "metrics": metrics_dict,
        "model_name": model_name,
        "model_version": MODEL_VERSION,
        "created_at_utc": created_utc,
        **extra_fields,
    }

    elapsed_s = round(time.perf_counter() - t0, 2)
    class_summary: Dict[str, Any] = {}
    if task_type == "classification":
        pos_n = int((y_raw == 1).sum())
        neg_n = int((y_raw == 0).sum())
        class_summary = {
            "positive_count": pos_n,
            "negative_count": neg_n,
            "positive_rate": round(pos_n / max(len(y_raw), 1), 4),
            "imbalance_ratio": round(max(pos_n, neg_n) / max(min(pos_n, neg_n), 1), 2),
        }
    else:
        class_summary = {
            "target_min": round(float(np.min(y_raw)), 4),
            "target_median": round(float(np.median(y_raw)), 4),
            "target_max": round(float(np.max(y_raw)), 4),
        }

    manifest_entry: Dict[str, Any] = {
        "endpoint": endpoint,
        "display_name": spec["display_name"],
        "category": spec["category"],
        "task_type": task_type,
        "units": spec["units"],
        "target_transform": target_transform,
        "model_name": model_name,
        "model_version": MODEL_VERSION,
        "n_curated": int(len(work_df)),
        **class_summary,
        "curation_stats": curation_stats,
        "split_sizes": {
            "scaffold": {"train": int(len(sc_tr)), "val": int(len(sc_va)), "test": int(len(sc_te))},
            "frontier": {"train": int(len(fr_tr)), "val": int(len(fr_va)), "test": int(len(fr_te))},
        },
        "feature_summary": {
            "morgan_bits": 2048,
            "rdkit_2d_raw": len(DESCRIPTOR_NAMES),
            "rdkit_2d_selected": len(final_sel_idx),
            "total_features": 2048 + len(final_sel_idx),
            "topliss_costello_ratio_2d": round(float(topliss_ratio), 2),
            "topliss_costello_ok_2d": bool(topliss_ok),
        },
        "threshold": bundle["threshold"],
        "metrics": metrics_dict,
        "train_elapsed_s": elapsed_s,
    }
    return bundle, manifest_entry


# ---------------------------------------------------------------------------
# Phase 3: Off-Target Safety44 (ChEMBL + Multi-FP SEA) & SIDER 4 Index Builders
# ---------------------------------------------------------------------------
CHEMBL_API_BASE = "https://www.ebi.ac.uk/chembl/api/data"
SIDER4_URL = "https://deepchemdata.s3-us-west-1.amazonaws.com/datasets/sider.csv.gz"
SAFETY44_MAX_ACTIVES_PER_TARGET = 1000
SAFETY44_MAX_RAW_PAGES = 2  # 2 x 1000 raw records -> up to 1000 diverse curated actives


def _chembl_get_json(
    endpoint_path: str,
    params: Dict[str, Any],
    timeout: int = 45,
    max_retries: int = 4,
) -> Dict[str, Any]:
    """Polite ChEMBL REST GET with exponential backoff."""
    url = f"{CHEMBL_API_BASE}/{endpoint_path.lstrip('/')}"
    last_exc: Optional[Exception] = None
    for attempt in range(max_retries):
        try:
            resp = requests.get(
                url,
                params=params,
                headers={"Accept": "application/json", "User-Agent": "Bio_V2-Tab4/1.0"},
                timeout=timeout,
            )
            if resp.status_code in (429, 500, 502, 503, 504):
                time.sleep(1.5 * (attempt + 1))
                continue
            resp.raise_for_status()
            return resp.json()
        except Exception as exc:
            last_exc = exc
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"ChEMBL API request failed after {max_retries} retries ({url}): {last_exc}")


def _fetch_chembl_target_activities(
    target_meta: Dict[str, Any],
    raw_cache_dir: Path,
    max_pages: int = SAFETY44_MAX_RAW_PAGES,
) -> Tuple[str, List[Dict[str, Any]], Dict[str, Any]]:
    """Fetch & locally cache ChEMBL pChEMBL>=5.0 activities verified at confidence_score>=7."""
    gene = str(target_meta["gene_symbol"])
    target_id = str(target_meta["chembl_target_id"])
    raw_cache_dir.mkdir(parents=True, exist_ok=True)
    cache_path = raw_cache_dir / f"{gene}.json"

    if cache_path.exists() and cache_path.stat().st_size > 100:
        try:
            cached = json.loads(cache_path.read_text(encoding="utf-8"))
            if cached.get("chembl_target_id") == target_id and isinstance(cached.get("activities"), list):
                return gene, cached["activities"], cached.get("fetch_meta", {})
        except Exception:
            pass

    def _pull_activities(assay_filter: Dict[str, str], pages: int) -> Tuple[List[Dict[str, Any]], int]:
        rows: List[Dict[str, Any]] = []
        total_avail = 0
        for page_i in range(pages):
            params: Dict[str, Any] = {
                "target_chembl_id": target_id,
                "pchembl_value__gte": "5.0",
                "standard_type__in": "IC50,Ki,Kd,EC50,AC50,Potency",
                "potential_duplicate": "0",
                "limit": 1000,
                "offset": page_i * 1000,
                "only": (
                    "canonical_smiles,pchembl_value,standard_type,"
                    "standard_relation,assay_type,assay_chembl_id,data_validity_comment"
                ),
            }
            params.update(assay_filter)
            data = _chembl_get_json("activity.json", params=params)
            meta = data.get("page_meta") or {}
            total_avail = int(meta.get("total_count") or total_avail)
            batch = data.get("activities") or []
            rows.extend(batch)
            if not meta.get("next") or len(batch) < 1000:
                break
            time.sleep(0.15)
        return rows, total_avail

    # Prefer Binding ('B') assays; include Functional ('F') if Binding yields < 200 records
    # (critical for voltage-gated ion channels such as KCNQ1, SCN5A, CACNA1C).
    raw_rows, total_b = _pull_activities({"assay_type": "B"}, pages=max_pages)
    assay_scope = "B"
    if len(raw_rows) < 200:
        raw_bf, total_bf = _pull_activities({"assay_type__in": "B,F"}, pages=max_pages)
        if len(raw_bf) > len(raw_rows):
            raw_rows = raw_bf
            total_b = total_bf
            assay_scope = "B,F"

    # Batch-verify assay confidence_score >= 7 via ChEMBL assay.json
    unique_assay_ids = sorted(
        {str(r.get("assay_chembl_id")) for r in raw_rows if r.get("assay_chembl_id")}
    )
    assay_conf: Dict[str, int] = {}
    chunk_sz = 80
    for start in range(0, len(unique_assay_ids), chunk_sz):
        chunk = unique_assay_ids[start : start + chunk_sz]
        adata = _chembl_get_json(
            "assay.json",
            params={
                "assay_chembl_id__in": ",".join(chunk),
                "limit": 1000,
                "only": "assay_chembl_id,confidence_score,assay_type",
            },
        )
        for a in adata.get("assays") or []:
            aid = a.get("assay_chembl_id")
            cs = a.get("confidence_score")
            if aid is not None and cs is not None:
                try:
                    assay_conf[str(aid)] = int(cs)
                except (TypeError, ValueError):
                    pass
        time.sleep(0.1)

    verified: List[Dict[str, Any]] = []
    for r in raw_rows:
        if r.get("data_validity_comment") is not None:
            continue
        smi = r.get("canonical_smiles")
        pval = r.get("pchembl_value")
        aid = str(r.get("assay_chembl_id") or "")
        if not smi or pval is None:
            continue
        if assay_conf.get(aid, 0) < 7:
            continue
        try:
            pf = float(pval)
        except (TypeError, ValueError):
            continue
        if not math.isfinite(pf) or pf < 5.0:
            continue
        verified.append(
            {
                "canonical_smiles": str(smi),
                "pchembl_value": round(pf, 3),
                "standard_type": str(r.get("standard_type") or ""),
                "assay_type": str(r.get("assay_type") or ""),
                "assay_chembl_id": aid,
                "confidence_score": assay_conf.get(aid, 0),
            }
        )

    fetch_meta = {
        "assay_scope": assay_scope,
        "chembl_total_count": int(total_b),
        "raw_fetched": int(len(raw_rows)),
        "unique_assays_checked": int(len(unique_assay_ids)),
        "confidence_ge7_count": int(len(verified)),
    }
    payload = {
        "gene_symbol": gene,
        "chembl_target_id": target_id,
        "uniprot_id": str(target_meta.get("uniprot_id") or ""),
        "fetched_at_utc": datetime.now(timezone.utc).isoformat(),
        "fetch_meta": fetch_meta,
        "activities": verified,
    }
    cache_path.write_text(json.dumps(payload), encoding="utf-8")
    return gene, verified, fetch_meta


def _curate_and_fp_safety44_chunk(
    smiles_list: List[str],
) -> List[Tuple[str, bool, str, str, float, Optional[Dict[str, Tuple[np.ndarray, int]]]]]:
    """ProcessPool worker: 3-stage ChEMBL curation + MW<=1000 filter + 3-FP SEA packing."""
    from offtarget.sea import compute_sea_fingerprints

    out: List[Tuple[str, bool, str, str, float, Optional[Dict[str, Tuple[np.ndarray, int]]]]] = []
    for raw_smi in smiles_list:
        cur = curate_smiles(raw_smi, reject_score_6=True)
        if not cur.is_valid or not cur.inchikey or not cur.standardized_smiles:
            out.append((raw_smi, False, "", "", 0.0, None))
            continue
        mol = Chem.MolFromSmiles(cur.standardized_smiles)
        if mol is None:
            out.append((raw_smi, False, "", "", 0.0, None))
            continue
        mw = float(Descriptors.MolWt(mol))
        if mw > 1000.0 or not math.isfinite(mw):
            out.append((raw_smi, False, cur.standardized_smiles, cur.inchikey, mw, None))
            continue
        fps = compute_sea_fingerprints(mol)
        out.append((raw_smi, True, cur.standardized_smiles, cur.inchikey, mw, fps))
    return out


def build_safety44_reference(
    output_dir: Path,
    raw_cache_dir: Path,
    seed: int = 42,
    max_workers: int = 6,
    max_actives: int = SAFETY44_MAX_ACTIVES_PER_TARGET,
) -> Tuple[Path, Dict[str, Any]]:
    """Build `models/tab4/offtarget/safety44_reference.joblib` from live-cached ChEMBL actives."""
    from offtarget.safety44 import load_safety44_targets
    from offtarget.sea import SEA_FP_CONFIG, SEA_FP_NAMES, fit_sea_evd_background

    t0 = time.perf_counter()
    ordered_targets = load_safety44_targets()
    logger.info(
        "Fetching/loading ChEMBL actives (pChEMBL>=5.0, confidence_score>=7) for all %d Safety44 targets...",
        len(ordered_targets),
    )

    raw_by_gene: Dict[str, List[Dict[str, Any]]] = {}
    fetch_meta_by_gene: Dict[str, Dict[str, Any]] = {}
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = {
            ex.submit(_fetch_chembl_target_activities, tmeta, raw_cache_dir): tmeta["gene_symbol"]
            for tmeta in ordered_targets
        }
        for fut in as_completed(futs):
            gene, acts, fmeta = fut.result()
            raw_by_gene[gene] = acts
            fetch_meta_by_gene[gene] = fmeta
            logger.info(
                "  [chembl] %-8s (%-11s) fetched=%4d conf>=7=%4d (scope=%s)",
                gene,
                next(t["chembl_target_id"] for t in ordered_targets if t["gene_symbol"] == gene),
                fmeta.get("raw_fetched", 0),
                len(acts),
                fmeta.get("assay_scope", "B"),
            )

    # Deduplicate raw SMILES globally BEFORE curation so each unique SMILES is curated & fingerprinted ONCE!
    unique_raw_smiles = sorted(
        {
            str(a["canonical_smiles"])
            for acts in raw_by_gene.values()
            for a in acts
            if a.get("canonical_smiles")
        }
    )
    logger.info(
        "Curating (chembl_structure_pipeline, MW<=1000) & computing 3-FP SEA bitpacks for %d unique Safety44 ligands...",
        len(unique_raw_smiles),
    )

    n_workers = max(1, min(max_workers, 6))
    chunk_sz = max(1, math.ceil(len(unique_raw_smiles) / n_workers))
    chunks = [
        unique_raw_smiles[i : i + chunk_sz] for i in range(0, len(unique_raw_smiles), chunk_sz)
    ]

    curated_lookup: Dict[str, Tuple[str, str, Dict[str, Tuple[np.ndarray, int]]]] = {}
    n_mw_or_invalid_dropped = 0
    if n_workers > 1 and len(chunks) > 1:
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            for part in ex.map(_curate_and_fp_safety44_chunk, chunks):
                for raw_smi, ok, std_smi, ikey, _, fps in part:
                    if ok and fps is not None:
                        curated_lookup[raw_smi] = (std_smi, ikey, fps)
                    else:
                        n_mw_or_invalid_dropped += 1
    else:
        for raw_smi, ok, std_smi, ikey, _, fps in _curate_and_fp_safety44_chunk(unique_raw_smiles):
            if ok and fps is not None:
                curated_lookup[raw_smi] = (std_smi, ikey, fps)
            else:
                n_mw_or_invalid_dropped += 1

    # Assemble per-target deduplicated active sets (post-desalt InChIKey -> median pChEMBL, capped at max_actives)
    targets_bundle: Dict[str, Dict[str, Any]] = {}
    target_manifest_counts: Dict[str, Dict[str, Any]] = {}
    unique_pool_by_ikey: Dict[str, Dict[str, Tuple[np.ndarray, int]]] = {}

    for tmeta in ordered_targets:
        gene = str(tmeta["gene_symbol"])
        acts = raw_by_gene.get(gene) or []
        by_ikey: Dict[str, Tuple[str, List[float], Dict[str, Tuple[np.ndarray, int]]]] = {}
        for a in acts:
            raw_smi = str(a.get("canonical_smiles") or "")
            entry = curated_lookup.get(raw_smi)
            if entry is None:
                continue
            std_smi, ikey, fps = entry
            pval = float(a["pchembl_value"])
            if ikey not in by_ikey:
                by_ikey[ikey] = (std_smi, [pval], fps)
            else:
                by_ikey[ikey][1].append(pval)

        records: List[Tuple[str, str, float, Dict[str, Tuple[np.ndarray, int]]]] = [
            (ikey, std_smi, round(float(np.median(pvals)), 3), fps)
            for ikey, (std_smi, pvals, fps) in by_ikey.items()
        ]
        # Deterministic sort by descending pChEMBL then InChIKey
        records.sort(key=lambda r: (-r[2], r[0]))

        n_dedup = len(records)
        if n_dedup > max_actives:
            # Retain top half most potent + evenly strided remainder for structural diversity
            n_top = max_actives // 2
            rem = records[n_top:]
            rem_idx = np.linspace(0, len(rem) - 1, max_actives - n_top, dtype=int)
            records = records[:n_top] + [rem[int(i)] for i in rem_idx]

        smiles_out = [r[1] for r in records]
        ikeys_out = [r[0] for r in records]
        pchembl_out = [r[2] for r in records]

        fps_packed_map: Dict[str, np.ndarray] = {}
        fp_pops_map: Dict[str, np.ndarray] = {}
        for fp_name in SEA_FP_NAMES:
            if records:
                fps_packed_map[fp_name] = np.stack([r[3][fp_name][0] for r in records], axis=0).astype(
                    np.uint8
                )
                fp_pops_map[fp_name] = np.asarray(
                    [r[3][fp_name][1] for r in records], dtype=np.uint16
                )
            else:
                fps_packed_map[fp_name] = np.empty((0, 256), dtype=np.uint8)
                fp_pops_map[fp_name] = np.empty((0,), dtype=np.uint16)

        for ikey, _, _, fps in records:
            if ikey not in unique_pool_by_ikey:
                unique_pool_by_ikey[ikey] = fps

        targets_bundle[gene] = {
            "chembl_target_id": str(tmeta["chembl_target_id"]),
            "uniprot_id": str(tmeta["uniprot_id"]),
            "n_actives": int(len(records)),
            "smiles": smiles_out,
            "inchikeys": ikeys_out,
            "pchembl": pchembl_out,
            "fps_packed": fps_packed_map,
            "fp_popcounts": fp_pops_map,
        }
        target_manifest_counts[gene] = {
            "chembl_target_id": str(tmeta["chembl_target_id"]),
            "uniprot_id": str(tmeta["uniprot_id"]),
            "n_curated_dedup": int(n_dedup),
            "n_stored_actives": int(len(records)),
            "median_pchembl": round(float(np.median(pchembl_out)), 3) if pchembl_out else None,
            **fetch_meta_by_gene.get(gene, {}),
        }

    # Fit exact SEA EVD background parameters over the pooled unique Safety44 ligands
    pool_keys = sorted(unique_pool_by_ikey.keys())
    logger.info(
        "Fitting SEA EVD background parameters across %d unique curated Safety44 ligands...",
        len(pool_keys),
    )
    evd_params: Dict[str, Dict[str, float]] = {}
    for fp_i, fp_name in enumerate(SEA_FP_NAMES):
        pool_packed = np.stack(
            [unique_pool_by_ikey[k][fp_name][0] for k in pool_keys], axis=0
        ).astype(np.uint8)
        pool_pops = np.asarray(
            [unique_pool_by_ikey[k][fp_name][1] for k in pool_keys], dtype=np.uint16
        )
        params = fit_sea_evd_background(pool_packed, pool_pops, fp_name=fp_name, seed=seed + fp_i)
        evd_params[fp_name] = {k: float(v) for k, v in params.items()}
        logger.info(
            "  [EVD] %-20s t_s=%.3f mu=%.6f phi=%.6f eta=%.4f chi2=%.2f",
            fp_name,
            params["t_s"],
            params["mu"],
            params["phi"],
            params["eta"],
            params["chi2"],
        )

    out_dir = output_dir / "offtarget"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "safety44_reference.joblib"
    bundle = {
        "schema_version": 1,
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "fp_config": dict(SEA_FP_CONFIG),
        "evd_params": evd_params,
        "targets": targets_bundle,
    }
    joblib.dump(bundle, out_path, compress=3)
    size_bytes = int(out_path.stat().st_size)
    elapsed_s = round(time.perf_counter() - t0, 2)

    active_counts = [v["n_actives"] for v in targets_bundle.values()]
    summary = {
        "artifact_path": str(out_path.relative_to(REPO_ROOT)).replace("\\", "/"),
        "artifact_size_bytes": size_bytes,
        "n_targets_total": len(ordered_targets),
        "n_targets_populated": sum(1 for c in active_counts if c > 0),
        "total_target_ligand_pairs": int(sum(active_counts)),
        "unique_curated_ligands": int(len(pool_keys)),
        "min_actives_per_target": int(min(active_counts)) if active_counts else 0,
        "median_actives_per_target": int(np.median(active_counts)) if active_counts else 0,
        "max_actives_per_target": int(max(active_counts)) if active_counts else 0,
        "n_invalid_or_mw_gt1000_dropped": int(n_mw_or_invalid_dropped),
        "curation_filters": {
            "pchembl_min": 5.0,
            "grey_zone_excluded": "10-20 uM excluded (strict <= 10 uM active cutoff)",
            "confidence_score_min": 7,
            "potential_duplicate": 0,
            "mw_max": 1000.0,
            "dedup_key": "post-desalt Standard InChIKey",
            "max_actives_cap": max_actives,
        },
        "evd_params": evd_params,
        "targets": target_manifest_counts,
        "build_elapsed_s": elapsed_s,
    }
    logger.info(
        "  [done] safety44_reference.joblib size=%.1f KB | %d/%d targets populated, %d pairs, %d unique ligands (%.1fs)",
        size_bytes / 1024.0,
        summary["n_targets_populated"],
        summary["n_targets_total"],
        summary["total_target_ligand_pairs"],
        summary["unique_curated_ligands"],
        elapsed_s,
    )
    return out_path, summary


def build_sider4_index(
    output_dir: Path,
    cache_dir: Path,
    max_workers: int = 6,
) -> Tuple[Path, Dict[str, Any]]:
    """Build `models/tab4/offtarget/sider4_index.joblib` from MoleculeNet SIDER 4."""
    from offtarget.sea import compute_morgan2_packed

    t0 = time.perf_counter()
    cache_dir.mkdir(parents=True, exist_ok=True)
    sider_path = cache_dir / "sider.csv.gz"
    if not sider_path.exists() or sider_path.stat().st_size < 1000:
        logger.info("Downloading MoleculeNet SIDER 4 -> %s", sider_path)
        resp = requests.get(SIDER4_URL, timeout=60)
        resp.raise_for_status()
        sider_path.write_bytes(resp.content)

    df = pd.read_csv(sider_path)
    smiles_col = "smiles" if "smiles" in df.columns else df.columns[0]
    soc_names = [str(c) for c in df.columns if c != smiles_col]
    raw_smiles = ["" if pd.isna(s) else str(s) for s in df[smiles_col].tolist()]
    soc_raw = df[soc_names].fillna(0).to_numpy(dtype=np.uint8)

    logger.info(
        "Curating SIDER 4 (%d rows, %d MedDRA SOCs) via 3-stage ChEMBL pipeline...",
        len(raw_smiles),
        len(soc_names),
    )
    n_workers = max(1, min(max_workers, 6))
    chunk_sz = max(1, math.ceil(len(raw_smiles) / n_workers))
    chunks = [raw_smiles[i : i + chunk_sz] for i in range(0, len(raw_smiles), chunk_sz)]
    cur_results: List[Tuple[bool, bool, str, str, str, bool]] = []
    if n_workers > 1 and len(chunks) > 1:
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            for part in ex.map(_curate_smiles_chunk, chunks):
                cur_results.extend(part)
    else:
        cur_results = _curate_smiles_chunk(raw_smiles)

    # Deduplicate on post-desalt InChIKey (logical OR across duplicate salts, preferring non-salt parent)
    by_ikey: Dict[str, Tuple[str, bool, np.ndarray]] = {}
    n_invalid = 0
    n_excl = 0
    n_dup_merged = 0
    for idx, (is_valid, excl_flag, std_smi, ikey, _, salts_stripped) in enumerate(cur_results):
        if excl_flag:
            n_excl += 1
        if not is_valid or not ikey or not std_smi:
            n_invalid += 1
            continue
        vec = (soc_raw[idx] > 0).astype(np.uint8)
        if ikey not in by_ikey:
            by_ikey[ikey] = (std_smi, salts_stripped, vec)
        else:
            n_dup_merged += 1
            prev_smi, prev_salt, prev_vec = by_ikey[ikey]
            merged_vec = np.maximum(prev_vec, vec)
            if prev_salt and not salts_stripped:
                by_ikey[ikey] = (std_smi, False, merged_vec)
            else:
                by_ikey[ikey] = (prev_smi, prev_salt, merged_vec)

    sorted_ikeys = sorted(by_ikey.keys())
    smiles_out: List[str] = []
    ikeys_out: List[str] = []
    soc_rows: List[np.ndarray] = []
    packed_rows: List[np.ndarray] = []
    pop_rows: List[int] = []

    for ikey in sorted_ikeys:
        std_smi, _, vec = by_ikey[ikey]
        mol = Chem.MolFromSmiles(std_smi)
        if mol is None:
            n_invalid += 1
            continue
        packed, pop = compute_morgan2_packed(mol)
        smiles_out.append(std_smi)
        ikeys_out.append(ikey)
        soc_rows.append(vec)
        packed_rows.append(packed)
        pop_rows.append(pop)

    soc_matrix = np.stack(soc_rows, axis=0).astype(np.uint8)
    morgan2_packed = np.stack(packed_rows, axis=0).astype(np.uint8)
    morgan2_popcounts = np.asarray(pop_rows, dtype=np.uint16)

    out_dir = output_dir / "offtarget"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "sider4_index.joblib"
    bundle = {
        "schema_version": 1,
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "soc_names": soc_names,
        "n_drugs": int(len(smiles_out)),
        "smiles": smiles_out,
        "inchikeys": ikeys_out,
        "soc_matrix": soc_matrix,
        "morgan2_packed": morgan2_packed,
        "morgan2_popcounts": morgan2_popcounts,
    }
    joblib.dump(bundle, out_path, compress=3)
    size_bytes = int(out_path.stat().st_size)
    elapsed_s = round(time.perf_counter() - t0, 2)

    summary = {
        "artifact_path": str(out_path.relative_to(REPO_ROOT)).replace("\\", "/"),
        "artifact_size_bytes": size_bytes,
        "source_dataset": "MoleculeNet SIDER 4 (sider.csv.gz)",
        "n_input_rows": int(len(raw_smiles)),
        "n_invalid_dropped": int(n_invalid),
        "n_excluded_inorganic_organometallic": int(n_excl),
        "n_duplicate_salts_merged": int(n_dup_merged),
        "n_drugs": int(len(smiles_out)),
        "n_socs": int(len(soc_names)),
        "soc_names": soc_names,
        "build_elapsed_s": elapsed_s,
    }
    logger.info(
        "  [done] sider4_index.joblib size=%.1f KB | %d curated drugs x %d MedDRA SOCs (%.1fs)",
        size_bytes / 1024.0,
        summary["n_drugs"],
        summary["n_socs"],
        elapsed_s,
    )
    return out_path, summary


# ---------------------------------------------------------------------------
# Software Provenance & Main CLI Entry Point
# ---------------------------------------------------------------------------
def collect_software_versions() -> Dict[str, str]:
    """Collect exact runtime/training software versions per Piir et al. (2018) OECD checklist."""
    import rdkit
    import sklearn
    import xgboost

    versions = {
        "python": platform.python_version(),
        "platform": platform.platform(),
        "rdkit": getattr(rdkit, "__version__", "unknown"),
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "scikit_learn": sklearn.__version__,
        "xgboost": xgboost.__version__,
        "joblib": joblib.__version__,
    }
    try:
        import importlib.metadata as ilm

        for pkg in ("chembl-structure-pipeline", "PyTDC", "scipy"):
            try:
                versions[pkg.replace("-", "_")] = ilm.version(pkg)
            except Exception:
                pass
    except Exception:
        pass
    return versions


def parse_args(argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Train offline OECD-compliant Tab 4 ADMET & Toxicity QSAR models."
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=REPO_ROOT / "models" / "tab4",
        help="Root output directory for admet/, toxicity/, and training_manifest.json.",
    )
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=REPO_ROOT / "data" / "tab4" / "raw_tdc",
        help="Local cache directory for raw TDC `.tab` files and curated CSV caches.",
    )
    parser.add_argument(
        "--mode",
        choices=["full", "quick"],
        default="full",
        help="'full' trains on complete curated TDC sets; 'quick' uses capped subsamples for fast smoke checks.",
    )
    parser.add_argument(
        "--endpoints",
        nargs="*",
        default=None,
        help=(
            f"Optional subset of endpoints to train. Valid: {', '.join(ENDPOINT_SPECS.keys())}, offtarget"
        ),
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Global deterministic random seed.",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=min(6, os.cpu_count() or 1),
        help="Parallel worker count for initial dataset structure curation.",
    )
    return parser.parse_args(argv)


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = parse_args(argv)
    t_start = time.perf_counter()

    valid_targets = set(ENDPOINT_SPECS.keys()) | {"offtarget"}
    if not args.endpoints:
        selected = list(ENDPOINT_SPECS.keys()) + (["offtarget"] if args.mode == "full" else [])
    else:
        selected = list(args.endpoints)
    unknown = [e for e in selected if e not in valid_targets]
    if unknown:
        raise ValueError(f"Unknown endpoint(s): {unknown}. Valid: {sorted(valid_targets)}")

    run_offtarget = "offtarget" in selected
    ml_selected = [e for e in selected if e != "offtarget"]

    admet_dir = args.output_dir / "admet"
    tox_dir = args.output_dir / "toxicity"
    offtarget_dir = args.output_dir / "offtarget"
    admet_dir.mkdir(parents=True, exist_ok=True)
    tox_dir.mkdir(parents=True, exist_ok=True)
    offtarget_dir.mkdir(parents=True, exist_ok=True)
    args.cache_dir.mkdir(parents=True, exist_ok=True)

    logger.info(
        "Starting Tab 4 training (mode=%s, seed=%d, ml_endpoints=%d, offtarget=%s, workers=%d)",
        args.mode,
        args.seed,
        len(ml_selected),
        run_offtarget,
        args.workers,
    )

    # ------------------------------------------------------------------
    # Step 1: Parallel 3-stage ChEMBL curation + post-desalt InChIKey dedup
    # ------------------------------------------------------------------
    single_endpoints = [ep for ep in ml_selected if ep != "tox21"]
    curated_paths: Dict[str, Tuple[Path, Dict[str, Any]]] = {}

    if single_endpoints:
        logger.info("Curating %d single-target endpoints via qsar.curation.deduplicate_dataset...", len(single_endpoints))
        if args.workers > 1 and len(single_endpoints) > 1:
            with ProcessPoolExecutor(max_workers=min(args.workers, len(single_endpoints))) as ex:
                fut_map = {
                    ex.submit(
                        _curate_single_endpoint_worker,
                        ep,
                        str(args.cache_dir),
                        ENDPOINT_SPECS[ep]["task_type"],
                    ): ep
                    for ep in single_endpoints
                }
                for fut in as_completed(fut_map):
                    ep, csv_p, st = fut.result()
                    curated_paths[ep] = (Path(csv_p), st)
                    logger.info(
                        "  [curated] %-24s n_in=%5d -> n_out=%5d (invalid=%d, dup_rm=%d, ties=%d)",
                        ep,
                        st.get("n_input", 0),
                        st.get("n_output", 0),
                        st.get("n_invalid_dropped", 0),
                        st.get("n_duplicate_rows_removed", 0),
                        st.get("n_ties_dropped", 0),
                    )
        else:
            for ep in single_endpoints:
                _, csv_p, st = _curate_single_endpoint_worker(
                    ep, str(args.cache_dir), ENDPOINT_SPECS[ep]["task_type"]
                )
                curated_paths[ep] = (Path(csv_p), st)

    # ------------------------------------------------------------------
    # Step 2: Train, validate & serialize each endpoint bundle
    # ------------------------------------------------------------------
    manifest_endpoints: Dict[str, Any] = {}
    manifest_offtarget: Dict[str, Any] = {}
    # Preserve existing manifest entries when training a subset of endpoints
    manifest_path = args.output_dir / "training_manifest.json"
    if args.endpoints and manifest_path.exists():
        try:
            old_manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            manifest_endpoints.update(old_manifest.get("endpoints", {}))
            if isinstance(old_manifest.get("offtarget"), dict):
                manifest_offtarget.update(old_manifest["offtarget"])
        except Exception:
            pass

    for ep in single_endpoints:
        spec = ENDPOINT_SPECS[ep]
        csv_path, stats = curated_paths[ep]
        df_cur = pd.read_csv(csv_path)
        logger.info("Training %-24s (%s, n=%d)...", ep, spec["task_type"], len(df_cur))
        bundle, m_entry = train_single_bundle(
            endpoint=ep,
            df_curated=df_cur,
            curation_stats=stats,
            spec=spec,
            mode=args.mode,
            seed=args.seed,
        )
        out_path = (admet_dir if spec["subdir"] == "admet" else tox_dir) / f"{ep}.joblib"
        joblib.dump(bundle, out_path, compress=3)
        size_bytes = out_path.stat().st_size
        m_entry["artifact_path"] = str(out_path.relative_to(REPO_ROOT)).replace("\\", "/")
        m_entry["artifact_size_bytes"] = int(size_bytes)
        manifest_endpoints[ep] = m_entry

        sc_m = m_entry["metrics"]["scaffold"]
        fr_m = m_entry["metrics"]["frontier"]
        if spec["task_type"] == "classification":
            logger.info(
                "  [done] %-24s size=%6.1f KB | Scaff PRC=%.3f MCC=%.3f ROC=%.3f | Front PRC=%.3f MCC=%.3f ROC=%.3f (%.1fs)",
                ep,
                size_bytes / 1024.0,
                sc_m.get("prc_auc") or 0.0,
                sc_m.get("mcc") or 0.0,
                sc_m.get("roc_auc") or 0.0,
                fr_m.get("prc_auc") or 0.0,
                fr_m.get("mcc") or 0.0,
                fr_m.get("roc_auc") or 0.0,
                m_entry["train_elapsed_s"],
            )
        else:
            logger.info(
                "  [done] %-24s size=%6.1f KB | Scaff MAE=%.3f RMSE=%.3f rho=%.3f | Front MAE=%.3f RMSE=%.3f rho=%.3f (%.1fs)",
                ep,
                size_bytes / 1024.0,
                sc_m.get("mae") or 0.0,
                sc_m.get("rmse") or 0.0,
                sc_m.get("spearman") or 0.0,
                fr_m.get("mae") or 0.0,
                fr_m.get("rmse") or 0.0,
                fr_m.get("spearman") or 0.0,
                m_entry["train_elapsed_s"],
            )

    # ------------------------------------------------------------------
    # Step 3: Train Tox21 12-pathway AOP panel bundle (`tox21.joblib`)
    # ------------------------------------------------------------------
    if "tox21" in selected:
        t_tox = time.perf_counter()
        logger.info("Curating & training Tox21 12-pathway AOP panel...")
        assay_dfs, assay_stats, base_stats = curate_tox21_panel(args.cache_dir, max_workers=args.workers)

        # Precompute Morgan + RDKit 2D features ONCE across all unique curated Tox21 SMILES
        all_unique_smiles = sorted(
            {smi for adf in assay_dfs.values() for smi in adf["standardized_smiles"].astype(str).tolist()}
        )
        logger.info("  Computing shared ECFP4 + RDKit 2D features for %d unique Tox21 compounds...", len(all_unique_smiles))
        u_morgan, u_physchem, u_mws = compute_raw_features(all_unique_smiles)
        smi_to_idx = {s: i for i, s in enumerate(all_unique_smiles)}

        tox21_assays_bundles: Dict[str, Any] = {}
        tox21_assays_manifest: Dict[str, Any] = {}
        for assay in TOX21_ASSAYS:
            adf = assay_dfs[assay]
            idxs = [smi_to_idx[s] for s in adf["standardized_smiles"].astype(str).tolist()]
            sub_feats = (u_morgan[idxs], u_physchem[idxs], u_mws[idxs])
            assay_spec = {
                "subdir": "toxicity",
                "tdc_name": "tox21",
                "display_name": f"Tox21 {assay}",
                "category": "Nuclear Receptor" if assay.startswith("NR-") else "Stress Response",
                "task_type": "classification",
                "units": "probability",
                "target_transform": "binary",
            }
            a_bundle, a_manifest = train_single_bundle(
                endpoint=assay,
                df_curated=adf,
                curation_stats=assay_stats[assay],
                spec=assay_spec,
                mode=args.mode,
                seed=args.seed,
                is_tox21=True,
                precomputed_features=sub_feats,
            )
            tox21_assays_bundles[assay] = a_bundle
            tox21_assays_manifest[assay] = a_manifest
            sc_m = a_manifest["metrics"]["scaffold"]
            fr_m = a_manifest["metrics"]["frontier"]
            logger.info(
                "    [tox21] %-15s n=%4d pos=%4.1f%% | Scaff PRC=%.3f MCC=%.3f ROC=%.3f | Front PRC=%.3f MCC=%.3f ROC=%.3f",
                assay,
                a_manifest["n_curated"],
                100.0 * a_manifest["positive_rate"],
                sc_m.get("prc_auc") or 0.0,
                sc_m.get("mcc") or 0.0,
                sc_m.get("roc_auc") or 0.0,
                fr_m.get("prc_auc") or 0.0,
                fr_m.get("mcc") or 0.0,
                fr_m.get("roc_auc") or 0.0,
            )

        # Compute aggregate panel metrics across the 12 assays for top-level manifest inspection
        def _mean_metric(split_key: str, metric_key: str) -> Optional[float]:
            vals = [
                m["metrics"][split_key].get(metric_key)
                for m in tox21_assays_manifest.values()
                if m["metrics"][split_key].get(metric_key) is not None
            ]
            return round(float(np.mean(vals)), 4) if vals else None

        tox21_bundle = {
            "schema_version": 1,
            "endpoint": "tox21",
            "display_name": ENDPOINT_SPECS["tox21"]["display_name"],
            "category": ENDPOINT_SPECS["tox21"]["category"],
            "task_type": "classification",
            "units": "probability",
            "target_transform": "binary",
            "assay_names": list(TOX21_ASSAYS),
            "assays": tox21_assays_bundles,
            "model_name": "Tox21 12-Assay XGBClassifier Panel (ECFP4-2048b + RDKit2D)",
            "model_version": MODEL_VERSION,
            "created_at_utc": datetime.now(timezone.utc).isoformat(),
            "metrics": {
                "scaffold": {
                    "prc_auc": _mean_metric("scaffold", "prc_auc"),
                    "mcc": _mean_metric("scaffold", "mcc"),
                    "balanced_accuracy": _mean_metric("scaffold", "balanced_accuracy"),
                    "roc_auc": _mean_metric("scaffold", "roc_auc"),
                },
                "frontier": {
                    "prc_auc": _mean_metric("frontier", "prc_auc"),
                    "mcc": _mean_metric("frontier", "mcc"),
                    "balanced_accuracy": _mean_metric("frontier", "balanced_accuracy"),
                    "roc_auc": _mean_metric("frontier", "roc_auc"),
                },
            },
        }
        tox21_path = tox_dir / "tox21.joblib"
        joblib.dump(tox21_bundle, tox21_path, compress=3)
        tox21_size = tox21_path.stat().st_size

        manifest_endpoints["tox21"] = {
            "endpoint": "tox21",
            "display_name": ENDPOINT_SPECS["tox21"]["display_name"],
            "category": ENDPOINT_SPECS["tox21"]["category"],
            "task_type": "classification",
            "units": "probability",
            "target_transform": "binary",
            "model_name": tox21_bundle["model_name"],
            "model_version": MODEL_VERSION,
            "artifact_path": str(tox21_path.relative_to(REPO_ROOT)).replace("\\", "/"),
            "artifact_size_bytes": int(tox21_size),
            "curation_stats": base_stats,
            "assay_names": list(TOX21_ASSAYS),
            "metrics": tox21_bundle["metrics"],
            "assays": tox21_assays_manifest,
            "train_elapsed_s": round(time.perf_counter() - t_tox, 2),
        }
        logger.info(
            "  [done] %-24s size=%6.1f KB | 12-assay Mean Scaff PRC=%.3f ROC=%.3f | Front PRC=%.3f ROC=%.3f (%.1fs)",
            "tox21",
            tox21_size / 1024.0,
            tox21_bundle["metrics"]["scaffold"]["prc_auc"] or 0.0,
            tox21_bundle["metrics"]["scaffold"]["roc_auc"] or 0.0,
            tox21_bundle["metrics"]["frontier"]["prc_auc"] or 0.0,
            tox21_bundle["metrics"]["frontier"]["roc_auc"] or 0.0,
            manifest_endpoints["tox21"]["train_elapsed_s"],
        )

    # ------------------------------------------------------------------
    # Step 3b: Build Phase 3 Off-Target Safety44 SEA + SIDER 4 Index
    # ------------------------------------------------------------------
    if run_offtarget:
        chembl_cache_dir = REPO_ROOT / "data" / "tab4" / "raw_chembl_safety44"
        _, s44_summary = build_safety44_reference(
            output_dir=args.output_dir,
            raw_cache_dir=chembl_cache_dir,
            seed=args.seed,
            max_workers=args.workers,
        )
        _, sider_summary = build_sider4_index(
            output_dir=args.output_dir,
            cache_dir=args.cache_dir,
            max_workers=args.workers,
        )
        manifest_offtarget = {
            "safety44": s44_summary,
            "sider4": sider_summary,
        }

    # ------------------------------------------------------------------
    # Step 4: Write Piir et al. (2018) 4-Part OECD Training Manifest
    # ------------------------------------------------------------------
    total_elapsed = round(time.perf_counter() - t_start, 2)
    manifest: Dict[str, Any] = {
        "schema_version": 1,
        "oecd_reporting_standard": "Piir et al. (2018) 4-part QSAR reproducibility checklist",
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "mode": args.mode,
        "seed": args.seed,
        "model_version": MODEL_VERSION,
        "total_elapsed_s": total_elapsed,
        # Part 1 & 2: Curation, Chemicals & Property Provenance
        "curation_protocol": {
            "pipeline": "3-stage chembl_structure_pipeline (Checker -> Standardizer -> GetParent)",
            "deduplication": "Post-desalt Standard InChIKey BEFORE train/val/test splitting (Fourches protocol)",
            "canonical_tautomerization": False,
            "inorganic_organometallic_excluded": True,
        },
        # Part 3: Descriptors & Software Versions
        "descriptor_specification": {
            "fingerprint": "Morgan ECFP4 (radius=2, nbits=2048) via rdFingerprintGenerator.GetMorganGenerator",
            "physicochemical_2d": f"{len(DESCRIPTOR_NAMES)} curated RDKit 2D descriptors",
            "collinearity_pruning": "Dearden r^2 > 0.8 fitted on training fold only",
            "scaling_imputation": "Median imputation + RobustScaler fitted on training fold only",
            "applicability_domain": "DualAxisAD (ECFP4 Tanimoto + Robust-scaled physchem distance/10-NN sparsity + IsolationForest)",
        },
        "software_versions": collect_software_versions(),
        # Part 4: Models, Splits & Validation Metrics
        "splitting_protocols": {
            "scaffold": "70/10/20 Bemis-Murcko scaffold split with acyclic descriptor cell partitioning <= 50",
            "frontier": "70/10/20 Zheng et al. (2026) Structural-Frontier split (q_s = 0.5*rank(r_s) + 0.5*rank(d_s))",
            "y_scrambling": "OECD Principle 4 label randomization check",
        },
        "endpoints": manifest_endpoints,
    }
    if manifest_offtarget:
        manifest["offtarget"] = manifest_offtarget
    manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    logger.info(
        "Training complete in %.1fs. Manifest written to %s (%d endpoints).",
        total_elapsed,
        manifest_path,
        len(manifest_endpoints),
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
