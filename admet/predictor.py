"""Tier-2 offline TDC ADMET model inference and unified ADMETReport generator
for Bio-Impact Analyzer (Bio_V2) Tab 4.

Loads pre-trained `.joblib` model bundles lazily (cached via `functools.lru_cache`)
from `models/tab4/admet/`, executes `qsar.features.featurize_molecule` and
`DualAxisAD.assess(...)`, updates BOILED-Egg P-gp efflux status, populates
`cyp_profile`, and gracefully degrades when any `.joblib` artifact is absent.

Wiki Traceability:
- wiki/admet-prediction-platforms.md (Tier-1 RDKit + Tier-2 offline local ML architecture,
  CYP450 isoforms, BOILED-Egg + P-gp overlay, AD/uncertainty surfacing)
- wiki/daina-2017-swissadme.md (BOILED-Egg PGP+/PGP- marker overlay, CYP2C9/2D6/3A4
  inhibition profiling)
- wiki/molecular-ml-benchmarks-tdc-moleculenet.md (TDC ADMET_Group endpoints,
  RDKit2D + Morgan-r2 baseline rationale, imbalanced-aware AUPRC/MCC metrics,
  Scaffold + Structural-Frontier evaluation)
- wiki/applicability-domain-and-splitting.md (Dual-axis Applicability Domain:
  Morgan/ECFP4 Tanimoto + physicochemical density; out-of-domain warnings)
- wiki/qsar-modeling-and-oecd-principles.md (OECD Principles 3-5: AD, validation
  provenance, mechanistic interpretation)
- wiki/chemical-structure-curation-rdkit.md (mandatory ChEMBL 3-stage parent curation
  and post-desalt InChIKey provenance prior to inference)
- wiki/chemical-screening-artifacts.md (PAINS/Brenk/colloidal aggregator triage)
"""

from __future__ import annotations

import logging
import math
import time
from functools import lru_cache
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import joblib
import numpy as np
from rdkit import Chem

from admet.rules import evaluate_tier1_admet
from qsar.curation import curate_smiles
from safety.schemas import (
    ADMETReport,
    CuratedMolecule,
    DualAxisADResult,
    EndpointPrediction,
)

logger = logging.getLogger(__name__)

# Default directory for pre-trained Tier-2 ADMET .joblib artifacts
DEFAULT_ADMET_MODELS_DIR: Path = (
    Path(__file__).resolve().parent.parent / "models" / "tab4" / "admet"
)

MISSING_ARTIFACT_WARNING: str = (
    "Offline model artifact not found; run scripts/train_tab4_models.py"
)

# Canonical Tier-2 TDC ADMET endpoint registry
ADMET_ENDPOINT_SPECS: Tuple[Dict[str, str], ...] = (
    # Absorption
    {
        "endpoint": "caco2_wang",
        "filename": "caco2_wang.joblib",
        "display_name": "Caco-2 Permeability (Wang)",
        "category": "Absorption",
        "task_type": "regression",
        "units": "log(cm/s)",
    },
    {
        "endpoint": "hia_hou",
        "filename": "hia_hou.joblib",
        "display_name": "Human Intestinal Absorption (Hou)",
        "category": "Absorption",
        "task_type": "classification",
        "units": "probability",
    },
    {
        "endpoint": "pgp_broccatelli",
        "filename": "pgp_broccatelli.joblib",
        "display_name": "P-gp Efflux Inhibition/Substrate (Broccatelli)",
        "category": "Absorption",
        "task_type": "classification",
        "units": "probability",
    },
    # Distribution
    {
        "endpoint": "bbb_martins",
        "filename": "bbb_martins.joblib",
        "display_name": "Blood-Brain Barrier Penetration (Martins)",
        "category": "Distribution",
        "task_type": "classification",
        "units": "probability",
    },
    {
        "endpoint": "vdss_lombardo",
        "filename": "vdss_lombardo.joblib",
        "display_name": "Volume of Distribution at Steady State (Lombardo)",
        "category": "Distribution",
        "task_type": "regression",
        "units": "L/kg",
    },
    # Metabolism (also exposed in ADMETReport.cyp_profile)
    {
        "endpoint": "cyp2c9_veith",
        "filename": "cyp2c9_veith.joblib",
        "display_name": "CYP2C9 Inhibition (Veith)",
        "category": "Metabolism",
        "task_type": "classification",
        "units": "probability",
    },
    {
        "endpoint": "cyp2d6_veith",
        "filename": "cyp2d6_veith.joblib",
        "display_name": "CYP2D6 Inhibition (Veith)",
        "category": "Metabolism",
        "task_type": "classification",
        "units": "probability",
    },
    {
        "endpoint": "cyp3a4_veith",
        "filename": "cyp3a4_veith.joblib",
        "display_name": "CYP3A4 Inhibition (Veith)",
        "category": "Metabolism",
        "task_type": "classification",
        "units": "probability",
    },
    # Excretion
    {
        "endpoint": "half_life_obach",
        "filename": "half_life_obach.joblib",
        "display_name": "Terminal Half-Life (Obach)",
        "category": "Excretion",
        "task_type": "regression",
        "units": "hours",
    },
    {
        "endpoint": "clearance_microsome_az",
        "filename": "clearance_microsome_az.joblib",
        "display_name": "Microsomal Clearance (AstraZeneca)",
        "category": "Excretion",
        "task_type": "regression",
        "units": "mL/min/g",
    },
    {
        "endpoint": "clearance_hepatocyte_az",
        "filename": "clearance_hepatocyte_az.joblib",
        "display_name": "Hepatocyte Clearance (AstraZeneca)",
        "category": "Excretion",
        "task_type": "regression",
        "units": "uL/min/10^6 cells",
    },
)

CYP_ENDPOINTS: Tuple[str, ...] = (
    "cyp2c9_veith",
    "cyp2d6_veith",
    "cyp3a4_veith",
)


# ---------------------------------------------------------------------------
# Lazy .joblib Artifact Loader & Cache Control
# ---------------------------------------------------------------------------


@lru_cache(maxsize=64)
def _load_joblib_bundle(path_str: str) -> Dict[str, Any]:
    """Load and cache a serialized Tier-2 .joblib model bundle."""
    bundle = joblib.load(path_str)
    if not isinstance(bundle, dict):
        raise ValueError(
            f"Expected dict bundle in {path_str}; got {type(bundle).__name__}."
        )
    return bundle


def clear_model_cache() -> None:
    """Clear the in-memory LRU cache of loaded Tier-2 ADMET .joblib artifacts."""
    _load_joblib_bundle.cache_clear()


# ---------------------------------------------------------------------------
# Internal Helpers: Input Resolution, Inference, Risk Mapping, AD Aggregation
# ---------------------------------------------------------------------------


def _resolve_curated_molecule(
    curated_or_smiles: Union[CuratedMolecule, Chem.Mol, str],
) -> Tuple[CuratedMolecule, Optional[Chem.Mol]]:
    """Ensure input is curated via ChEMBL 3-stage pipeline and parse RDKit Mol."""
    if isinstance(curated_or_smiles, CuratedMolecule):
        curated = curated_or_smiles
    elif isinstance(curated_or_smiles, Chem.Mol):
        smi = Chem.MolToSmiles(curated_or_smiles, isomericSmiles=True, canonical=True)
        curated = curate_smiles(smi)
    elif isinstance(curated_or_smiles, str):
        curated = curate_smiles(curated_or_smiles)
    else:
        raise TypeError(
            f"Expected CuratedMolecule, RDKit Mol, or SMILES str; "
            f"got {type(curated_or_smiles).__name__}."
        )

    mol: Optional[Chem.Mol] = None
    if curated.is_valid:
        if curated.standardized_smiles:
            mol = Chem.MolFromSmiles(curated.standardized_smiles)
        if mol is None and curated.v2000_molblock:
            mol = Chem.MolFromMolBlock(curated.v2000_molblock, sanitize=True)

    return curated, mol


def _invert_target_transform(value: float, transform: Optional[str]) -> float:
    """Invert training target transform (e.g., log1p or log10) back to native units."""
    if not transform:
        return float(value)
    tf = str(transform).strip().lower()
    if tf in {"none", "identity", "raw"}:
        return float(value)
    if tf == "log1p":
        return float(np.expm1(value))
    if tf == "log10":
        return float(10.0 ** value)
    if tf in {"log10_1p", "log10p1"}:
        return float((10.0 ** value) - 1.0)
    if tf in {"ln", "log", "natural_log"}:
        return float(np.exp(value))
    return float(value)


def _predict_single_estimator(
    estimator: Any,
    X_2d: np.ndarray,
    task_type: str,
) -> float:
    """Return probability of class 1 (classification) or scalar value (regression)."""
    if task_type == "classification":
        if hasattr(estimator, "predict_proba"):
            proba = estimator.predict_proba(X_2d)
            if proba.ndim == 2 and proba.shape[1] >= 2:
                return float(proba[0, 1])
            return float(np.ravel(proba)[0])
        if hasattr(estimator, "decision_function"):
            score = float(np.ravel(estimator.decision_function(X_2d))[0])
            return float(1.0 / (1.0 + math.exp(-max(-50.0, min(50.0, score)))))
        return float(np.ravel(estimator.predict(X_2d))[0])

    return float(np.ravel(estimator.predict(X_2d))[0])


def _get_ad_expected_physchem_dim(ad_obj: Any) -> Optional[int]:
    """Inspect fitted DualAxisAD attributes to determine expected raw physchem width."""
    n_raw = getattr(ad_obj, "n_desc_raw_", None)
    if n_raw is not None:
        return int(n_raw)
    for attr in ("_desc_medians", "medians", "medians_", "physchem_medians", "physchem_medians_"):
        arr = getattr(ad_obj, attr, None)
        if arr is not None:
            try:
                return int(len(arr))
            except TypeError:
                pass
    for attr in ("scaler", "scaler_", "_scaler", "physchem_scaler", "physchem_scaler_"):
        scaler = getattr(ad_obj, attr, None)
        if scaler is not None and hasattr(scaler, "n_features_in_"):
            return int(scaler.n_features_in_)
    return None


def _assess_ad_safely(
    ad_obj: Any,
    morgan_bits: np.ndarray,
    physchem_raw: np.ndarray,
    selected_indices: Optional[Sequence[int]] = None,
) -> Optional[DualAxisADResult]:
    """Run DualAxisAD.assess(...) matching expected physchem dimensionality."""
    if ad_obj is None or not hasattr(ad_obj, "assess"):
        return None

    physchem_vec = physchem_raw
    expected_dim = _get_ad_expected_physchem_dim(ad_obj)
    if (
        expected_dim is not None
        and physchem_raw.shape[0] != expected_dim
        and selected_indices is not None
        and len(selected_indices) == expected_dim
    ):
        physchem_vec = physchem_raw[list(selected_indices)]

    result = ad_obj.assess(morgan_bits, physchem_vec)
    if isinstance(result, DualAxisADResult):
        return result
    if isinstance(result, dict):
        return DualAxisADResult(**result)
    return None


def _interpret_admet_risk(
    endpoint: str,
    task_type: str,
    prediction: Any,
    probability: Optional[float],
    value: Optional[float],
    threshold: float,
) -> Tuple[str, List[str]]:
    """Assign scientifically grounded ADMET risk tier and interpretive notes."""
    notes: List[str] = []

    if task_type == "classification":
        prob = 0.0 if probability is None else float(probability)
        if endpoint == "hia_hou":
            # Higher HIA probability = favorable absorption
            if prob >= max(threshold, 0.50):
                notes.append(f"High predicted passive human intestinal absorption (P={prob:.2f}).")
                return "Low", notes
            if prob >= 0.35:
                notes.append(f"Borderline predicted human intestinal absorption (P={prob:.2f}).")
                return "Moderate", notes
            notes.append(f"Low predicted human intestinal absorption (P={prob:.2f}); oral bioavailability risk.")
            return "High", notes

        if endpoint == "bbb_martins":
            # CNS penetration is indication-dependent (desired for CNS, liability for peripheral)
            if prob >= max(threshold, 0.65):
                notes.append(
                    f"Predicted BBB-permeant (P={prob:.2f}); favorable for CNS indications, "
                    "potential CNS off-target liability for peripheral targets."
                )
                return "Moderate", notes
            if prob >= 0.35:
                notes.append(f"Borderline BBB permeation prediction (P={prob:.2f}).")
                return "Moderate", notes
            notes.append(f"Low predicted passive BBB penetration (P={prob:.2f}).")
            return "Low", notes

        if endpoint == "pgp_broccatelli":
            if prob >= 0.65:
                notes.append(
                    f"High predicted P-gp interaction/efflux liability (P={prob:.2f}); "
                    "may restrict intestinal absorption or CNS exposure."
                )
                return "High", notes
            if prob >= 0.35:
                notes.append(f"Moderate/borderline P-gp interaction probability (P={prob:.2f}).")
                return "Moderate", notes
            notes.append(f"Low predicted P-gp efflux/inhibition probability (P={prob:.2f}).")
            return "Low", notes

        if endpoint in CYP_ENDPOINTS:
            isoform = endpoint.split("_")[0].upper()
            if prob >= 0.65:
                notes.append(
                    f"High predicted {isoform} inhibition risk (P={prob:.2f}); "
                    "potential metabolic drug-drug interaction (DDI) perpetrator."
                )
                return "High", notes
            if prob >= 0.35:
                notes.append(f"Moderate/borderline {isoform} inhibition risk (P={prob:.2f}).")
                return "Moderate", notes
            notes.append(f"Low predicted {isoform} inhibition probability (P={prob:.2f}).")
            return "Low", notes

        # Generic classification fallback
        if prob >= 0.65:
            return "High", notes
        if prob >= 0.35:
            return "Moderate", notes
        return "Low", notes

    # Regression endpoints
    val = 0.0 if value is None else float(value)
    if endpoint == "caco2_wang":
        # TDC Caco2_Wang is log10(Papp [cm/s]); > -5.15 indicates high permeability
        if val >= -5.15:
            notes.append(f"Predicted high Caco-2 permeability ({val:.2f} log cm/s >= -5.15).")
            return "Low", notes
        if val >= -5.50:
            notes.append(f"Predicted moderate Caco-2 permeability ({val:.2f} log cm/s).")
            return "Moderate", notes
        notes.append(f"Predicted low Caco-2 permeability ({val:.2f} log cm/s < -5.50).")
        return "High", notes

    if endpoint == "vdss_lombardo":
        if 0.04 <= val <= 20.0:
            notes.append(f"Predicted steady-state VDss within typical drug range ({val:.2f} L/kg).")
            return "Low", notes
        notes.append(
            f"Predicted steady-state VDss ({val:.2f} L/kg) lies outside typical 0.04-20 L/kg window."
        )
        return "Moderate", notes

    if endpoint == "half_life_obach":
        if val >= 4.0:
            notes.append(f"Predicted terminal half-life ({val:.2f} h) supports standard dosing.")
            return "Low", notes
        if val >= 1.0:
            notes.append(f"Predicted short-to-moderate half-life ({val:.2f} h).")
            return "Moderate", notes
        notes.append(f"Predicted rapid elimination / short half-life ({val:.2f} h < 1 h).")
        return "High", notes

    if endpoint in {"clearance_microsome_az", "clearance_hepatocyte_az"}:
        if val >= 60.0:
            notes.append(f"Predicted high metabolic clearance ({val:.2f}).")
            return "High", notes
        if val >= 20.0:
            notes.append(f"Predicted moderate metabolic clearance ({val:.2f}).")
            return "Moderate", notes
        notes.append(f"Predicted low metabolic clearance ({val:.2f}).")
        return "Low", notes

    return "Low", notes


def _featurize_with_cache(
    mol: Chem.Mol,
    feature_config: Dict[str, Any],
    raw_cache: Dict[Tuple[int, int, Tuple[str, ...]], Tuple[np.ndarray, np.ndarray]],
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Featurize molecule via `qsar.features` with per-call raw descriptor reuse.

    Calls `qsar.features.featurize_molecule` directly when no cached raw vector exists,
    and matches its exact median imputation, column selection, and scaling pipeline.
    """
    from qsar.features import DESCRIPTOR_NAMES, featurize_molecule

    radius = int(feature_config.get("morgan_radius", 2))
    nbits = int(feature_config.get("morgan_nbits", 2048))
    desc_names = feature_config.get("descriptor_names")
    desc_names_tuple = tuple(desc_names) if desc_names is not None else tuple(DESCRIPTOR_NAMES)
    selected_idx = feature_config.get("selected_descriptor_indices")
    desc_scaler = feature_config.get("desc_scaler")
    desc_medians = feature_config.get("desc_medians")

    cache_key = (radius, nbits, desc_names_tuple)
    if cache_key not in raw_cache:
        # Compute raw features through qsar.features.featurize_molecule once per config signature
        combined_X, morgan_bits, physchem_raw = featurize_molecule(
            mol,
            radius=radius,
            nbits=nbits,
            descriptor_names=list(desc_names_tuple),
            desc_scaler=desc_scaler,
            desc_medians=desc_medians,
            selected_descriptor_indices=selected_idx,
        )
        raw_cache[cache_key] = (morgan_bits, physchem_raw)
        return combined_X, morgan_bits, physchem_raw

    morgan_bits, physchem_raw = raw_cache[cache_key]
    desc_vec = np.asarray(physchem_raw, dtype=np.float64).copy()
    medians_arr = (
        None if desc_medians is None else np.asarray(desc_medians, dtype=np.float64).ravel()
    )
    idx_arr = (
        None if selected_idx is None else np.asarray(selected_idx, dtype=int).ravel()
    )

    # Mirror qsar.features._apply_descriptor_preprocessing bit-for-bit
    if medians_arr is not None and len(medians_arr) == len(desc_vec):
        bad = ~np.isfinite(desc_vec)
        if bad.any():
            safe_med = np.where(np.isfinite(medians_arr), medians_arr, 0.0)
            desc_vec = np.where(bad, safe_med, desc_vec)
        if idx_arr is not None:
            desc_vec = desc_vec[idx_arr]
    else:
        if idx_arr is not None:
            desc_vec = desc_vec[idx_arr]
        if medians_arr is not None and len(medians_arr) == len(desc_vec):
            bad = ~np.isfinite(desc_vec)
            if bad.any():
                safe_med = np.where(np.isfinite(medians_arr), medians_arr, 0.0)
                desc_vec = np.where(bad, safe_med, desc_vec)

    desc_vec = np.where(np.isfinite(desc_vec), desc_vec, 0.0)

    if desc_scaler is not None and len(desc_vec) > 0:
        desc_vec = np.asarray(
            desc_scaler.transform(desc_vec.reshape(1, -1))[0], dtype=np.float64
        )
        desc_vec = np.where(np.isfinite(desc_vec), desc_vec, 0.0)

    desc_vec = np.clip(desc_vec, -1e6, 1e6).astype(np.float32)

    combined_X = np.concatenate(
        [morgan_bits.astype(np.float32), desc_vec], axis=0
    ).astype(np.float32)
    return combined_X, morgan_bits, physchem_raw


def _run_endpoint_bundle(
    spec: Dict[str, str],
    models_root: Path,
    mol: Chem.Mol,
    raw_cache: Dict[Tuple[int, int, Tuple[str, ...]], Tuple[np.ndarray, np.ndarray]],
) -> EndpointPrediction:
    """Load and score one ADMET endpoint bundle, gracefully degrading if missing."""
    ep_key = spec["endpoint"]
    artifact_path = models_root / spec["filename"]

    if not artifact_path.is_file():
        return EndpointPrediction(
            endpoint=ep_key,
            task_type=spec["task_type"],
            prediction=None,
            probability=None,
            value=None,
            units=spec["units"],
            uncertainty=None,
            risk_level="Unknown",
            ad_result=None,
            model_name="unavailable",
            model_version="",
            calibration_metrics={},
            evidence_notes=[f"{spec['display_name']} offline artifact not found at {artifact_path.name}."],
            warnings=[MISSING_ARTIFACT_WARNING],
        )

    try:
        bundle = _load_joblib_bundle(str(artifact_path.resolve()))
    except Exception as exc:
        logger.warning("Failed to load ADMET model %s: %s", artifact_path, exc)
        return EndpointPrediction(
            endpoint=ep_key,
            task_type=spec["task_type"],
            units=spec["units"],
            risk_level="Unknown",
            model_name="load_error",
            warnings=[f"Failed to load offline model {artifact_path.name}: {exc}"],
        )

    task_type = str(bundle.get("task_type", spec["task_type"])).strip().lower()
    units = str(bundle.get("units", spec["units"]))
    threshold = float(bundle.get("threshold", 0.5))
    target_transform = bundle.get("target_transform")
    feature_config = bundle.get("feature_config") or {}
    metrics = bundle.get("metrics") or {}
    model_name = str(bundle.get("model_name", "XGBoost"))
    model_version = str(bundle.get("model_version", ""))
    endpoint_name = str(bundle.get("endpoint", ep_key))

    try:
        combined_X, morgan_bits, physchem_raw = _featurize_with_cache(
            mol=mol,
            feature_config=feature_config,
            raw_cache=raw_cache,
        )
        X_2d = combined_X.reshape(1, -1)

        estimators: List[Any] = []
        if "models" in bundle and isinstance(bundle["models"], (list, tuple)) and bundle["models"]:
            estimators = list(bundle["models"])
        elif bundle.get("model") is not None:
            estimators = [bundle["model"]]
        else:
            raise ValueError(f"Bundle {artifact_path.name} has neither 'model' nor 'models'.")

        raw_preds = [
            _predict_single_estimator(est, X_2d, task_type=task_type)
            for est in estimators
        ]
        mean_raw = float(np.mean(raw_preds))
        uncertainty: Optional[float] = (
            float(np.std(raw_preds)) if len(raw_preds) > 1 else None
        )

        if task_type == "classification":
            prob = float(max(0.0, min(1.0, mean_raw)))
            pred: Any = int(prob >= threshold)
            val: Optional[float] = None
        else:
            val = _invert_target_transform(mean_raw, target_transform)
            prob = None
            pred = val

        ad_result = _assess_ad_safely(
            ad_obj=bundle.get("ad"),
            morgan_bits=morgan_bits,
            physchem_raw=physchem_raw,
            selected_indices=feature_config.get("selected_descriptor_indices"),
        )

        risk_level, evidence_notes = _interpret_admet_risk(
            endpoint=ep_key,
            task_type=task_type,
            prediction=pred,
            probability=prob,
            value=val,
            threshold=threshold,
        )

        ep_warnings: List[str] = []
        if ad_result is not None:
            if not ad_result.in_domain or ad_result.ad_status != "In-Domain":
                if ad_result.warning:
                    ep_warnings.append(ad_result.warning)
                elif ad_result.warnings:
                    ep_warnings.extend(ad_result.warnings)
                else:
                    ep_warnings.append(
                        f"Applicability Domain status is {ad_result.ad_status} "
                        f"(max_tanimoto={ad_result.max_tanimoto:.2f}); interpret with caution."
                    )

        return EndpointPrediction(
            endpoint=endpoint_name,
            task_type=task_type,
            prediction=pred,
            probability=round(prob, 4) if prob is not None else None,
            value=round(val, 4) if val is not None else None,
            units=units,
            uncertainty=round(uncertainty, 4) if uncertainty is not None else None,
            risk_level=risk_level,
            ad_result=ad_result,
            model_name=model_name,
            model_version=model_version,
            calibration_metrics=metrics,
            evidence_notes=evidence_notes,
            warnings=ep_warnings,
        )
    except Exception as exc:
        logger.warning("Inference failed for ADMET endpoint %s: %s", ep_key, exc)
        return EndpointPrediction(
            endpoint=endpoint_name,
            task_type=task_type,
            units=units,
            risk_level="Unknown",
            model_name=model_name,
            model_version=model_version,
            calibration_metrics=metrics,
            warnings=[f"Inference failed for {ep_key}: {exc}"],
        )


def _aggregate_ad_summary(
    endpoints: Dict[str, EndpointPrediction],
) -> Optional[DualAxisADResult]:
    """Summarize Dual-Axis AD across all loaded Tier-2 ADMET models conservatively."""
    ad_pairs: List[Tuple[str, DualAxisADResult]] = [
        (ep_name, ep.ad_result)
        for ep_name, ep in endpoints.items()
        if ep.ad_result is not None
    ]
    if not ad_pairs:
        return None

    status_rank = {"In-Domain": 0, "Borderline": 1, "Out-of-Domain": 2}
    worst_ep, worst_ad = max(
        ad_pairs,
        key=lambda item: (status_rank.get(item[1].ad_status, 1), -item[1].max_tanimoto),
    )

    ood_eps = [name for name, ad in ad_pairs if ad.ad_status == "Out-of-Domain"]
    borderline_eps = [name for name, ad in ad_pairs if ad.ad_status == "Borderline"]

    summary_warnings: List[str] = []
    if ood_eps:
        summary_warnings.append(
            f"Out-of-Domain on {len(ood_eps)}/{len(ad_pairs)} ADMET models ({', '.join(ood_eps)}): "
            "extrapolation risk is elevated (wiki/applicability-domain-and-splitting.md)."
        )
    if borderline_eps:
        summary_warnings.append(
            f"Borderline AD on {len(borderline_eps)}/{len(ad_pairs)} ADMET models "
            f"({', '.join(borderline_eps)})."
        )

    return DualAxisADResult(
        in_domain=all(ad.in_domain for _, ad in ad_pairs),
        ad_status=worst_ad.ad_status,
        confidence_tier=worst_ad.confidence_tier,
        max_tanimoto=round(float(min(ad.max_tanimoto for _, ad in ad_pairs)), 4),
        mean_top5_tanimoto=round(
            float(np.median([ad.mean_top5_tanimoto for _, ad in ad_pairs])), 4
        ),
        tanimoto_threshold=worst_ad.tanimoto_threshold,
        structural_in_domain=all(ad.structural_in_domain for _, ad in ad_pairs),
        physchem_distance=round(
            float(max(ad.physchem_distance for _, ad in ad_pairs)), 4
        ),
        physchem_knn_sparsity=round(
            float(max(ad.physchem_knn_sparsity for _, ad in ad_pairs)), 4
        ),
        physchem_distance_threshold=worst_ad.physchem_distance_threshold,
        physchem_in_domain=all(ad.physchem_in_domain for _, ad in ad_pairs),
        nearest_neighbors=list(worst_ad.nearest_neighbors),
        warning=summary_warnings[0] if summary_warnings else "",
        warnings=summary_warnings,
    )


# ---------------------------------------------------------------------------
# Public Entry Point
# ---------------------------------------------------------------------------


def predict_admet(
    curated_or_smiles: Union[CuratedMolecule, Chem.Mol, str],
    models_dir: Optional[Union[str, Path]] = None,
    is_covalent_intended: bool = False,
) -> ADMETReport:
    """Run complete offline Tier-1 RDKit + Tier-2 TDC ADMET profiling.

    Args:
        curated_or_smiles: Pre-curated `CuratedMolecule`, RDKit `Mol`, or raw SMILES string
            (raw SMILES are automatically standardized via `qsar.curation.curate_smiles`).
        models_dir: Optional directory containing pre-trained `.joblib` ADMET models.
            Defaults to `models/tab4/admet/`.
        is_covalent_intended: Set True for intentionally covalent inhibitors so electrophile
            alerts trigger the covalent triage guardrail rather than blind rejection.

    Returns:
        Populated `ADMETReport` dataclass. Gracefully degrades if any `.joblib` model is
        missing (setting `risk_level="Unknown"` and actionable warnings without raising).
    """
    t0 = time.perf_counter()
    curated, mol = _resolve_curated_molecule(curated_or_smiles)

    report_warnings: List[str] = list(curated.warnings)

    if not curated.is_valid or mol is None:
        if curated.exclude_flag:
            report_warnings.append(
                f"ADMET prediction skipped: structure excluded ({curated.exclude_reason})."
            )
        else:
            report_warnings.append(
                "ADMET prediction skipped: input failed ChEMBL structure curation."
            )
        elapsed_ms = (time.perf_counter() - t0) * 1000.0
        return ADMETReport(
            inchikey=curated.inchikey,
            standardized_smiles=curated.standardized_smiles,
            warnings=report_warnings,
            runtime_ms=round(elapsed_ms, 3),
        )

    # 1. Tier-1 instant offline RDKit profiling (< 15 ms)
    tier1 = evaluate_tier1_admet(mol, is_covalent_intended=is_covalent_intended)
    report_warnings.extend(tier1["warnings"])
    boiled_egg = dict(tier1["boiled_egg"])

    # 2. Tier-2 offline TDC .joblib inference (lazy cached, graceful degradation)
    models_root = Path(models_dir) if models_dir is not None else DEFAULT_ADMET_MODELS_DIR
    raw_cache: Dict[Tuple[int, int, Tuple[str, ...]], Tuple[np.ndarray, np.ndarray]] = {}

    endpoints: Dict[str, EndpointPrediction] = {}
    cyp_profile: Dict[str, EndpointPrediction] = {}
    missing_endpoints: List[str] = []

    for spec in ADMET_ENDPOINT_SPECS:
        ep_pred = _run_endpoint_bundle(
            spec=spec,
            models_root=models_root,
            mol=mol,
            raw_cache=raw_cache,
        )
        ep_key = spec["endpoint"]
        endpoints[ep_key] = ep_pred
        if ep_key in CYP_ENDPOINTS:
            cyp_profile[ep_key] = ep_pred
        if ep_pred.model_name == "unavailable":
            missing_endpoints.append(ep_key)

    if missing_endpoints:
        report_warnings.append(
            f"{len(missing_endpoints)}/{len(ADMET_ENDPOINT_SPECS)} Tier-2 ADMET model artifact(s) "
            f"missing in {models_root} ({', '.join(missing_endpoints)}); "
            "run scripts/train_tab4_models.py to populate offline models."
        )

    # 3. Update BOILED-Egg P-gp efflux overlay from pgp_broccatelli when available
    pgp_ep = endpoints.get("pgp_broccatelli")
    if pgp_ep is not None and pgp_ep.prediction is not None:
        is_pgp = bool(pgp_ep.prediction)
        boiled_egg["pgp_substrate"] = is_pgp
        boiled_egg["pgp_probability"] = pgp_ep.probability
        boiled_egg["pgp_marker"] = (
            "PGP+ (Blue — Efflux Substrate/Inhibitor)"
            if is_pgp
            else "PGP- (Red — Non-Substrate)"
        )

    # 4. Aggregate Dual-Axis AD summary across loaded ADMET endpoints
    ad_summary = _aggregate_ad_summary(endpoints)
    if ad_summary is not None and ad_summary.warnings:
        report_warnings.extend(ad_summary.warnings)

    elapsed_ms = (time.perf_counter() - t0) * 1000.0

    return ADMETReport(
        inchikey=curated.inchikey,
        standardized_smiles=curated.standardized_smiles,
        physchem=tier1["physchem"],
        drug_likeness=tier1["drug_likeness"],
        bioavailability_score=tier1["bioavailability_score"],
        sa_score=tier1["sa_score"],
        esol_log_s=tier1["esol_log_s"],
        esol_solubility_class=tier1["esol_solubility_class"],
        boiled_egg=boiled_egg,
        pains_alerts=tier1["pains_alerts"],
        brenk_alerts=tier1["brenk_alerts"],
        aggregator_risk=tier1["aggregator_risk"],
        endpoints=endpoints,
        cyp_profile=cyp_profile,
        ad_summary=ad_summary,
        warnings=report_warnings,
        runtime_ms=round(elapsed_ms, 3),
    )


__all__ = [
    "ADMET_ENDPOINT_SPECS",
    "CYP_ENDPOINTS",
    "DEFAULT_ADMET_MODELS_DIR",
    "MISSING_ARTIFACT_WARNING",
    "clear_model_cache",
    "predict_admet",
]
