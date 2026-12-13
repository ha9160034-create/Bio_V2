"""Offline End-to-End Scientific Validation Suite for Bio-Impact Analyzer Tab 4 (EGFR + Erlotinib).

Validates the complete offline Tab 4 functional pocket, QSAR/ADMET, comprehensive
multi-endpoint toxicity, Safety44/SIDER 4 off-target, DDI, Tab 3 MD linkage, and
PDF report generation pipeline against three real local Bio_V2 EGFR systems:
  1. System 1 — Wild-Type EGFR (PDB 1M17) + Erlotinib (`docking_runs/dock_1M17_20261107_182009_93c6a4`)
  2. System 2 — Mutant T790M EGFR (PDB 2JIT, Chain A) + Erlotinib (`docking_runs/_2JIT_source.pdb`)
  3. System 3 — Tab 3 MD Trajectory Linkage (`md_runs/md_20261119_colab_1ns`) + `< 200` frames guardrail
  4. PDF Export & Rendering Verification (`pypdf` + `pymupdf`/`fitz`) for both 1M17 and 2JIT

Wiki Traceability (Mandatory References):
- Docking & MD Context:
  - wiki/autodock-vina.md
  - wiki/gromacs-protein-ligand-protocol.md
  - wiki/molecular-dynamics-simulation.md
- Functional Pocket Detection & Classification:
  - wiki/binding-site-detection.md
  - wiki/fpocket-and-mdpocket.md
  - wiki/p2rank-pocket-detection.md
  - wiki/pocket-druggability.md
  - wiki/active-site-classification-mcsa.md
  - wiki/allosteric-site-prediction.md
  - wiki/cryptic-and-allosteric-pockets.md
  - wiki/pocket-similarity.md
- Structure Curation, QSAR, Applicability Domain & ADMET:
  - wiki/chemical-structure-curation-rdkit.md
  - wiki/chembl-bioactivity-curation.md
  - wiki/qsar-modeling-and-oecd-principles.md
  - wiki/applicability-domain-and-splitting.md
  - wiki/molecular-ml-benchmarks-tdc-moleculenet.md
  - wiki/admet-prediction-platforms.md
  - wiki/daina-2017-swissadme.md
  - wiki/chemical-screening-artifacts.md
- Multi-Endpoint Toxicity, AOPs, Clinical Safety & Off-Target / DDI:
  - wiki/herg-cardiotoxicity.md
  - wiki/dili-hepatotoxicity.md
  - wiki/mutagenicity-ames-and-toxicophores.md
  - wiki/acute-toxicity-ld50-ghs-and-protox.md
  - wiki/adverse-outcome-pathways-aop.md
  - wiki/clinical-toxicity-clintox-and-sider.md
  - wiki/drug-drug-interaction-prediction.md
  - wiki/off-target-prediction-sea-and-safety44.md
  - wiki/bowes-2012-safety44-profiling.md
"""

from __future__ import annotations

import argparse
import io
import json
import re
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

# Ensure repository root is importable when invoked directly via CLI
REPO_ROOT: Path = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import pypdf

try:
    import pymupdf as fitz  # PyMuPDF >= 1.24 canonical import
except ImportError:  # pragma: no cover
    import fitz  # type: ignore[no-redef]

from admet.predictor import ADMET_ENDPOINT_SPECS
from offtarget.safety44 import SAFETY44_EXPECTED_COUNT, load_safety44_targets
from offtarget.sea import screen_safety44
from offtarget.sider_ddi import map_sider_adrs
from reporting.pdf_generator import build_safety_pdf
from safety.pipeline import (
    build_context_from_docking_run,
    check_model_artifacts_status,
    get_nephro_neuro_screen,
    load_training_manifest,
    run_tab4_analysis,
)
from safety.schemas import Tab4InputContext, Tab4Report
from safety.visualization import build_pdf_summary_charts
from toxicity.acute_aop_clinical import TOX21_NR_ASSAYS, TOX21_SR_ASSAYS

# Import pockets submodules after safety.pipeline to remain resilient to package init order
from pockets.cryptic import analyze_md_trajectory_pockets
from pockets.detectors import detect_pockets

# ---------------------------------------------------------------------------
# Canonical Local Validation Inputs & Expected Scientific Thresholds
# ---------------------------------------------------------------------------

DEFAULT_OUTPUT_DIR: Path = REPO_ROOT / "artifacts" / "tab4_validation"
DOCKING_RUN_1M17_DIR: Path = REPO_ROOT / "docking_runs" / "dock_1M17_20261107_182009_93c6a4"
PDB_2JIT_PATH: Path = REPO_ROOT / "docking_runs" / "_2JIT_source.pdb"
MD_RUN_COLAB_1NS_DIR: Path = REPO_ROOT / "md_runs" / "md_20261119_colab_1ns"

ERLOTINIB_SMILES: str = "COCCOC1=C(C=C2C(=C1)C(=NC=N2)NC3=CC=CC(=C3)C#C)OCCOC"
ERLOTINIB_INCHIKEY: str = "AAKJLRGGTJKAMG-UHFFFAOYSA-N"
ERLOTINIB_DAILY_DOSE_MG: float = 150.0
ERLOTINIB_FREE_CMAX_UM: float = 0.10

WARM_LIGAND_LATENCY_LIMIT_MS: float = 2000.0
EXPECTED_ADMET_ENDPOINT_KEYS: Tuple[str, ...] = tuple(
    spec["endpoint"] for spec in ADMET_ENDPOINT_SPECS
)
EGFR_ATP_CLEFT_RESNUMS: Tuple[int, ...] = (
    718, 726, 743, 745, 762, 790, 793, 836, 837, 842, 844, 855
)
MANDATORY_PDF_GUARDRAIL_KEYWORDS: Tuple[str, ...] = (
    "Orthosteric",
    ">=14",
    ERLOTINIB_INCHIKEY,
    "Dual-Axis",
    "30x",
    "55-65%",
    "clastogenicity",
    "GHS",
    "Tox21",
    "PrOCTOR",
    "Safety44",
    "0.33",
    "61%",
    "19%",
    "50.3%",
)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _compute_chain_active_site_grid(
    pdb_text: str,
    chain_id: str,
    resnums: Sequence[int],
    box_size_a: float = 22.0,
) -> Dict[str, float]:
    """Compute a focused Vina-style active-site GridBox centered on C-alpha atoms."""
    target_chain = chain_id.strip().upper()
    res_set = set(int(r) for r in resnums)
    coords: List[Tuple[float, float, float]] = []

    for line in pdb_text.splitlines():
        if not line.startswith("ATOM") or len(line) < 54:
            continue
        ch = line[21].strip().upper()
        if ch != target_chain:
            continue
        if line[12:16].strip() != "CA":
            continue
        try:
            rnum = int(line[22:26].strip())
        except ValueError:
            continue
        if rnum in res_set:
            coords.append(
                (
                    float(line[30:38].strip()),
                    float(line[38:46].strip()),
                    float(line[46:54].strip()),
                )
            )

    if not coords:
        raise ValueError(
            f"Could not locate EGFR ATP-cleft C-alpha residues {sorted(res_set)} on chain {target_chain}."
        )

    cx = sum(c[0] for c in coords) / len(coords)
    cy = sum(c[1] for c in coords) / len(coords)
    cz = sum(c[2] for c in coords) / len(coords)
    return {
        "center_x": round(cx, 3),
        "center_y": round(cy, 3),
        "center_z": round(cz, 3),
        "size_x": float(box_size_a),
        "size_y": float(box_size_a),
        "size_z": float(box_size_a),
    }


def _count_pdb_models(pdb_path: Path) -> int:
    """Count MODEL records in a multi-frame MD trajectory PDB."""
    count = 0
    with pdb_path.open("r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("MODEL "):
                count += 1
    return count


def _assemble_pdf_payload(
    report: Tab4Report,
    manifest: Dict[str, Any],
) -> Dict[str, Any]:
    """Assemble the canonical Tab 4 PDF payload matching safety/ui.py."""
    payload = report.to_dict()
    payload["training_manifest"] = manifest
    if report.curated_molecule is not None:
        payload["nephro_neuro"] = get_nephro_neuro_screen(
            report.curated_molecule,
            admet_report=report.admet_report,
            aop_report=report.aop_tox21_report,
        )
    if report.clintox_report is not None:
        payload["sider_summary"] = {
            "matched_drug": report.clintox_report.sider_matched_drug,
            "predicted_socs": list(report.clintox_report.sider_adrs or []),
        }
    return payload


def _verify_pdf_file(
    pdf_path: Path,
    pdf_bytes: bytes,
    required_keywords: Sequence[str] = MANDATORY_PDF_GUARDRAIL_KEYWORDS,
) -> Dict[str, Any]:
    """Write and verify a Tab 4 PDF via both pypdf (structure/text) and PyMuPDF (rendering)."""
    pdf_path.parent.mkdir(parents=True, exist_ok=True)
    pdf_path.write_bytes(pdf_bytes)

    assert pdf_bytes.startswith(b"%PDF-"), f"{pdf_path.name} does not start with %PDF- header"

    # 1. pypdf text & structural check
    reader = pypdf.PdfReader(io.BytesIO(pdf_bytes))
    n_pages = len(reader.pages)
    assert n_pages >= 4, f"{pdf_path.name} has only {n_pages} pages (expected >= 4)"

    page_texts = [(page.extract_text() or "") for page in reader.pages]
    full_text = "\n".join(page_texts)
    assert len(full_text.strip()) > 500, f"{pdf_path.name} extracted text unexpectedly sparse"

    # Verify clean Latin-1 encodability of extracted text (replacing common ligatures if any)
    latin1_clean = True
    try:
        full_text.encode("latin-1")
    except UnicodeEncodeError:
        latin1_clean = False
    assert latin1_clean, f"{pdf_path.name} extracted text failed clean Latin-1 encoding check"

    raw_none_matches = re.findall(r"\bNone\b", full_text)
    assert (
        len(raw_none_matches) == 0
    ), f"{pdf_path.name} contains {len(raw_none_matches)} raw 'None' placeholder(s)"

    full_lower = full_text.lower()
    missing_keywords = [kw for kw in required_keywords if kw.lower() not in full_lower]
    assert not missing_keywords, f"{pdf_path.name} missing mandatory guardrail keywords: {missing_keywords}"

    # 2. PyMuPDF (fitz) full page rendering verification
    page_dimensions: List[List[int]] = []
    with fitz.open(stream=pdf_bytes, filetype="pdf") as doc:
        assert len(doc) == n_pages, f"PyMuPDF page count ({len(doc)}) != pypdf ({n_pages})"
        for page_idx, page in enumerate(doc):
            pix = page.get_pixmap(dpi=72)
            assert pix.width > 0 and pix.height > 0, (
                f"{pdf_path.name} page {page_idx + 1} rendered empty pixmap ({pix.width}x{pix.height})"
            )
            page_dimensions.append([int(pix.width), int(pix.height)])

    return {
        "path": str(pdf_path),
        "size_bytes": len(pdf_bytes),
        "starts_with_pdf_header": True,
        "page_count": n_pages,
        "latin1_clean": latin1_clean,
        "raw_none_count": len(raw_none_matches),
        "missing_keywords": missing_keywords,
        "rendered_pages_ok": len(page_dimensions) == n_pages,
        "rendered_page_dimensions_px": page_dimensions,
    }


def _assert_all_four_ligand_modules(report: Tab4Report) -> Dict[str, Any]:
    """Assert all 4 Tab 4 ligand safety modules and mandatory wiki guardrails on Erlotinib."""
    # --- Module 1: Chemical Structure Curation & Dual-Axis AD ---
    curated = report.curated_molecule
    assert curated is not None and curated.is_valid, "Curated molecule missing or invalid"
    assert curated.inchikey == ERLOTINIB_INCHIKEY, (
        f"Expected Erlotinib InChIKey {ERLOTINIB_INCHIKEY}, got {curated.inchikey}"
    )

    admet = report.admet_report
    assert admet is not None, "ADMETReport is None"
    assert admet.ad_summary is not None, "Dual-Axis AD summary missing on ADMETReport"
    assert admet.ad_summary.ad_status in {"In-Domain", "Borderline", "Out-of-Domain"}, (
        f"Unexpected Dual-Axis AD status: {admet.ad_summary.ad_status}"
    )

    # --- Module 2: Tier-1 RDKit + All 11 Tier-2 ADMET + BOILED-Egg + Artifacts ---
    assert admet.physchem and "mw" in admet.physchem and "tpsa" in admet.physchem, (
        "Tier-1 physicochemical descriptors missing"
    )
    for rule_name in ("lipinski", "veber", "egan", "ghose", "muegge"):
        assert rule_name in (admet.drug_likeness or {}), f"Drug-likeness rule '{rule_name}' missing"
    assert admet.esol_log_s is not None and admet.sa_score is not None and admet.bioavailability_score is not None, (
        "Tier-1 ESOL / SA Score / Bioavailability Score missing"
    )

    missing_admet = [k for k in EXPECTED_ADMET_ENDPOINT_KEYS if k not in admet.endpoints]
    assert not missing_admet, f"Missing Tier-2 ADMET endpoints: {missing_admet}"
    assert len(admet.endpoints) == 11, f"Expected 11 Tier-2 ADMET endpoints, got {len(admet.endpoints)}"
    for ep_key, ep in admet.endpoints.items():
        assert ep.prediction is not None or ep.probability is not None or ep.value is not None, (
            f"ADMET endpoint '{ep_key}' returned empty prediction"
        )
        assert ep.ad_result is not None, f"ADMET endpoint '{ep_key}' missing DualAxisADResult"

    boiled = admet.boiled_egg or {}
    assert "region" in boiled and "tpsa" in boiled and "wlogp" in boiled, (
        "BOILED-Egg classification fields missing"
    )
    assert isinstance(admet.pains_alerts, list), "PAINS alerts list missing"
    assert isinstance(admet.brenk_alerts, list), "Brenk alerts list missing"
    assert isinstance(admet.aggregator_risk, dict) and "risk_level" in admet.aggregator_risk, (
        "Colloidal aggregator heuristic risk missing"
    )

    # --- Module 3: Comprehensive Multi-Endpoint Toxicity ---
    # 3a. hERG (MBDS + ISE-map + >=30x free-Cmax safety margin)
    herg = report.herg_report
    assert herg is not None, "HERGReport is None"
    assert herg.probability is not None, "hERG MBDS probability missing"
    assert herg.ise_adl_level is not None and herg.ise_cl_level is not None, (
        "hERG ISE-map (ADL, CL) levels missing"
    )
    assert herg.ad_result is not None, "hERG DualAxisADResult missing"
    assert herg.safety_margin_fold is not None and herg.safety_margin_adequate is not None, (
        "hERG >=30x free-Cmax safety margin missing when free_cmax_uM supplied"
    )
    assert herg.safety_margin_adequate is (herg.safety_margin_fold >= 30.0), (
        f"hERG safety_margin_adequate ({herg.safety_margin_adequate}) inconsistent with fold={herg.safety_margin_fold}"
    )

    # 3b. DILI (DILIst + RO2 True at 150 mg + BSEP/Nrf2/Mito AOP + 55-65% caveat)
    dili = report.dili_report
    assert dili is not None, "DILIReport is None"
    assert dili.probability is not None, "DILI DILIst probability missing"
    assert dili.rule_of_two_triggered is True, (
        f"Expected Rule-of-Two True for Erlotinib at 150 mg/day (logP={dili.rule_of_two_logp}), "
        f"got {dili.rule_of_two_triggered}"
    )
    assert dili.bsep_inhibition is not None, "DILI BSEP (AOP 27) sub-model missing"
    assert dili.nrf2_oxidative_stress is not None, "DILI Nrf2 (AOP 220) sub-model missing"
    assert dili.mitochondrial_toxicity is not None, "DILI Mitochondrial (AOP 273) sub-model missing"
    dili_warn_joined = " ".join(dili.warnings or [])
    assert "55-65%" in dili_warn_joined, "DILI mandatory 55-65% external sensitivity caveat missing"

    # 3c. AMES (ICH M7 consensus + clastogenicity caveat)
    ames = report.ames_report
    assert ames is not None, "AMESReport is None"
    assert ames.probability is not None and bool(ames.ich_m7_consensus), (
        "AMES QSAR probability or ICH M7 consensus missing"
    )
    ames_warn_joined = " ".join(ames.warnings or []).lower()
    assert "clastogenicity" in ames_warn_joined, "AMES mandatory clastogenicity/aneugenicity caveat missing"

    # 3d. Acute LD50 + UN GHS I-VI + 3 nearest analogs
    acute = report.acute_toxicity_report
    assert acute is not None, "AcuteToxicityReport is None"
    assert acute.predicted_ld50_mg_kg is not None and acute.predicted_ld50_mg_kg > 0.0, (
        "Acute oral LD50 prediction missing or non-positive"
    )
    assert acute.ghs_class in {1, 2, 3, 4, 5, 6}, f"Invalid UN GHS class: {acute.ghs_class}"
    assert len(acute.top3_analogs or []) == 3, (
        f"Expected 3 nearest LD50 analogs, got {len(acute.top3_analogs or [])}"
    )

    # 3e. Tox21 12 pathways (7 NR + 5 SR) + non-apical caveat
    aop = report.aop_tox21_report
    assert aop is not None, "AOPTox21Report is None"
    expected_tox21 = set(TOX21_NR_ASSAYS) | set(TOX21_SR_ASSAYS)
    assert len(aop.tox21_endpoints) == 12 and set(aop.tox21_endpoints.keys()) == expected_tox21, (
        f"Expected 12 Tox21 endpoints (7 NR + 5 SR), got {sorted(aop.tox21_endpoints.keys())}"
    )
    assert "apical" in (aop.caveat or "").lower() and "not" in (aop.caveat or "").lower(), (
        "Tox21 mandatory non-apical AOP caveat missing"
    )

    # 3f. ClinTox + PrOCTOR / SIDER caveats
    clintox = report.clintox_report
    assert clintox is not None, "ClinToxReport is None"
    assert clintox.clintox_probability is not None, "ClinTox probability missing"
    clintox_warn_joined = " ".join(clintox.warnings or [])
    assert "PrOCTOR" in clintox_warn_joined and "0.581" in clintox_warn_joined, (
        "ClinTox mandatory PrOCTOR / QED AUROC 0.581 caveat missing"
    )
    assert "61%" in clintox_warn_joined and "19%" in clintox_warn_joined, (
        "ClinTox/SIDER mandatory 61%/19% caveats missing"
    )

    # --- Module 4: Off-Target Safety44, SIDER 4 & Tier-1 PK/PD DDI ---
    offt = report.off_target_report
    assert offt is not None, "OffTargetReport is None"
    registry_targets = load_safety44_targets()
    assert len(registry_targets) == SAFETY44_EXPECTED_COUNT == 44, (
        f"Expected 44 Safety44 registry targets, got {len(registry_targets)}"
    )
    _, sea_meta = screen_safety44(curated)
    assert int(sea_meta.get("evaluated_targets") or 0) == 44, (
        f"Expected 44 Safety44 targets screened, got {sea_meta.get('evaluated_targets')}"
    )
    assert len(offt.safety44_hits) > 0, "Expected at least one Safety44 screening hit for Erlotinib"
    for hit in offt.safety44_hits:
        expected_low_conf = bool(hit.max_tc_morgan2 < 0.33)
        assert hit.low_confidence_flag is expected_low_conf, (
            f"Safety44 hit {hit.gene_symbol} low_confidence_flag={hit.low_confidence_flag} "
            f"mismatches maxTC={hit.max_tc_morgan2:.4f} (< 0.33 guardrail)"
        )
    low_conf_hits = [h.gene_symbol for h in offt.safety44_hits if h.low_confidence_flag]
    assert len(low_conf_hits) >= 1, (
        "Expected at least one <0.33 Low-Confidence Safety44 hit flagged on Erlotinib"
    )
    assert offt.promiscuity_tier in {"Selective", "Medium", "Promiscuous"}, (
        f"Invalid Bowes Promiscuity tier: {offt.promiscuity_tier}"
    )

    offt_warn_joined = " ".join(offt.warnings or [])
    assert "agonism" in offt_warn_joined.lower() and "antagonism" in offt_warn_joined.lower(), (
        "Safety44 mandatory agonism/antagonism disclaimer missing"
    )
    assert "1.5%" in offt_warn_joined, "Safety44 mandatory ~1.5% genome coverage disclaimer missing"

    sider_res = map_sider_adrs(curated, safety44_hits=offt.safety44_hits)
    assert int(sider_res.get("n_socs") or 0) == 27, (
        f"Expected 27 MedDRA SOCs in SIDER 4 index, got {sider_res.get('n_socs')}"
    )
    sider_cav_joined = " ".join(sider_res.get("caveats") or [])
    assert "61%" in sider_cav_joined and "19%" in sider_cav_joined, (
        "SIDER 4 mandatory 61%/19% caveats missing"
    )

    assert isinstance(offt.cyp_ddi_alerts, list) and len(offt.cyp_ddi_alerts) >= 1, (
        "Expected Tier-1 CYP450 PK DDI alerts for Erlotinib"
    )
    assert isinstance(offt.pd_ddi_collisions, list) and len(offt.pd_ddi_collisions) >= 1, (
        "Expected Tier-1 Safety44 PD DDI collisions for Erlotinib"
    )

    return {
        "curation": {
            "inchikey": curated.inchikey,
            "is_valid": curated.is_valid,
            "salts_stripped": curated.salts_stripped,
            "pipeline_backend": curated.pipeline_backend,
        },
        "dual_axis_ad": {
            "ad_status": admet.ad_summary.ad_status,
            "confidence_tier": admet.ad_summary.confidence_tier,
            "max_tanimoto": admet.ad_summary.max_tanimoto,
            "physchem_in_domain": admet.ad_summary.physchem_in_domain,
        },
        "admet": {
            "tier2_endpoint_count": len(admet.endpoints),
            "boiled_egg_region": boiled.get("region"),
            "pgp_substrate": boiled.get("pgp_substrate"),
            "pains_count": len(admet.pains_alerts),
            "brenk_count": len(admet.brenk_alerts),
            "aggregator_risk_level": admet.aggregator_risk.get("risk_level"),
            "lipinski_passed": (admet.drug_likeness.get("lipinski") or {}).get("passed"),
            "esol_log_s": admet.esol_log_s,
            "sa_score": admet.sa_score,
        },
        "toxicity": {
            "herg": {
                "risk_level": herg.risk_level,
                "probability": herg.probability,
                "ise_adl_level": herg.ise_adl_level,
                "ise_cl_level": herg.ise_cl_level,
                "safety_margin_fold": herg.safety_margin_fold,
                "safety_margin_adequate": herg.safety_margin_adequate,
            },
            "dili": {
                "risk_level": dili.risk_level,
                "probability": dili.probability,
                "rule_of_two_triggered": dili.rule_of_two_triggered,
                "rule_of_two_logp": dili.rule_of_two_logp,
                "rule_of_two_daily_dose_mg": dili.rule_of_two_daily_dose_mg,
                "bsep_risk": dili.bsep_inhibition.risk_level,
                "nrf2_risk": dili.nrf2_oxidative_stress.risk_level,
                "mito_risk": dili.mitochondrial_toxicity.risk_level,
                "sensitivity_caveat_present": True,
            },
            "ames": {
                "ich_m7_consensus": ames.ich_m7_consensus,
                "risk_level": ames.risk_level,
                "probability": ames.probability,
                "clastogenicity_caveat_present": True,
            },
            "acute": {
                "predicted_ld50_mg_kg": acute.predicted_ld50_mg_kg,
                "ghs_class": acute.ghs_class,
                "ghs_label": acute.ghs_label,
                "analog_count": len(acute.top3_analogs),
            },
            "tox21": {
                "endpoint_count": len(aop.tox21_endpoints),
                "active_nr_count": aop.active_nr_count,
                "active_sr_count": aop.active_sr_count,
                "non_apical_caveat_present": True,
            },
            "clintox": {
                "risk_level": clintox.risk_level,
                "clintox_probability": clintox.clintox_probability,
                "proctor_caveat_present": True,
                "sider_matched_drug": clintox.sider_matched_drug,
                "sider_flagged_socs": len(clintox.sider_adrs or []),
            },
        },
        "offtarget_ddi": {
            "targets_screened": int(sea_meta.get("evaluated_targets") or 0),
            "safety44_hit_count": len(offt.safety44_hits),
            "low_confidence_hits_below_033": low_conf_hits,
            "promiscuity_index_pct": offt.promiscuity_index_pct,
            "promiscuity_tier": offt.promiscuity_tier,
            "sider_total_socs": int(sider_res.get("n_socs") or 0),
            "cyp_ddi_alert_count": len(offt.cyp_ddi_alerts),
            "pd_ddi_collision_count": len(offt.pd_ddi_collisions),
            "disclaimers_verified": True,
        },
        "overall_safety_tier": report.overall_safety_tier,
    }


def _assert_orthosteric_pocket(report: Tab4Report, label: str) -> Dict[str, Any]:
    """Assert docked pocket is Orthosteric (Active Site), >=14 Reliable, druggability > 0.5."""
    pr = report.pocket_report
    assert pr is not None and pr.pockets, f"{label}: PocketAnalysisReport missing or empty"
    docked = next((p for p in pr.pockets if p.is_docked_pocket), None)
    assert docked is not None, f"{label}: No docked pocket matched (docked_pocket_id={pr.docked_pocket_id})"
    assert docked.functional_class == "Orthosteric (Active Site)", (
        f"{label}: Expected 'Orthosteric (Active Site)', got '{docked.functional_class}'"
    )
    assert docked.residue_count >= 14, (
        f"{label}: Expected residue_count >= 14, got {docked.residue_count}"
    )
    assert docked.residue_tier == ">=14 Reliable", (
        f"{label}: Expected residue_tier '>=14 Reliable', got '{docked.residue_tier}'"
    )
    assert docked.druggability_score > 0.5, (
        f"{label}: Expected druggability_score > 0.5, got {docked.druggability_score}"
    )
    return {
        "engine_used": pr.engine_used,
        "total_pockets": len(pr.pockets),
        "docked_pocket_id": docked.pocket_id,
        "functional_class": docked.functional_class,
        "confidence_badge": docked.confidence_badge,
        "residue_count": docked.residue_count,
        "residue_tier": docked.residue_tier,
        "druggability_score": docked.druggability_score,
        "mcsa_overlap": list(docked.mcsa_overlap),
        "uniprot_overlap_count": len(docked.uniprot_overlap),
        "md_frames_analyzed": pr.md_frames_analyzed,
    }


# ---------------------------------------------------------------------------
# Main Validation Runner
# ---------------------------------------------------------------------------


def run_egfr_validation(
    output_dir: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Execute the complete offline EGFR + Erlotinib Tab 4 validation suite.

    Parameters
    ----------
    output_dir : str | Path, optional
        Directory for generated PDF reports and JSON validation summary
        (defaults to ``artifacts/tab4_validation``).

    Returns
    -------
    dict
        Structured quantitative validation summary across 1M17, 2JIT, MD linkage,
        and PDF verification. Raises ``AssertionError`` if any validation check fails.
    """
    out_dir = Path(output_dir) if output_dir is not None else DEFAULT_OUTPUT_DIR
    out_dir.mkdir(parents=True, exist_ok=True)

    artifact_status = check_model_artifacts_status()
    assert artifact_status["all_present"], (
        f"Missing offline Tab 4 model artifacts: {artifact_status['missing']}"
    )
    manifest = load_training_manifest()

    # -----------------------------------------------------------------------
    # System 1 — WT EGFR (1M17) + Erlotinib
    # -----------------------------------------------------------------------
    ctx_1m17 = build_context_from_docking_run(
        DOCKING_RUN_1M17_DIR,
        daily_dose_mg=ERLOTINIB_DAILY_DOSE_MG,
        free_cmax_uM=ERLOTINIB_FREE_CMAX_UM,
    )

    # One-time warm-up of cached .joblib model loaders
    _ = run_tab4_analysis(ctx_1m17, run_pockets=False)

    t0 = time.perf_counter()
    rep_1m17_full = run_tab4_analysis(ctx_1m17, run_pockets=True, run_enm=True)
    full_warm_1m17_ms = round((time.perf_counter() - t0) * 1000.0, 2)

    t0 = time.perf_counter()
    rep_1m17_lig = run_tab4_analysis(ctx_1m17, run_pockets=False)
    lig_warm_1m17_ms = round((time.perf_counter() - t0) * 1000.0, 2)

    assert lig_warm_1m17_ms < WARM_LIGAND_LATENCY_LIMIT_MS, (
        f"1M17 warm ligand-only runtime {lig_warm_1m17_ms:.2f} ms >= {WARM_LIGAND_LATENCY_LIMIT_MS} ms"
    )
    pocket_1m17_summary = _assert_orthosteric_pocket(rep_1m17_full, "1M17")
    modules_1m17_summary = _assert_all_four_ligand_modules(rep_1m17_full)

    # -----------------------------------------------------------------------
    # System 2 — Mutant T790M EGFR (2JIT, Chain A) + Erlotinib
    # -----------------------------------------------------------------------
    assert PDB_2JIT_PATH.is_file(), f"2JIT source PDB not found at {PDB_2JIT_PATH}"
    pdb_2jit_text = PDB_2JIT_PATH.read_text(encoding="utf-8", errors="ignore")
    grid_2jit = _compute_chain_active_site_grid(
        pdb_2jit_text,
        chain_id="A",
        resnums=EGFR_ATP_CLEFT_RESNUMS,
        box_size_a=22.0,
    )
    ctx_2jit = Tab4InputContext(
        pdb_id="2JIT",
        receptor_pdb_text=pdb_2jit_text,
        receptor_pdb_path=str(PDB_2JIT_PATH),
        chain_id="A",
        grid_box=grid_2jit,
        ligand_name="Erlotinib",
        raw_smiles=ERLOTINIB_SMILES,
        daily_dose_mg=ERLOTINIB_DAILY_DOSE_MG,
        free_cmax_uM=ERLOTINIB_FREE_CMAX_UM,
    )

    t0 = time.perf_counter()
    rep_2jit_full = run_tab4_analysis(ctx_2jit, run_pockets=True, run_enm=True)
    full_warm_2jit_ms = round((time.perf_counter() - t0) * 1000.0, 2)

    t0 = time.perf_counter()
    _ = run_tab4_analysis(ctx_2jit, run_pockets=False)
    lig_warm_2jit_ms = round((time.perf_counter() - t0) * 1000.0, 2)

    assert lig_warm_2jit_ms < WARM_LIGAND_LATENCY_LIMIT_MS, (
        f"2JIT warm ligand-only runtime {lig_warm_2jit_ms:.2f} ms >= {WARM_LIGAND_LATENCY_LIMIT_MS} ms"
    )
    pocket_2jit_summary = _assert_orthosteric_pocket(rep_2jit_full, "2JIT")
    modules_2jit_summary = _assert_all_four_ligand_modules(rep_2jit_full)

    # -----------------------------------------------------------------------
    # System 3 — Tab 3 MD Trajectory Linkage (md_runs/md_20261119_colab_1ns)
    # -----------------------------------------------------------------------
    md_manifest_path = MD_RUN_COLAB_1NS_DIR / "md_manifest.json"
    md_traj_path = MD_RUN_COLAB_1NS_DIR / "trajectory_pbc_fit.pdb"
    assert md_manifest_path.is_file(), f"MD manifest not found: {md_manifest_path}"
    assert md_traj_path.is_file(), f"MD trajectory PDB not found: {md_traj_path}"

    md_manifest = json.loads(md_manifest_path.read_text(encoding="utf-8"))
    assert md_manifest.get("status") == "completed", (
        f"Expected completed MD run, got status={md_manifest.get('status')}"
    )
    total_md_models = _count_pdb_models(md_traj_path)
    assert total_md_models > 0, "MD trajectory PDB contains zero MODEL records"

    # 3a. Full end-to-end Tab 4 linkage to md_runs/md_20261119_colab_1ns
    ctx_1m17_md = build_context_from_docking_run(
        DOCKING_RUN_1M17_DIR,
        md_run_dir=MD_RUN_COLAB_1NS_DIR,
        daily_dose_mg=ERLOTINIB_DAILY_DOSE_MG,
        free_cmax_uM=ERLOTINIB_FREE_CMAX_UM,
    )
    t0 = time.perf_counter()
    rep_1m17_md = run_tab4_analysis(ctx_1m17_md, run_pockets=True, run_enm=True)
    md_linked_runtime_ms = round((time.perf_counter() - t0) * 1000.0, 2)

    pr_md = rep_1m17_md.pocket_report
    assert pr_md is not None and pr_md.pockets, "MD-linked PocketAnalysisReport missing or empty"
    assert pr_md.md_frames_analyzed > 0, (
        f"MD linkage analyzed 0 frames (expected > 0 from {total_md_models} models)"
    )
    docked_md = next((p for p in pr_md.pockets if p.is_docked_pocket), None)
    assert docked_md is not None and docked_md.functional_class == "Orthosteric (Active Site)", (
        "MD-linked 1M17 docked pocket failed Orthosteric classification"
    )
    assert docked_md.md_occupancy_frac is not None, (
        "MD-linked docked pocket missing md_occupancy_frac metric"
    )
    cryptic_pockets_found = [
        {
            "pocket_id": p.pocket_id,
            "residue_count": p.residue_count,
            "druggability_score": p.druggability_score,
            "md_occupancy_frac": p.md_occupancy_frac,
        }
        for p in pr_md.pockets
        if p.functional_class == "Cryptic (MD-Induced)"
    ]

    # 3b. Explicit < 200 frames insufficient-sampling guardrail verification
    raw_pockets_1m17, _, _, _, _ = detect_pockets(
        pdb_text=ctx_1m17_md.receptor_pdb_text,
        pdb_path=ctx_1m17_md.receptor_pdb_path,
        chain_id=ctx_1m17_md.chain_id,
    )
    t0 = time.perf_counter()
    short_md_summary = analyze_md_trajectory_pockets(
        trajectory_pdb_path=str(md_traj_path),
        static_pockets=raw_pockets_1m17,
        chain_id=ctx_1m17_md.chain_id,
        max_frames_to_analyze=25,
    )
    short_md_runtime_ms = round((time.perf_counter() - t0) * 1000.0, 2)
    assert short_md_summary.md_frames_analyzed == 25 < 200, (
        f"Expected 25 frames analyzed in <200 guardrail check, got {short_md_summary.md_frames_analyzed}"
    )
    short_md_warns_joined = " ".join(short_md_summary.warnings or [])
    insufficient_sampling_triggered = (
        "insufficient md sampling" in short_md_warns_joined.lower()
        and "200" in short_md_warns_joined
    )
    assert insufficient_sampling_triggered, (
        f"<200 frames MD sampling caveat was NOT triggered: {short_md_summary.warnings}"
    )

    # -----------------------------------------------------------------------
    # 4. PDF Report Generation & Rendering Verification (1M17 & 2JIT)
    # -----------------------------------------------------------------------
    pdf_1m17_bytes = build_safety_pdf(
        _assemble_pdf_payload(rep_1m17_full, manifest),
        plots=build_pdf_summary_charts(rep_1m17_full),
        screenshots=[],
    )
    pdf_1m17_report = _verify_pdf_file(
        out_dir / "egfr_1m17_erlotinib_safety_report.pdf",
        pdf_1m17_bytes,
    )

    pdf_2jit_bytes = build_safety_pdf(
        _assemble_pdf_payload(rep_2jit_full, manifest),
        plots=build_pdf_summary_charts(rep_2jit_full),
        screenshots=[],
    )
    pdf_2jit_report = _verify_pdf_file(
        out_dir / "egfr_2jit_erlotinib_safety_report.pdf",
        pdf_2jit_bytes,
    )

    # -----------------------------------------------------------------------
    # 5. Structured JSON Summary & Persistence
    # -----------------------------------------------------------------------
    summary: Dict[str, Any] = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "all_passed": True,
        "offline_models": {
            "all_present": artifact_status["all_present"],
            "available_count": artifact_status["available_count"],
            "total_expected": artifact_status["total_expected"],
        },
        "system_1_1m17_wt": {
            "pdb_id": "1M17",
            "ligand_name": "Erlotinib",
            "docking_run_dir": str(DOCKING_RUN_1M17_DIR),
            "full_warm_runtime_ms": full_warm_1m17_ms,
            "ligand_warm_runtime_ms": lig_warm_1m17_ms,
            "ligand_latency_limit_ms": WARM_LIGAND_LATENCY_LIMIT_MS,
            "pocket": pocket_1m17_summary,
            "modules": modules_1m17_summary,
        },
        "system_2_2jit_t790m": {
            "pdb_id": "2JIT",
            "chain_id": "A",
            "ligand_name": "Erlotinib",
            "receptor_pdb_path": str(PDB_2JIT_PATH),
            "active_site_grid_box": grid_2jit,
            "full_warm_runtime_ms": full_warm_2jit_ms,
            "ligand_warm_runtime_ms": lig_warm_2jit_ms,
            "ligand_latency_limit_ms": WARM_LIGAND_LATENCY_LIMIT_MS,
            "pocket": pocket_2jit_summary,
            "modules": modules_2jit_summary,
        },
        "system_3_md_linkage": {
            "md_run_dir": str(MD_RUN_COLAB_1NS_DIR),
            "md_run_id": md_manifest.get("run_id"),
            "production_duration_ns": (md_manifest.get("parameters") or {}).get("production_duration_ns"),
            "total_frames_in_pdb": total_md_models,
            "full_md_frames_analyzed": pr_md.md_frames_analyzed,
            "full_md_runtime_ms": md_linked_runtime_ms,
            "docked_pocket_id": docked_md.pocket_id,
            "docked_pocket_class": docked_md.functional_class,
            "docked_md_occupancy_frac": docked_md.md_occupancy_frac,
            "docked_md_volume_mean_a3": docked_md.md_volume_mean_a3,
            "docked_md_volume_max_a3": docked_md.md_volume_max_a3,
            "cryptic_pockets_detected": cryptic_pockets_found,
            "full_md_warnings": list(pr_md.warnings or []),
            "sub200_guardrail_check": {
                "frames_analyzed": short_md_summary.md_frames_analyzed,
                "runtime_ms": short_md_runtime_ms,
                "insufficient_sampling_caveat_triggered": insufficient_sampling_triggered,
                "warnings": list(short_md_summary.warnings or []),
            },
        },
        "pdfs": {
            "1m17": pdf_1m17_report,
            "2jit": pdf_2jit_report,
        },
    }

    summary_path = out_dir / "egfr_validation_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    summary["summary_json_path"] = str(summary_path)
    return summary


def _print_summary_table(summary: Dict[str, Any]) -> None:
    """Print a concise human-readable validation summary table to stdout."""
    s1 = summary["system_1_1m17_wt"]
    s2 = summary["system_2_2jit_t790m"]
    s3 = summary["system_3_md_linkage"]
    p1 = summary["pdfs"]["1m17"]
    p2 = summary["pdfs"]["2jit"]

    lines = [
        "=" * 86,
        "Bio-Impact Analyzer (Bio_V2) — Tab 4 Offline EGFR + Erlotinib Validation Summary",
        "=" * 86,
        f"{'Check / System':<34} | {'Status':<6} | {'Key Quantitative Metrics'}",
        "-" * 86,
        (
            f"{'Offline Models (models/tab4)':<34} | {'PASS':<6} | "
            f"{summary['offline_models']['available_count']}/{summary['offline_models']['total_expected']} artifacts present"
        ),
        (
            f"{'1M17 WT EGFR + Erlotinib':<34} | {'PASS':<6} | "
            f"{s1['pocket']['docked_pocket_id']} {s1['pocket']['functional_class']}, "
            f"res={s1['pocket']['residue_count']} ({s1['pocket']['residue_tier']}), "
            f"drugg={s1['pocket']['druggability_score']:.3f}, "
            f"full={s1['full_warm_runtime_ms']:.1f}ms, lig={s1['ligand_warm_runtime_ms']:.1f}ms"
        ),
        (
            f"{'2JIT T790M EGFR (Ch A) + Erlot.':<34} | {'PASS':<6} | "
            f"{s2['pocket']['docked_pocket_id']} {s2['pocket']['functional_class']}, "
            f"res={s2['pocket']['residue_count']} ({s2['pocket']['residue_tier']}), "
            f"drugg={s2['pocket']['druggability_score']:.3f}, "
            f"full={s2['full_warm_runtime_ms']:.1f}ms, lig={s2['ligand_warm_runtime_ms']:.1f}ms"
        ),
        (
            f"{'Tab 3 MD Linkage (1ns Colab)':<34} | {'PASS':<6} | "
            f"frames={s3['full_md_frames_analyzed']}/{s3['total_frames_in_pdb']}, "
            f"occ={s3['docked_md_occupancy_frac']}, "
            f"cryptic={len(s3['cryptic_pockets_detected'])}, "
            f"<200-caveat={s3['sub200_guardrail_check']['insufficient_sampling_caveat_triggered']} "
            f"({s3['sub200_guardrail_check']['frames_analyzed']}f)"
        ),
        (
            f"{'PDF 1M17 (pypdf + PyMuPDF)':<34} | {'PASS':<6} | "
            f"{p1['page_count']} pages, {p1['size_bytes']} B, raw_None={p1['raw_none_count']}, "
            f"render_ok={p1['rendered_pages_ok']}"
        ),
        (
            f"{'PDF 2JIT (pypdf + PyMuPDF)':<34} | {'PASS':<6} | "
            f"{p2['page_count']} pages, {p2['size_bytes']} B, raw_None={p2['raw_none_count']}, "
            f"render_ok={p2['rendered_pages_ok']}"
        ),
        "-" * 86,
        f"Summary JSON : {summary['summary_json_path']}",
        f"1M17 PDF     : {p1['path']}",
        f"2JIT PDF     : {p2['path']}",
        "=" * 86,
    ]
    print("\n".join(lines))


def main(argv: Optional[Sequence[str]] = None) -> int:
    """CLI entrypoint for offline Tab 4 EGFR validation (exit 0 only if all assertions pass)."""
    parser = argparse.ArgumentParser(
        description="Run offline Tab 4 validation on WT EGFR (1M17), T790M EGFR (2JIT), and Tab 3 MD linkage."
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=DEFAULT_OUTPUT_DIR,
        help="Directory to write generated PDFs and JSON validation summary.",
    )
    args = parser.parse_args(argv)

    summary = run_egfr_validation(output_dir=args.output_dir)
    _print_summary_table(summary)
    return 0


if __name__ == "__main__":
    sys.exit(main())
