"""ICH S7B hERG (Kv11.1 / KCNH2) cardiotoxicity prediction and risk profiling.

Implements offline inference for an MBDS balanced XGBoost ensemble trained at the
standard IC50 <= 10 uM (pK >= 5.0) hERG blocker threshold, paired with:
- Isometric Stratified Ensemble (ISE-map) applicability domain (ADL 0-7) and
  confidence level (CL 0-5) stratification, highlighting the high-confidence
  stratum (ADL, CL) in {(0,4), (0,5), (1,5)}.
- Borderline 10 uM (pK ~ 5.0 +/- 0.5) uncertainty flagging (probability in [0.35, 0.65]).
- ICH S7B >= 30-fold free-Cmax safety margin assessment.
- Pro-hERG pharmacophore structural driver analysis (logP, Fsp3, TPSA, basic
  aliphatic tertiary nRNR2 / secondary nRNHR amines, aromatic ring count) with
  medicinal-chemistry mitigation recommendations.
- Automatic structure-based cryo-EM 7CN1 multi-pose (top-5 average) docking
  advisory whenever DualAxisAD max_tanimoto < 0.50.

Wiki Traceability:
- wiki/herg-cardiotoxicity.md
- wiki/applicability-domain-and-splitting.md
- wiki/off-target-prediction-sea-and-safety44.md
"""

from __future__ import annotations

import logging
import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple, Union

import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

from safety.schemas import DualAxisADResult, EndpointPrediction, HERGReport
from toxicity.toxicophores import (
    MolInput,
    _resolve_models_dir,
    assess_ad_safely,
    clear_shared_bundle_cache,
    featurize_for_bundle,
    load_toxicity_bundle,
    resolve_curated_and_mol,
)

logger = logging.getLogger(__name__)

# High-confidence ISE-map strata from Falcon-Cano et al. (wiki/herg-cardiotoxicity.md).
HIGH_CONFIDENCE_ISE_STRATA = frozenset({(0, 4), (0, 5), (1, 5)})

# ICH S7B hERG safety margin threshold (wiki/herg-cardiotoxicity.md).
HERG_MIN_SAFETY_MARGIN_FOLD: float = 30.0
HERG_BINARY_CUTOFF_UM: float = 10.0

# Pro-hERG pharmacophore SMARTS (basic aliphatic tertiary nRNR2 and secondary nRNHR amines).
_TERTIARY_ALIPHATIC_AMINE_PAT = Chem.MolFromSmarts(
    "[NX3;H0;!a;!$(NC=O);!$(NS(=O)=O);!$(N=*)]([CX4])([CX4])[CX4]"
)
_SECONDARY_ALIPHATIC_AMINE_PAT = Chem.MolFromSmarts(
    "[NX3;H1;!a;!$(NC=O);!$(NS(=O)=O);!$(N=*)]([CX4])[CX4]"
)
_CARBOXYLIC_ACID_PAT = Chem.MolFromSmarts("[CX3](=O)[OX2H1,OX1-]")


def clear_model_cache() -> None:
    """Clear the cached hERG .joblib artifact loader."""
    clear_shared_bundle_cache()


def _compute_ise_cl(probability: float) -> int:
    """Compute ISE-map Confidence Level CL in [0, 5] from max(p, 1-p) linearly binned on [0.5, 1.0]."""
    conf = max(float(probability), 1.0 - float(probability))
    cl = int(math.floor(((conf - 0.5) / 0.5) * 6.0))
    return max(0, min(5, cl))


def _compute_ise_adl(
    bundle: Dict[str, Any],
    physchem_raw: np.ndarray,
    ad_result: Optional[DualAxisADResult],
) -> Tuple[int, Optional[float]]:
    """Compute ISE-map Applicability Domain Level ADL in [0, 7] via nearest-neighbor Euclidean distance."""
    ise_scaler = bundle.get("ise_scaler")
    ise_train_desc = bundle.get("ise_train_desc")
    ise_adl_edges = bundle.get("ise_adl_edges")

    if ise_scaler is not None and ise_train_desc is not None and len(ise_train_desc) > 0:
        try:
            fcfg = bundle.get("feature_config") or {}
            ise_indices = bundle.get("ise_descriptor_indices")
            selected_idx = fcfg.get("selected_descriptor_indices")
            desc_medians = fcfg.get("desc_medians")

            vec = np.asarray(physchem_raw, dtype=np.float64).copy()
            expected_n = getattr(ise_scaler, "n_features_in_", None)

            if ise_indices is not None:
                vec = vec[np.asarray(ise_indices, dtype=int)]
            elif (
                expected_n is not None
                and vec.shape[0] != int(expected_n)
                and selected_idx is not None
                and len(selected_idx) == int(expected_n)
            ):
                vec = vec[np.asarray(selected_idx, dtype=int)]
            elif expected_n is not None and vec.shape[0] > int(expected_n):
                vec = vec[: int(expected_n)]

            # Impute non-finite entries using stored medians if length matches, else 0.0.
            nan_mask = ~np.isfinite(vec)
            if np.any(nan_mask):
                if desc_medians is not None:
                    med = np.asarray(desc_medians, dtype=np.float64)
                    if med.shape[0] == vec.shape[0]:
                        vec[nan_mask] = med[nan_mask]
                    elif (
                        selected_idx is not None
                        and med.shape[0] == physchem_raw.shape[0]
                        and len(selected_idx) == vec.shape[0]
                    ):
                        vec[nan_mask] = med[np.asarray(selected_idx, dtype=int)][nan_mask]
                vec = np.where(np.isfinite(vec), vec, 0.0)

            q_scaled = np.asarray(ise_scaler.transform(vec.reshape(1, -1)), dtype=np.float64)
            q_scaled = np.where(np.isfinite(q_scaled), q_scaled, 0.0)
            train_arr = np.asarray(ise_train_desc, dtype=np.float64)
            dists = np.linalg.norm(train_arr - q_scaled, axis=1)
            d_min = float(np.min(dists))

            if ise_adl_edges is not None and len(ise_adl_edges) > 0:
                edges = np.asarray(ise_adl_edges, dtype=np.float64).ravel()
                if edges.shape[0] == 7:
                    interior = edges
                elif edges.shape[0] == 9:
                    interior = edges[1:-1]
                elif edges.shape[0] == 8:
                    interior = edges[1:] if edges[0] <= 0.0 else edges[:-1]
                else:
                    interior = edges
                adl = int(np.searchsorted(interior, d_min, side="right"))
                return max(0, min(7, adl)), d_min

            # Fallback quantile-free linear scaling if edges are omitted.
            adl = int(min(7, max(0, math.floor(d_min))))
            return adl, d_min
        except Exception as exc:  # pragma: no cover - defensive fallback
            logger.warning("ISE-map ADL computation fell back to DualAxisAD: %s", exc)

    # Graceful fallback from DualAxisAD similarity when ISE arrays are absent.
    if ad_result is not None:
        tc = max(0.0, min(1.0, float(ad_result.max_tanimoto)))
        adl = int(min(7, max(0, math.floor((1.0 - tc) * 8.0))))
        return adl, None
    return 7, None


def _analyze_herg_structural_drivers(mol: Chem.Mol) -> Tuple[Dict[str, Any], List[str]]:
    """Compute pro-hERG pharmacophore drivers and medicinal-chemistry mitigation notes.

    Grounded in wiki/herg-cardiotoxicity.md (Tyr652/Phe656 pi-stacking & pi-cation
    interactions, Thr623 H-bonding, lipophilicity, Fsp3, TPSA, carboxylic acids).
    """
    logp = float(Descriptors.MolLogP(mol))
    fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
    tpsa = float(rdMolDescriptors.CalcTPSA(mol))
    arom_rings = int(rdMolDescriptors.CalcNumAromaticRings(mol))

    n_tert_amine = (
        len(mol.GetSubstructMatches(_TERTIARY_ALIPHATIC_AMINE_PAT))
        if _TERTIARY_ALIPHATIC_AMINE_PAT is not None
        else 0
    )
    n_sec_amine = (
        len(mol.GetSubstructMatches(_SECONDARY_ALIPHATIC_AMINE_PAT))
        if _SECONDARY_ALIPHATIC_AMINE_PAT is not None
        else 0
    )
    has_carboxylic_acid = (
        mol.HasSubstructMatch(_CARBOXYLIC_ACID_PAT)
        if _CARBOXYLIC_ACID_PAT is not None
        else False
    )

    drivers: Dict[str, Any] = {
        "logP": round(logp, 3),
        "Fsp3": round(fsp3, 3),
        "TPSA": round(tpsa, 2),
        "aromatic_ring_count": arom_rings,
        "basic_tertiary_amine_nRNR2_count": n_tert_amine,
        "basic_secondary_amine_nRNHR_count": n_sec_amine,
        "has_carboxylic_acid": bool(has_carboxylic_acid),
    }

    notes: List[str] = []
    if logp > 3.5:
        notes.append(
            f"High lipophilicity (logP={logp:.2f} > 3.5) favors hydrophobic partitioning "
            "into the hERG central pore (Tyr652/Phe656); consider reducing logP toward <= 3.0."
        )
    if fsp3 < 0.25:
        notes.append(
            f"Low 3D saturation (Fsp3={fsp3:.2f} < 0.25) increases planar pi-pi stacking "
            "with Tyr652/Phe656; increasing Fsp3 (>= 0.25-0.30) typically attenuates hERG affinity."
        )
    if tpsa < 75.0:
        notes.append(
            f"Low polar surface area (TPSA={tpsa:.1f} A^2 < 75 A^2) correlates with higher "
            "hERG blockade; increasing TPSA or introducing polar/acidic groups reduces binding."
        )
    if n_tert_amine > 0 or n_sec_amine > 0:
        notes.append(
            f"Basic aliphatic amine(s) detected (tertiary nRNR2={n_tert_amine}, "
            f"secondary nRNHR={n_sec_amine}): protonation at physiological pH drives "
            "pi-cation binding to Tyr652 and H-bonding to Thr623; attenuate amine pKa (< 7.5), "
            "introduce adjacent electronegative O/N/F, or replace with neutral amide/bioisostere."
        )
    if arom_rings >= 3:
        notes.append(
            f"Multiple aromatic rings ({arom_rings} >= 3) promote Phe656/Tyr652 pi-stacking; "
            "consider replacing one aryl ring with a saturated heterocycle."
        )
    if has_carboxylic_acid:
        notes.append(
            "Negatively charged carboxylic acid motif present, which generally attenuates "
            "hERG pore binding via electrostatic repulsion."
        )
    if not notes:
        notes.append(
            f"No classical pro-hERG pharmacophore red flags (logP={logp:.2f}, Fsp3={fsp3:.2f}, "
            f"TPSA={tpsa:.1f} A^2, aromatic rings={arom_rings}, basic aliphatic amines=0)."
        )

    return drivers, notes


def predict_herg(
    curated_or_smiles: MolInput,
    free_cmax_uM: Optional[float] = None,
    models_dir: Optional[Union[str, Path]] = None,
) -> HERGReport:
    """Predict ICH S7B hERG (KCNH2) cardiotoxicity with ISE-map AD and >= 30x free-Cmax margin.

    Parameters
    ----------
    curated_or_smiles : CuratedMolecule | rdkit.Chem.Mol | str
        Input molecule (standardized via ChEMBL curation if raw SMILES).
    free_cmax_uM : float, optional
        Unbound clinical peak plasma concentration in uM for >= 30-fold safety margin check.
    models_dir : str | Path, optional
        Directory containing ``herg.joblib`` (defaults to ``models/tab4/toxicity/``).
    """
    _, mol, warnings = resolve_curated_and_mol(curated_or_smiles, allow_raw_fallback=False)
    if mol is None:
        warnings.append("Invalid or excluded molecule: unable to run hERG cardiotoxicity model.")
        return HERGReport(
            free_cmax_uM=free_cmax_uM,
            risk_level="Unknown",
            warnings=warnings,
        )

    drivers, mitigation_notes = _analyze_herg_structural_drivers(mol)

    resolved_dir = _resolve_models_dir(models_dir)
    bundle = load_toxicity_bundle("herg.joblib", resolved_dir)

    if bundle is None:
        warnings.append(
            f"Offline hERG model artifact not found at {Path(resolved_dir) / 'herg.joblib'}; "
            "run scripts/train_tab4_models.py to generate trained Tab 4 models."
        )
        margin_fold: Optional[float] = None
        margin_ok: Optional[bool] = None
        if free_cmax_uM is not None:
            if free_cmax_uM <= 0.0:
                warnings.append("free_cmax_uM must be > 0 to compute hERG safety margin.")
            else:
                margin_fold = round(HERG_BINARY_CUTOFF_UM / float(free_cmax_uM), 3)
                margin_ok = bool(margin_fold >= HERG_MIN_SAFETY_MARGIN_FOLD)
        return HERGReport(
            free_cmax_uM=free_cmax_uM,
            safety_margin_fold=margin_fold,
            safety_margin_adequate=margin_ok,
            risk_level="Unknown",
            mitigation_notes=mitigation_notes,
            warnings=warnings,
        )

    X_2d, morgan_bits, physchem_raw = featurize_for_bundle(mol, bundle)
    ad_result = assess_ad_safely(bundle, morgan_bits, physchem_raw, top_k=5)

    task_type = str(bundle.get("task_type", "classification")).lower()
    threshold = float(bundle.get("threshold", 0.5))
    models_list = bundle.get("models")
    single_model = bundle.get("model")

    prob: Optional[float] = None
    uncertainty: Optional[float] = None
    predicted_pic50: Optional[float] = None
    predicted_ic50_uM: Optional[float] = None
    pred_label: Any = None
    evidence_notes: List[str] = [
        f"Pro-hERG structural drivers: logP={drivers['logP']}, Fsp3={drivers['Fsp3']}, "
        f"TPSA={drivers['TPSA']} A^2, aromatic_rings={drivers['aromatic_ring_count']}, "
        f"nRNR2={drivers['basic_tertiary_amine_nRNR2_count']}, "
        f"nRNHR={drivers['basic_secondary_amine_nRNHR_count']}."
    ]

    if task_type == "regression":
        if models_list:
            preds = [float(m.predict(X_2d)[0]) for m in models_list]
            predicted_pic50 = float(np.mean(preds))
            uncertainty = float(np.std(preds))
        elif single_model is not None:
            predicted_pic50 = float(single_model.predict(X_2d)[0])
        if predicted_pic50 is not None:
            predicted_ic50_uM = float(10.0 ** (6.0 - predicted_pic50))
            prob = float(1.0 / (1.0 + math.exp(-(predicted_pic50 - 5.0) * 2.5)))
            pred_label = int(predicted_ic50_uM <= HERG_BINARY_CUTOFF_UM)
    else:
        if models_list:
            probs = [float(m.predict_proba(X_2d)[0, 1]) for m in models_list]
            prob = float(np.mean(probs))
            uncertainty = float(np.std(probs))
            evidence_notes.append(
                f"MBDS balanced ensemble ({len(models_list)} models): mean blocker "
                f"probability={prob:.3f} +/- {uncertainty:.3f} at IC50 <= 10 uM (pK >= 5.0)."
            )
        elif single_model is not None:
            prob = float(single_model.predict_proba(X_2d)[0, 1])
            evidence_notes.append(
                f"hERG classifier blocker probability={prob:.3f} at IC50 <= 10 uM (pK >= 5.0)."
            )
        else:
            warnings.append("herg.joblib bundle contains neither 'models' nor 'model'.")
            return HERGReport(
                ad_result=ad_result,
                free_cmax_uM=free_cmax_uM,
                risk_level="Unknown",
                mitigation_notes=mitigation_notes,
                warnings=warnings,
            )
        pred_label = int(prob >= threshold)

    assert prob is not None
    prob = max(0.0, min(1.0, float(prob)))

    # ISE-map stratification: CL (0-5) and ADL (0-7).
    ise_cl = _compute_ise_cl(prob)
    ise_adl, ise_nn_dist = _compute_ise_adl(bundle, physchem_raw, ad_result)
    in_high_conf_ise = (ise_adl, ise_cl) in HIGH_CONFIDENCE_ISE_STRATA
    if in_high_conf_ise:
        evidence_notes.append(
            f"High-Confidence ISE-map Stratum (ADL={ise_adl}, CL={ise_cl}): "
            "validated high-precision stratum ((ADL, CL) in {(0,4), (0,5), (1,5)}; "
            "wiki/herg-cardiotoxicity.md)."
        )
    else:
        dist_str = f", NN_dist={ise_nn_dist:.3f}" if ise_nn_dist is not None else ""
        evidence_notes.append(
            f"ISE-map Stratum: ADL={ise_adl}/7, CL={ise_cl}/5{dist_str} "
            "(outside peak-confidence stratum {(0,4), (0,5), (1,5)})."
        )

    # Borderline 10 uM cutoff uncertainty band (pK ~ 5.0 +/- 0.5).
    borderline_flag = bool(0.35 <= prob <= 0.65)
    if borderline_flag:
        warnings.append(
            f"Borderline hERG blocker probability ({prob:.3f} in [0.35, 0.65]): "
            "falls within the 10 uM (pK ~ 5.0 +/- 0.5) experimental/model uncertainty band; "
            "minimize false negatives and confirm with patch-clamp electrophysiology."
        )

    # ICH S7B >= 30-fold free-Cmax safety margin calculation.
    safety_margin_fold: Optional[float] = None
    safety_margin_adequate: Optional[bool] = None
    if free_cmax_uM is not None:
        if free_cmax_uM <= 0.0:
            warnings.append("free_cmax_uM must be > 0 to evaluate the >= 30x hERG safety margin.")
        else:
            ref_ic50_uM = (
                predicted_ic50_uM
                if predicted_ic50_uM is not None
                else HERG_BINARY_CUTOFF_UM
            )
            safety_margin_fold = round(ref_ic50_uM / float(free_cmax_uM), 3)
            safety_margin_adequate = bool(safety_margin_fold >= HERG_MIN_SAFETY_MARGIN_FOLD)
            if predicted_ic50_uM is None:
                evidence_notes.append(
                    f"ICH S7B >= 30x safety margin evaluated against the 10 uM blocker cutoff "
                    f"(free Cmax={free_cmax_uM:.4g} uM -> {safety_margin_fold:.1f}x fold margin; "
                    f"requires free Cmax <= 0.333 uM at 10 uM cutoff)."
                )
            else:
                evidence_notes.append(
                    f"ICH S7B >= 30x safety margin: predicted IC50={predicted_ic50_uM:.3g} uM / "
                    f"free Cmax={free_cmax_uM:.4g} uM = {safety_margin_fold:.1f}x."
                )
            if not safety_margin_adequate:
                warnings.append(
                    f"Inadequate ICH S7B hERG safety margin ({safety_margin_fold:.1f}x < 30x "
                    f"at free Cmax={free_cmax_uM:.4g} uM); QT-prolongation / TdP risk elevated."
                )
            elif pred_label == 1:
                warnings.append(
                    "Compound is predicted as a hERG blocker (IC50 <= 10 uM), so true IC50 may be "
                    "substantially below 10 uM; measure experimental IC50 to verify >= 30x free-Cmax margin."
                )

    # Cryo-EM 7CN1 multi-pose structure-based docking trigger for low-similarity scaffolds.
    sb_docking_triggered = False
    if ad_result is not None and float(ad_result.max_tanimoto) < 0.5:
        sb_docking_triggered = True
        sb_msg = (
            f"Low structural similarity to hERG training set (max_tanimoto={ad_result.max_tanimoto:.3f} < 0.50): "
            "trigger structure-based multi-pose docking (top-5 pose average) into cryo-EM hERG pore "
            "PDB 7CN1 (Tyr652/Phe656/Thr623/Phe557) to rescue atypical scaffolds (wiki/herg-cardiotoxicity.md)."
        )
        warnings.append(sb_msg)
        mitigation_notes.append(sb_msg)

    if ad_result is not None and ad_result.warning:
        warnings.append(ad_result.warning)

    evidence_notes.append(
        "CiPA guidance: interpret hERG liability alongside non-hERG cardiac ion channels "
        "(Nav1.5, Cav1.2, 5-HT2B) and unbound clinical exposure (free Cmax)."
    )

    # Risk stratification.
    if pred_label == 1 or (safety_margin_adequate is False and prob >= 0.35):
        risk_level = "High"
    elif borderline_flag or safety_margin_adequate is False:
        risk_level = "Moderate"
    else:
        risk_level = "Low"

    endpoint_pred = EndpointPrediction(
        endpoint=str(bundle.get("endpoint", "hERG")),
        task_type=task_type,
        prediction=pred_label,
        probability=round(prob, 4),
        value=round(predicted_pic50, 4) if predicted_pic50 is not None else round(prob, 4),
        units=str(bundle.get("units", "probability (IC50 <= 10 uM)")),
        uncertainty=round(uncertainty, 4) if uncertainty is not None else None,
        risk_level=risk_level,
        ad_result=ad_result,
        model_name=str(bundle.get("model_name", "herg_mbds_xgboost")),
        model_version=str(bundle.get("model_version", "1.0")),
        calibration_metrics=dict(bundle.get("metrics") or {}),
        evidence_notes=evidence_notes,
        warnings=list(warnings),
    )

    return HERGReport(
        prediction=endpoint_pred,
        probability=round(prob, 4),
        predicted_pic50=round(predicted_pic50, 4) if predicted_pic50 is not None else None,
        predicted_ic50_uM=round(predicted_ic50_uM, 4) if predicted_ic50_uM is not None else None,
        ise_adl_level=ise_adl,
        ise_cl_level=ise_cl,
        ad_result=ad_result,
        free_cmax_uM=free_cmax_uM,
        safety_margin_fold=safety_margin_fold,
        safety_margin_adequate=safety_margin_adequate,
        borderline_10uM_flag=borderline_flag,
        sb_docking_triggered=sb_docking_triggered,
        sb_7cn1_mean_score=None,
        risk_level=risk_level,
        mitigation_notes=mitigation_notes,
        warnings=warnings,
    )
