"""DILIst/DILIrank hepatotoxicity prediction with Rule-of-Two and liver AOP sub-models.

Implements:
1. Offline DILIst/DILIrank QSAR classifier with DualAxisAD applicability domain.
2. Rule-of-Two (RO2) exposure-lipophilicity heuristic (daily_dose_mg >= 100 mg/day
   AND logP >= 3.0).
3. Mechanistic Liver Adverse Outcome Pathway (AOP) sub-signals:
   - BSEP (ABCB11) inhibition (AOP 27): optional model or physicochemical/anionic
     lipophilic transporter heuristic (MW > 400, logP > 3.0, anionic/lipophilic motif).
   - Nrf2/ARE oxidative stress (AOP 220): integrates Tox21 SR-ARE prediction (when
     supplied) with oxidative-stress structural alerts (PPV ~0.64 when paired).
   - Mitochondrial dysfunction (AOP 273): integrates Tox21 SR-MMP prediction (when
     supplied) with phenolic uncoupler and lipophilic cationic amphiphile alerts.
   - Reactive metabolite (RM) bioactivation SMARTS alerts.
4. Mandatory scientific guardrail flagging the ~55-65% external sensitivity ceiling
   and inability of structure-only models to predict immune-mediated idiosyncratic
   DILI or HLA genetic susceptibility.

Wiki Traceability:
- wiki/dili-hepatotoxicity.md
- wiki/adverse-outcome-pathways-aop.md
- wiki/applicability-domain-and-splitting.md
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any, Dict, List, Optional, Union

from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

from safety.schemas import (
    AOPTox21Report,
    DILIReport,
    DualAxisADResult,
    EndpointPrediction,
)
from toxicity.toxicophores import (
    MolInput,
    _resolve_models_dir,
    assess_ad_safely,
    clear_shared_bundle_cache,
    featurize_for_bundle,
    load_toxicity_bundle,
    resolve_curated_and_mol,
    screen_dili_alerts,
)

logger = logging.getLogger(__name__)

# Mandatory wiki guardrail (wiki/dili-hepatotoxicity.md).
DILI_SENSITIVITY_GUARDRAIL: str = (
    "Structure-only DILI models achieve only ~55-65% external sensitivity and cannot "
    "predict immune-mediated idiosyncratic DILI, HLA genetic susceptibility, or host "
    "DME/transporter polymorphisms; a negative prediction does NOT rule out clinical hepatotoxicity."
)

# Rule-of-Two thresholds (wiki/dili-hepatotoxicity.md).
RO2_DOSE_THRESHOLD_MG: float = 100.0
RO2_LOGP_THRESHOLD: float = 3.0

# Anionic / acidic BSEP (ABCB11) transport recognition motifs (AOP 27).
_BSEP_ANIONIC_PATS = tuple(
    p
    for p in (
        Chem.MolFromSmarts("[CX3](=O)[OX2H1,OX1-]"),         # Carboxylic acid
        Chem.MolFromSmarts("[SX4](=O)(=O)[OX2H1,OX1-]"),     # Sulfonic acid / sulfate
        Chem.MolFromSmarts("[SX4](=O)(=O)[NX3;H1,H0]C=O"),   # Acylsulfonamide
        Chem.MolFromSmarts("[c]S(=O)(=O)[NH1,NH2]"),         # Aryl sulfonamide
        Chem.MolFromSmarts("c1nnn[nH]1"),                    # Tetrazole bioisostere
        Chem.MolFromSmarts("[PX4](=O)([OX2H1,OX1-])"),       # Phosphate / phosphonate
    )
    if p is not None
)


def clear_model_cache() -> None:
    """Clear the cached DILI .joblib artifact loader."""
    clear_shared_bundle_cache()


def _evaluate_bsep_aop27(
    mol: Chem.Mol,
    mw: float,
    logp: float,
    resolved_dir: str,
) -> EndpointPrediction:
    """Evaluate BSEP (ABCB11) cholestatic inhibition risk (AOP 27)."""
    bsep_bundle = load_toxicity_bundle("bsep.joblib", resolved_dir)
    if bsep_bundle is not None and bsep_bundle.get("model") is not None:
        X_2d, morgan_bits, physchem_raw = featurize_for_bundle(mol, bsep_bundle)
        ad_res = assess_ad_safely(bsep_bundle, morgan_bits, physchem_raw, top_k=5)
        prob = float(bsep_bundle["model"].predict_proba(X_2d)[0, 1])
        thr = float(bsep_bundle.get("threshold", 0.5))
        pred = int(prob >= thr)
        risk = "High" if prob >= max(thr, 0.65) else "Moderate" if prob >= 0.35 else "Low"
        return EndpointPrediction(
            endpoint="BSEP_Inhibition_AOP27",
            task_type="classification",
            prediction=pred,
            probability=round(prob, 4),
            value=round(prob, 4),
            units="probability",
            risk_level=risk,
            ad_result=ad_res,
            model_name=str(bsep_bundle.get("model_name", "bsep_classifier")),
            model_version=str(bsep_bundle.get("model_version", "1.0")),
            calibration_metrics=dict(bsep_bundle.get("metrics") or {}),
            evidence_notes=[
                "AOP 27 (BSEP/ABCB11 inhibition -> intracellular bile acid accumulation -> cholestasis)."
            ],
        )

    # Physicochemical & anionic-lipophilic transporter heuristic (wiki/dili-hepatotoxicity.md).
    has_mw = mw > 400.0
    has_logp = logp > 3.0
    has_anionic = any(mol.HasSubstructMatch(pat) for pat in _BSEP_ANIONIC_PATS)
    high_lipophilic_bulk = mw > 450.0 and logp > 3.5

    notes: List[str] = [
        f"AOP 27 BSEP/ABCB11 physicochemical screen: MW={mw:.1f} Da (>400: {has_mw}), "
        f"logP={logp:.2f} (>3.0: {has_logp}), anionic/acidic transport motif={has_anionic}."
    ]
    if has_mw and has_logp and has_anionic:
        risk_level = "High"
        pred_val = 1
        notes.append(
            "High BSEP inhibition risk: lipophilic high-MW anion matches canonical bile-salt "
            "transporter inhibitor profile; cholestatic DILI monitoring recommended."
        )
    elif (has_mw and has_logp) or (has_anionic and high_lipophilic_bulk):
        risk_level = "Moderate"
        pred_val = 1
        notes.append(
            "Moderate BSEP inhibition risk: elevated molecular weight and lipophilicity "
            "(MW > 400, logP > 3.0) favor BSEP/MRP4 transporter competition."
        )
    else:
        risk_level = "Low"
        pred_val = 0
        notes.append(
            "Low heuristic BSEP inhibition risk (below MW > 400 & logP > 3.0 cholestasis profile)."
        )

    return EndpointPrediction(
        endpoint="BSEP_Inhibition_AOP27",
        task_type="classification",
        prediction=pred_val,
        probability=None,
        value=float(pred_val),
        units="heuristic_flag",
        risk_level=risk_level,
        model_name="bsep_physchem_aop27_heuristic",
        model_version="1.0",
        evidence_notes=notes,
        warnings=[
            "Heuristic BSEP (AOP 27) physicochemical screen (no offline bsep.joblib trained); "
            "confirm with in vitro BSEP vesicle/MRP4 transport assay."
        ],
    )


def _evaluate_nrf2_aop220(
    oxidative_alerts: List[Dict[str, Any]],
    tox21_report: Optional[AOPTox21Report],
) -> EndpointPrediction:
    """Evaluate Nrf2/ARE oxidative stress (AOP 220) combining Tox21 SR-ARE + SMARTS alerts."""
    sr_are_pred: Optional[EndpointPrediction] = None
    if tox21_report is not None and tox21_report.tox21_endpoints:
        sr_are_pred = tox21_report.tox21_endpoints.get("SR-ARE")

    sr_are_pos = bool(sr_are_pred is not None and sr_are_pred.prediction == 1)
    alert_pos = len(oxidative_alerts) > 0
    alert_names = [a["name"] for a in oxidative_alerts]

    notes: List[str] = []
    if sr_are_pred is not None and sr_are_pred.probability is not None:
        notes.append(
            f"Tox21 SR-ARE (Nrf2/ARE) model: probability={sr_are_pred.probability:.3f}, "
            f"active={sr_are_pos}."
        )
    else:
        notes.append("Tox21 SR-ARE model prediction not supplied; relying on oxidative-stress SMARTS alerts.")

    if alert_pos:
        notes.append(
            f"Oxidative-stress structural alerts matched ({len(oxidative_alerts)}): "
            + ", ".join(alert_names)
            + "."
        )
    else:
        notes.append("No oxidative-stress SMARTS alerts matched.")

    if sr_are_pos and alert_pos:
        risk_level = "High"
        pred_val = 1
        notes.append(
            "Consensus AOP 220 signal: paired oxidative-stress alerts + Nrf2/ARE activation "
            "(reported PPV = 0.64 for hepatotoxicity; wiki/dili-hepatotoxicity.md)."
        )
    elif sr_are_pos or alert_pos:
        risk_level = "Moderate"
        pred_val = 1
    else:
        risk_level = "Low"
        pred_val = 0

    return EndpointPrediction(
        endpoint="Nrf2_ARE_Oxidative_Stress_AOP220",
        task_type="classification",
        prediction=pred_val,
        probability=sr_are_pred.probability if sr_are_pred is not None else None,
        value=sr_are_pred.probability if sr_are_pred is not None else float(pred_val),
        units="probability" if (sr_are_pred is not None and sr_are_pred.probability is not None) else "alert_flag",
        risk_level=risk_level,
        ad_result=sr_are_pred.ad_result if sr_are_pred is not None else None,
        model_name="nrf2_aop220_tox21_smarts_hybrid",
        model_version="1.0",
        evidence_notes=notes,
    )


def _evaluate_mitochondrial_aop273(
    mito_alerts: List[Dict[str, Any]],
    tox21_report: Optional[AOPTox21Report],
) -> EndpointPrediction:
    """Evaluate mitochondrial dysfunction (AOP 273) combining Tox21 SR-MMP + uncoupler/amphiphile alerts."""
    sr_mmp_pred: Optional[EndpointPrediction] = None
    if tox21_report is not None and tox21_report.tox21_endpoints:
        sr_mmp_pred = tox21_report.tox21_endpoints.get("SR-MMP")

    sr_mmp_pos = bool(sr_mmp_pred is not None and sr_mmp_pred.prediction == 1)
    alert_pos = len(mito_alerts) > 0
    alert_names = [a["name"] for a in mito_alerts]

    notes: List[str] = []
    if sr_mmp_pred is not None and sr_mmp_pred.probability is not None:
        notes.append(
            f"Tox21 SR-MMP (mitochondrial membrane potential) model: "
            f"probability={sr_mmp_pred.probability:.3f}, active={sr_mmp_pos}."
        )
    else:
        notes.append("Tox21 SR-MMP model prediction not supplied; relying on mitochondrial uncoupler/amphiphile alerts.")

    if alert_pos:
        notes.append(
            f"Mitochondrial uncoupler / cationic amphiphile alerts matched ({len(mito_alerts)}): "
            + ", ".join(alert_names)
            + "."
        )
    else:
        notes.append("No mitochondrial uncoupler or lipophilic cationic amphiphile alerts matched.")

    if sr_mmp_pos and alert_pos:
        risk_level = "High"
        pred_val = 1
        notes.append(
            "Consensus AOP 273 mitochondrial toxicity signal: both SR-MMP depolarization and "
            "structural uncoupler/amphiphile alerts active."
        )
    elif sr_mmp_pos or alert_pos:
        risk_level = "Moderate"
        pred_val = 1
    else:
        risk_level = "Low"
        pred_val = 0

    return EndpointPrediction(
        endpoint="Mitochondrial_Toxicity_AOP273",
        task_type="classification",
        prediction=pred_val,
        probability=sr_mmp_pred.probability if sr_mmp_pred is not None else None,
        value=sr_mmp_pred.probability if sr_mmp_pred is not None else float(pred_val),
        units="probability" if (sr_mmp_pred is not None and sr_mmp_pred.probability is not None) else "alert_flag",
        risk_level=risk_level,
        ad_result=sr_mmp_pred.ad_result if sr_mmp_pred is not None else None,
        model_name="mito_aop273_tox21_smarts_hybrid",
        model_version="1.0",
        evidence_notes=notes,
    )


def _check_hili_botanical_drift(
    mol: Chem.Mol,
    mw: float,
    ad_result: Optional[DualAxisADResult],
) -> bool:
    """Flag natural-product / botanical-like scaffolds prone to HILI chemical-space drift."""
    fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
    n_chiral = len(Chem.FindMolChiralCenters(mol, includeUnassigned=True))
    n_oxygens = sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 8)
    is_np_like = (mw > 550.0 and n_chiral >= 4 and fsp3 >= 0.45) or (
        mw > 500.0 and n_oxygens >= 7 and n_chiral >= 5
    )
    if is_np_like:
        return True
    if ad_result is not None and not ad_result.in_domain and n_chiral >= 4 and n_oxygens >= 5:
        return True
    return False


def predict_dili(
    curated_or_smiles: MolInput,
    daily_dose_mg: Optional[float] = None,
    tox21_report: Optional[AOPTox21Report] = None,
    models_dir: Optional[Union[str, Path]] = None,
) -> DILIReport:
    """Predict hepatotoxicity combining DILIst/DILIrank QSAR, Rule-of-Two, and Liver AOPs.

    Parameters
    ----------
    curated_or_smiles : CuratedMolecule | rdkit.Chem.Mol | str
        Input molecule (standardized via ChEMBL curation if raw SMILES).
    daily_dose_mg : float, optional
        Expected human daily oral dose (mg/day) for Rule-of-Two (RO2) evaluation.
    tox21_report : AOPTox21Report, optional
        Pre-computed Tox21 report supplying SR-ARE (AOP 220) and SR-MMP (AOP 273) calls.
    models_dir : str | Path, optional
        Directory containing ``dili.joblib`` (defaults to ``models/tab4/toxicity/``).
    """
    _, mol, warnings = resolve_curated_and_mol(curated_or_smiles, allow_raw_fallback=False)
    warnings.append(DILI_SENSITIVITY_GUARDRAIL)

    if mol is None:
        warnings.append("Invalid or excluded molecule: unable to run DILI hepatotoxicity model.")
        return DILIReport(
            rule_of_two_daily_dose_mg=daily_dose_mg,
            risk_level="Unknown",
            warnings=warnings,
        )

    mw = float(Descriptors.MolWt(mol))
    logp = float(Descriptors.MolLogP(mol))
    evidence_notes: List[str] = []

    # 1. Rule-of-Two (RO2): daily_dose_mg >= 100 mg AND logP >= 3.0.
    ro2_triggered: Optional[bool]
    if daily_dose_mg is not None:
        ro2_triggered = bool(daily_dose_mg >= RO2_DOSE_THRESHOLD_MG and logp >= RO2_LOGP_THRESHOLD)
        if ro2_triggered:
            evidence_notes.append(
                f"Rule-of-Two (RO2) TRIGGERED: daily dose={daily_dose_mg:.1f} mg/day (>= 100 mg) "
                f"AND logP={logp:.2f} (>= 3.0) indicates elevated clinical DILI risk."
            )
        else:
            evidence_notes.append(
                f"Rule-of-Two (RO2) not triggered: daily dose={daily_dose_mg:.1f} mg/day, "
                f"logP={logp:.2f} (requires both dose >= 100 mg AND logP >= 3.0)."
            )
    else:
        ro2_triggered = None
        if logp >= RO2_LOGP_THRESHOLD:
            evidence_notes.append(
                f"Dose-dependent RO2 risk: logP={logp:.2f} >= 3.0 (daily_dose_mg not provided; "
                "Rule-of-Two will trigger if clinical daily dose >= 100 mg/day)."
            )
        else:
            evidence_notes.append(
                f"logP={logp:.2f} < 3.0 (below RO2 lipophilicity threshold; daily_dose_mg not provided)."
            )

    # 2. Structural alerts & Liver AOP sub-signals (BSEP, Nrf2/ARE, Mitochondria).
    resolved_dir = _resolve_models_dir(models_dir)
    dili_alerts = screen_dili_alerts(mol)
    rm_alerts = dili_alerts["reactive_metabolite_alerts"]
    ox_alerts = dili_alerts["oxidative_stress_alerts"]
    mito_alerts = dili_alerts["mitochondrial_alerts"]

    bsep_pred = _evaluate_bsep_aop27(mol, mw, logp, resolved_dir)
    nrf2_pred = _evaluate_nrf2_aop220(ox_alerts, tox21_report)
    mito_pred = _evaluate_mitochondrial_aop273(mito_alerts, tox21_report)

    if rm_alerts:
        evidence_notes.append(
            f"Reactive metabolite (RM) bioactivation alerts ({len(rm_alerts)}): "
            + ", ".join(a["name"] for a in rm_alerts)
            + "."
        )

    # 3. DILIst / DILIrank QSAR model inference.
    bundle = load_toxicity_bundle("dili.joblib", resolved_dir)
    if bundle is None or (bundle.get("model") is None and not bundle.get("models")):
        warnings.append(
            f"Offline DILI model artifact not found at {Path(resolved_dir) / 'dili.joblib'}; "
            "run scripts/train_tab4_models.py to generate trained Tab 4 models."
        )
        hili_drift = _check_hili_botanical_drift(mol, mw, None)
        if hili_drift:
            warnings.append(
                "Natural-product / botanical-like scaffold detected: elevated HILI "
                "applicability-domain drift risk (wiki/dili-hepatotoxicity.md)."
            )
        fallback_risk = (
            "High"
            if ro2_triggered is True
            else "Moderate"
            if (rm_alerts or bsep_pred.risk_level == "High")
            else "Unknown"
        )
        return DILIReport(
            rule_of_two_triggered=ro2_triggered,
            rule_of_two_logp=round(logp, 3),
            rule_of_two_daily_dose_mg=daily_dose_mg,
            bsep_inhibition=bsep_pred,
            nrf2_oxidative_stress=nrf2_pred,
            mitochondrial_toxicity=mito_pred,
            reactive_metabolite_alerts=rm_alerts,
            hili_botanical_drift_flag=hili_drift,
            risk_level=fallback_risk,
            evidence_notes=evidence_notes,
            warnings=warnings,
        )

    X_2d, morgan_bits, physchem_raw = featurize_for_bundle(mol, bundle)
    ad_result = assess_ad_safely(bundle, morgan_bits, physchem_raw, top_k=5)

    models_list = bundle.get("models")
    if models_list:
        probs = [float(m.predict_proba(X_2d)[0, 1]) for m in models_list]
        prob = float(sum(probs) / len(probs))
        uncertainty: Optional[float] = float(
            (sum((p - prob) ** 2 for p in probs) / len(probs)) ** 0.5
        )
    else:
        prob = float(bundle["model"].predict_proba(X_2d)[0, 1])
        uncertainty = None

    prob = max(0.0, min(1.0, prob))
    threshold = float(bundle.get("threshold", 0.5))
    pred_label = int(prob >= threshold)

    if ad_result is not None and ad_result.warning:
        warnings.append(ad_result.warning)

    hili_drift = _check_hili_botanical_drift(mol, mw, ad_result)
    if hili_drift:
        warnings.append(
            "Natural-product / botanical-like scaffold detected: elevated HILI "
            "applicability-domain drift risk (wiki/dili-hepatotoxicity.md)."
        )

    # Aggregate DILI risk level combining QSAR, Rule-of-Two, and Liver AOP signals.
    elevated_aop_count = sum(
        1
        for ep in (bsep_pred, nrf2_pred, mito_pred)
        if ep.risk_level in ("High", "Moderate")
    )
    if pred_label == 1 or ro2_triggered is True or (elevated_aop_count >= 2 and len(rm_alerts) > 0):
        risk_level = "High"
    elif prob >= 0.35 or len(rm_alerts) > 0 or elevated_aop_count >= 1:
        risk_level = "Moderate"
    else:
        risk_level = "Low"

    evidence_notes.insert(
        0,
        f"DILIst/DILIrank QSAR model probability={prob:.3f} (threshold={threshold:.2f}, "
        f"call={'DILI-Positive' if pred_label == 1 else 'DILI-Negative'}).",
    )

    endpoint_pred = EndpointPrediction(
        endpoint=str(bundle.get("endpoint", "DILI")),
        task_type=str(bundle.get("task_type", "classification")),
        prediction=pred_label,
        probability=round(prob, 4),
        value=round(prob, 4),
        units=str(bundle.get("units", "probability")),
        uncertainty=round(uncertainty, 4) if uncertainty is not None else None,
        risk_level=risk_level,
        ad_result=ad_result,
        model_name=str(bundle.get("model_name", "dili_xgboost")),
        model_version=str(bundle.get("model_version", "1.0")),
        calibration_metrics=dict(bundle.get("metrics") or {}),
        evidence_notes=list(evidence_notes),
        warnings=list(warnings),
    )

    return DILIReport(
        prediction=endpoint_pred,
        probability=round(prob, 4),
        ad_result=ad_result,
        rule_of_two_triggered=ro2_triggered,
        rule_of_two_logp=round(logp, 3),
        rule_of_two_daily_dose_mg=daily_dose_mg,
        bsep_inhibition=bsep_pred,
        nrf2_oxidative_stress=nrf2_pred,
        mitochondrial_toxicity=mito_pred,
        reactive_metabolite_alerts=rm_alerts,
        hili_botanical_drift_flag=hili_drift,
        risk_level=risk_level,
        evidence_notes=evidence_notes,
        warnings=warnings,
    )
