"""ICH M7 two-system consensus Ames mutagenicity prediction (QSAR + toxicophores + 3D planarity).

Implements:
1. Offline TDC/Hansen Ames QSAR classifier with DualAxisAD applicability domain.
2. Rule-based mutagenic toxicophore screening (Kazius et al., 2005) honoring the
   mandatory ortho-steric detoxification exception for nitroaromatics and 3+ fused
   polycyclic aromatic DNA intercalation alerts.
3. Fast ETKDGv3 3D planarity descriptors (Plane of Best Fit / PBF and
   SpherocityIndex) aligned with DNA intercalation frameshift SAR (KE 1635 / KE 1194).
4. ICH M7 two-system consensus logic:
   - ``Positive (Consensus)``: both statistical QSAR and toxicophore alerts positive.
   - ``Discordant (Expert Review Required)``: statistical QSAR and alerts disagree.
   - ``Negative (Consensus)``: both negative and In-Domain.
   - ``Negative (Out-of-Domain — Low Confidence)``: both negative and Out-of-Domain.
5. Mandatory scientific guardrail noting the ~85% Ames reproducibility ceiling, lack
   of strain/S9 metadata in TDC, and exclusion of clastogenicity/aneugenicity.

Wiki Traceability:
- wiki/mutagenicity-ames-and-toxicophores.md
- wiki/adverse-outcome-pathways-aop.md
- wiki/applicability-domain-and-splitting.md
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import List, Optional, Union

from safety.schemas import AMESReport, EndpointPrediction
from toxicity.toxicophores import (
    MolInput,
    _resolve_models_dir,
    assess_ad_safely,
    clear_shared_bundle_cache,
    compute_planarity_descriptors,
    featurize_for_bundle,
    load_toxicity_bundle,
    resolve_curated_and_mol,
    screen_mutagenic_toxicophores,
)

logger = logging.getLogger(__name__)

# Mandatory wiki guardrail (wiki/mutagenicity-ames-and-toxicophores.md).
AMES_SCOPE_GUARDRAIL: str = (
    "Ames bacterial reverse mutation (OECD TG 471; ~85% inter-laboratory reproducibility "
    "ceiling; no strain or S9 metabolic activation metadata in TDC) detects gene/point "
    "mutations only and does NOT cover clastogenicity (chromosomal aberrations) or "
    "aneugenicity; pair with in vitro micronucleus/mammalian assays per ICH S2(R1)."
)


def clear_model_cache() -> None:
    """Clear the cached AMES .joblib artifact loader."""
    clear_shared_bundle_cache()


def predict_ames(
    curated_or_smiles: MolInput,
    models_dir: Optional[Union[str, Path]] = None,
) -> AMESReport:
    """Predict Ames bacterial mutagenicity with ICH M7 statistical + rule-based consensus.

    Parameters
    ----------
    curated_or_smiles : CuratedMolecule | rdkit.Chem.Mol | str
        Input molecule (standardized via ChEMBL curation if raw SMILES).
    models_dir : str | Path, optional
        Directory containing ``ames.joblib`` (defaults to ``models/tab4/toxicity/``).
    """
    _, mol, warnings = resolve_curated_and_mol(curated_or_smiles, allow_raw_fallback=False)
    warnings.append(AMES_SCOPE_GUARDRAIL)

    if mol is None:
        warnings.append("Invalid or excluded molecule: unable to run Ames mutagenicity model.")
        return AMESReport(
            ich_m7_consensus="Inconclusive",
            risk_level="Unknown",
            warnings=warnings,
        )

    # 1. Rule-based mutagenic toxicophores (with ortho-steric nitroaromatic exception).
    tox_res = screen_mutagenic_toxicophores(mol)
    alerts = tox_res["alerts"]
    steric_exceptions = tox_res["steric_detoxification_exceptions"]
    alert_pos = len(alerts) > 0

    # 2. 3D planarity descriptors (ETKDGv3 PBF & SpherocityIndex).
    planarity = compute_planarity_descriptors(mol)
    pbf = planarity.get("planarity_pbf")
    spherocity = planarity.get("spherocity_index")

    evidence_notes: List[str] = []
    if alerts:
        evidence_notes.append(
            f"Mutagenic toxicophore alerts triggered ({len(alerts)}): "
            + ", ".join(a["name"] for a in alerts)
            + "."
        )
    else:
        evidence_notes.append("No active Kazius (2005) mutagenic toxicophore alerts triggered.")

    if steric_exceptions:
        evidence_notes.extend(steric_exceptions)

    if pbf is not None and spherocity is not None:
        planar_note = (
            " (highly planar scaffold — elevated DNA intercalation potential; KE 1635/1194)"
            if planarity.get("is_highly_planar")
            else ""
        )
        evidence_notes.append(
            f"3D Planarity (ETKDGv3): PBF={pbf:.4f}, SpherocityIndex={spherocity:.4f}{planar_note}."
        )
    elif planarity.get("warnings"):
        warnings.extend(planarity["warnings"])

    # 3. Statistical QSAR model inference.
    resolved_dir = _resolve_models_dir(models_dir)
    bundle = load_toxicity_bundle("ames.joblib", resolved_dir)

    if bundle is None or (bundle.get("model") is None and not bundle.get("models")):
        warnings.append(
            f"Offline AMES model artifact not found at {Path(resolved_dir) / 'ames.joblib'}; "
            "run scripts/train_tab4_models.py to generate trained Tab 4 models."
        )
        consensus = (
            "Discordant (Expert Review Required)"
            if alert_pos
            else "Inconclusive (Statistical QSAR Unavailable)"
        )
        risk_level = "Moderate" if alert_pos else "Unknown"
        return AMESReport(
            toxicophore_alerts=alerts,
            steric_detoxification_exceptions=steric_exceptions,
            planarity_pbf=pbf,
            spherocity_index=spherocity,
            ich_m7_consensus=consensus,
            risk_level=risk_level,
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
    qsar_pos = bool(prob >= threshold)
    is_ood = bool(
        ad_result is not None
        and (not ad_result.in_domain or ad_result.ad_status == "Out-of-Domain")
    )

    if ad_result is not None and ad_result.warning:
        warnings.append(ad_result.warning)

    # 4. ICH M7 Two-System Consensus (Statistical QSAR + Rule-Based Toxicophores).
    if qsar_pos and alert_pos:
        ich_m7_consensus = "Positive (Consensus)"
        risk_level = "High"
    elif qsar_pos != alert_pos:
        ich_m7_consensus = "Discordant (Expert Review Required)"
        risk_level = "Moderate"
        if steric_exceptions and qsar_pos and not alert_pos:
            evidence_notes.append(
                "Note: Statistical QSAR scored positive while the nitroaromatic rule alert "
                "was suppressed by the ortho-steric detoxification exception; expert ICH M7 "
                "read-across review is recommended."
            )
    elif not is_ood:
        ich_m7_consensus = "Negative (Consensus)"
        risk_level = "Low"
    else:
        ich_m7_consensus = "Negative (Out-of-Domain — Low Confidence)"
        risk_level = "Moderate"
        warnings.append(
            "Both QSAR and rule-based screens are negative, but the molecule is Out-of-Domain; "
            "ICH M7 negative call has low confidence and requires experimental Ames verification."
        )

    evidence_notes.insert(
        0,
        f"Statistical Ames QSAR probability={prob:.3f} (threshold={threshold:.2f}, "
        f"call={'Mutagenic' if qsar_pos else 'Non-Mutagenic'}); ICH M7 consensus: {ich_m7_consensus}.",
    )

    endpoint_pred = EndpointPrediction(
        endpoint=str(bundle.get("endpoint", "AMES")),
        task_type=str(bundle.get("task_type", "classification")),
        prediction=int(qsar_pos),
        probability=round(prob, 4),
        value=round(prob, 4),
        units=str(bundle.get("units", "probability")),
        uncertainty=round(uncertainty, 4) if uncertainty is not None else None,
        risk_level=risk_level,
        ad_result=ad_result,
        model_name=str(bundle.get("model_name", "ames_xgboost")),
        model_version=str(bundle.get("model_version", "1.0")),
        calibration_metrics=dict(bundle.get("metrics") or {}),
        evidence_notes=list(evidence_notes),
        warnings=list(warnings),
    )

    return AMESReport(
        prediction=endpoint_pred,
        probability=round(prob, 4),
        ad_result=ad_result,
        toxicophore_alerts=alerts,
        steric_detoxification_exceptions=steric_exceptions,
        planarity_pbf=pbf,
        spherocity_index=spherocity,
        ich_m7_consensus=ich_m7_consensus,
        risk_level=risk_level,
        evidence_notes=evidence_notes,
        warnings=warnings,
    )
