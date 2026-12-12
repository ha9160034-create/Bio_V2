"""Acute oral toxicity (LD50 / GHS), Tox21 12-pathway AOP mapping, ClinTox, and
mechanistic nephrotoxicity/neurotoxicity screening.

Implements:
1. ``predict_acute_toxicity``: Offline LD50_Zhu regressor converting molar
   log(1/(mol/kg)) predictions to mg/kg via curated parent molecular weight,
   UN GHS Rev. 10 Classes I-VI hazard classification, WHO < 5 mg/kg highly toxic
   flagging, and vectorized top-3 nearest training analog read-across.
2. ``predict_aop_tox21``: Offline 12-pathway Tox21 suite (7 NR + 5 SR) mapped to
   OECD Adverse Outcome Pathway (AOP) MIE -> KE -> AO chains with mandatory
   non-apical caveat.
3. ``predict_clintox``: Offline ClinTox clinical trial toxicity classifier paired
   with explicit PrOCTOR target-biology vs structure-only QED (AUROC 0.581) and
   indication-context guardrails.
4. ``screen_nephro_neuro_mechanistic``: Transparent rule/MIE-level nephrotoxicity
   and BBB-informed neurotoxicity screening explicitly labeled as mechanistic
   (not apical in vivo proof).

Wiki Traceability:
- wiki/acute-toxicity-ld50-ghs-and-protox.md
- wiki/adverse-outcome-pathways-aop.md
- wiki/clinical-toxicity-clintox-and-sider.md
- wiki/applicability-domain-and-splitting.md
"""

from __future__ import annotations

import logging
import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple, Union

import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

from safety.schemas import (
    ADMETReport,
    AOPTox21Report,
    AcuteToxicityReport,
    ClinToxReport,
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
    vectorized_packed_tanimoto,
)

logger = logging.getLogger(__name__)

# Mandatory AOP caveat (wiki/adverse-outcome-pathways-aop.md).
AOP_NON_APICAL_CAVEAT: str = (
    "MIE/Tox21 activation or structural alerts alone do NOT guarantee an in vivo "
    "apical adverse outcome."
)

# Mandatory Acute LD50 caveat (wiki/acute-toxicity-ld50-ghs-and-protox.md).
LD50_UNCERTAINTY_CAVEAT: str = (
    "Rodent oral LD50 models exhibit substantial experimental noise (typical external "
    "R^2 ceiling ~0.60-0.65, RMSE ~0.55-0.64 log units) and cross-species extrapolation "
    "uncertainty to humans; always inspect the top-3 nearest training analogs and AD."
)

# Mandatory ClinTox / PrOCTOR guardrails (wiki/clinical-toxicity-clintox-and-sider.md).
CLINTOX_QED_PROCTOR_GUARDRAIL: str = (
    "Structure-only drug-likeness rules fail to discriminate clinical trial toxicity "
    "(QED AUROC = 0.581, p = 0.1069; Lipinski Ro5 specificity = 0.27); peak clinical "
    "safety prediction requires target-biology features (PrOCTOR GTEx tissue expression, "
    "gene network connectivity, ExAC LoF: AUROC 0.8263 vs structure-only accuracy 0.6708)."
)
CLINTOX_INDICATION_GUARDRAIL: str = (
    "Clinical toxicity tolerance is indication-dependent (e.g., oncology agents accept "
    "narrower therapeutic indices than chronic metabolic drugs), and >2/3 of clinical "
    "trial failures are due to efficacy, commercial, or strategic causes rather than toxicity."
)

# Canonical 12 Tox21 pathways (7 Nuclear Receptor + 5 Stress Response) mapped to OECD AOPs.
TOX21_NR_ASSAYS: Tuple[str, ...] = (
    "NR-AR",
    "NR-AR-LBD",
    "NR-AhR",
    "NR-Aromatase",
    "NR-ER",
    "NR-ER-LBD",
    "NR-PPAR-gamma",
)
TOX21_SR_ASSAYS: Tuple[str, ...] = (
    "SR-ARE",
    "SR-ATAD5",
    "SR-HSE",
    "SR-MMP",
    "SR-p53",
)
TOX21_ALL_ASSAYS: Tuple[str, ...] = TOX21_NR_ASSAYS + TOX21_SR_ASSAYS

TOX21_AOP_MAP: Dict[str, Dict[str, Any]] = {
    "NR-AR": {
        "group": "NR",
        "aop_id": "AOP 23 / AOP 19",
        "mie": "Androgen Receptor (AR) agonism/antagonism",
        "key_events": [
            "Altered AR-dependent gene transcription",
            "Disrupted steroid hormone signaling & gonadal homeostasis",
        ],
        "adverse_outcome": "Endocrine disruption / impaired male reproductive development",
    },
    "NR-AR-LBD": {
        "group": "NR",
        "aop_id": "AOP 23 / AOP 19",
        "mie": "Direct Androgen Receptor Ligand-Binding Domain (AR-LBD) binding",
        "key_events": [
            "Direct AR-LBD conformational modulation",
            "Altered androgen-responsive tissue signaling",
        ],
        "adverse_outcome": "Endocrine disruption / reproductive toxicity",
    },
    "NR-AhR": {
        "group": "NR",
        "aop_id": "AOP 21 / AOP 57",
        "mie": "Aryl Hydrocarbon Receptor (AhR) activation",
        "key_events": [
            "CYP1A1/1A2 induction & xenobiotic metabolic perturbation",
            "Altered hepatic lipid transport and oxidative stress",
        ],
        "adverse_outcome": "Hepatic steatosis, immunotoxicity, or dioxin-like toxicity",
    },
    "NR-Aromatase": {
        "group": "NR",
        "aop_id": "AOP 25 / AOP 7",
        "mie": "Aromatase (CYP19A1) inhibition",
        "key_events": [
            "Reduced conversion of androgens to estrogens",
            "Decreased plasma 17beta-estradiol concentrations",
        ],
        "adverse_outcome": "Steroidogenesis disruption / reproductive dysfunction",
    },
    "NR-ER": {
        "group": "NR",
        "aop_id": "AOP 29 / AOP 167",
        "mie": "Estrogen Receptor alpha (ER) activation",
        "key_events": [
            "Estrogen-responsive element transcriptional activation",
            "Altered hormone-sensitive tissue proliferation",
        ],
        "adverse_outcome": "Estrogenic endocrine disruption / proliferative pathology",
    },
    "NR-ER-LBD": {
        "group": "NR",
        "aop_id": "AOP 29 / AOP 167",
        "mie": "Direct Estrogen Receptor Ligand-Binding Domain (ER-LBD) binding",
        "key_events": [
            "Direct ER-LBD agonist/antagonist recruitment",
            "Perturbed estrogenic endocrine signaling",
        ],
        "adverse_outcome": "Estrogenic endocrine / reproductive disruption",
    },
    "NR-PPAR-gamma": {
        "group": "NR",
        "aop_id": "AOP 34 / AOP 61",
        "mie": "Peroxisome Proliferator-Activated Receptor gamma (PPAR-gamma) activation",
        "key_events": [
            "Upregulation of lipogenic and adipogenic gene programs",
            "Intracellular triglyceride accumulation in hepatocytes/adipocytes",
        ],
        "adverse_outcome": "Hepatic steatosis / metabolic & fluid-retention liability",
    },
    "SR-ARE": {
        "group": "SR",
        "aop_id": "AOP 220",
        "mie": "Keap1 thiol modification / ROS-induced Nrf2/ARE pathway activation",
        "key_events": [
            "KE 1634 (Oxidative stress) & glutathione depletion",
            "Nrf2 nuclear translocation and antioxidant response activation",
        ],
        "adverse_outcome": "Hepatocellular oxidative injury (DILI) / cytotoxicity",
    },
    "SR-ATAD5": {
        "group": "SR",
        "aop_id": "KE 1194 / KE 185",
        "mie": "DNA replication fork stalling / genotoxic lesion induction (ATAD5)",
        "key_events": [
            "KE 1194 (Increase, DNA damage) & replication stress response",
            "KE 185 (Increase, Mutations) / chromosomal instability",
        ],
        "adverse_outcome": "Genotoxicity / mutagenicity / carcinogenesis",
    },
    "SR-HSE": {
        "group": "SR",
        "aop_id": "Cellular Proteotoxicity Stress Network",
        "mie": "Protein misfolding / covalent thiol modification activating HSF1 (HSE)",
        "key_events": [
            "Heat-shock chaperone (HSP70/HSP90) induction",
            "Unfolded protein response and cellular stress overload",
        ],
        "adverse_outcome": "Acute cytotoxicity / target-organ injury",
    },
    "SR-MMP": {
        "group": "SR",
        "aop_id": "AOP 273",
        "mie": "Mitochondrial electron transport inhibition / protonophore uncoupling",
        "key_events": [
            "Collapse of mitochondrial membrane potential (MMP)",
            "Impaired oxidative phosphorylation & cellular ATP depletion",
        ],
        "adverse_outcome": "Mitochondrial DILI, cardiotoxicity, or neurotoxicity",
    },
    "SR-p53": {
        "group": "SR",
        "aop_id": "KE 1194 / KE 1635",
        "mie": "DNA double-strand break / cellular stress activating TP53 response",
        "key_events": [
            "KE 1635 (DNA strand breaks) & p53 transcriptional arrest",
            "DNA repair saturation or apoptotic cell death",
        ],
        "adverse_outcome": "Genotoxicity, clastogenicity, or organ cytotoxicity",
    },
}


# ---------------------------------------------------------------------------
# Mechanistic Nephrotoxicity & Neurotoxicity SMARTS Motifs
# ---------------------------------------------------------------------------

_NEPHRO_PATTERNS: Tuple[Tuple[str, str, str, str], ...] = (
    (
        "NEPHRO_PLATIN_HEAVY_METAL",
        "Platinum / Heavy-Metal Nephrotoxin",
        "[Pt,Hg,Cd,Pb]",
        "Proximal tubular necrosis via metal accumulation and oxidative damage (e.g., cisplatin).",
    ),
    (
        "NEPHRO_HALOGENATED_ALKENE",
        "Polyhalogenated Alkene (Cysteine Conjugate Beta-Lyase Precursor)",
        "[F,Cl,Br][C;!a]=[C;!a][F,Cl,Br]",
        "Hepatic GSH conjugation followed by renal beta-lyase cleavage yields nephrotoxic thioketenes.",
    ),
    (
        "NEPHRO_NSAID_ARYL_PROPIONIC_ACETIC",
        "NSAID Aryl Propionic / Acetic Acid Motif",
        "[c][CH1,CH2;!R]C(=O)[OX2H1,OX1-]",
        "COX-1/2 inhibition reduces renal vasodilatory prostaglandins, risking acute kidney injury.",
    ),
    (
        "NEPHRO_NSAID_ANTHRANILIC",
        "NSAID Anthranilic Acid (Fenamate) Motif",
        "[c]1[c][c][c][c]([NX3;H1][c])[c]1C(=O)[OX2H1,OX1-]",
        "Fenamate NSAID scaffold associated with prostaglandin-mediated renal vasoconstriction.",
    ),
    (
        "NEPHRO_NSAID_OXICAM",
        "NSAID Oxicam Motif",
        "O=S1(=O)c2ccccc2C(=O)N([#6])C(=C1[OH])C(=O)N",
        "Oxicam COX inhibitor motif linked to hemodynamic/interstitial nephrotoxicity.",
    ),
)

_COMPILED_NEPHRO = [
    (aid, name, Chem.MolFromSmarts(smarts), desc)
    for aid, name, smarts, desc in _NEPHRO_PATTERNS
    if Chem.MolFromSmarts(smarts) is not None
]

_NEURO_PATTERNS: Tuple[Tuple[str, str, str, str], ...] = (
    (
        "NEURO_ORGANOPHOSPHATE",
        "Organophosphate / Phosphonate AChE Inhibitor",
        "[PX4](=[OX1,SX1])([OX2,SX2])([OX2,SX2])[$([OX2,SX2,F,Cl]),$(C#N)]",
        "Irreversible serine phosphorylation of acetylcholinesterase (AChE MIE -> cholinergic crisis).",
    ),
    (
        "NEURO_ARYL_CARBAMATE",
        "Aryl Carbamate AChE Inhibitor Motif",
        "[c][OX2]C(=O)[NX3;H1,H0]([CX4])",
        "Carbamoylation of acetylcholinesterase (AChE MIE -> reversible cholinergic neurotoxicity).",
    ),
    (
        "NEURO_EXCITOTOXIC_DICARBOXYLIC_AA",
        "Excitotoxic Dicarboxylic Amino Acid Analog (NMDA/AMPA/Kainate Mimic)",
        "[NX3;H2,H1][CX4;H1](C(=O)[OX2H1,OX1-])[CX4][CX4,CX3](=O)[OX2H1,OX1-]",
        "Glutamate/aspartate-like dicarboxylic amino acid capable of ionotropic receptor excitotoxicity.",
    ),
    (
        "NEURO_REACTIVE_ELECTROPHILE",
        "CNS-Reactive Electrophile (Michael Acceptor / Epoxide / Alkyl Halide)",
        "[$([CH2,CH1;!a]=[C;!a]-[$([CX3]=O),$([CX2]#N)]),$([OX2r3]1[#6r3][#6r3]1),$([CX4;H2,H3][Cl,Br,I])]",
        "Electrophilic covalent modifier linked to axonal/synaptic neurotoxicity when BBB-permeant.",
    ),
    (
        "NEURO_HYDRAZINE_GABA",
        "Hydrazine / Hydrazide (Pyridoxal-Phosphate / GABA Depletion)",
        "[#7;X3;!a]-[#7;X3;!a]",
        "Hydrazines deplete pyridoxal-5'-phosphate (vitamin B6), inhibiting GAD/GABA synthesis (seizure risk).",
    ),
)

_COMPILED_NEURO = [
    (aid, name, Chem.MolFromSmarts(smarts), desc)
    for aid, name, smarts, desc in _NEURO_PATTERNS
    if Chem.MolFromSmarts(smarts) is not None
]

_BASIC_AMINE_COUNT_PAT = Chem.MolFromSmarts("[NX3;H2,H1;!a;!$(NC=O);!$(NS(=O)=O)]")
_AMIDE_BOND_PAT = Chem.MolFromSmarts("[CX3](=O)[NX3;H1,H0]")
_HYDROXYL_PAT = Chem.MolFromSmarts("[OX2H1;!$(OC=O)]")
_SAT_RING_O_PAT = Chem.MolFromSmarts("[OX2r6]")


def clear_model_cache() -> None:
    """Clear the cached .joblib artifact loader for acute, Tox21, and ClinTox models."""
    clear_shared_bundle_cache()


# ---------------------------------------------------------------------------
# 1. Acute Oral Toxicity (LD50_Zhu + UN GHS Rev. 10 + Top-3 Analog Read-Across)
# ---------------------------------------------------------------------------


def map_ld50_to_ghs(ld50_mg_kg: float) -> Tuple[int, str, str]:
    """Map oral LD50 (mg/kg) to UN GHS Rev. 10 acute toxicity Class I-VI and risk level.

    Cutoffs: <=5 (Class I), <=50 (Class II), <=300 (Class III), <=2000 (Class IV),
    <=5000 (Class V), >5000 mg/kg (Class VI).
    """
    val = float(ld50_mg_kg)
    if val <= 5.0:
        return 1, "Class I: Fatal if swallowed (<= 5 mg/kg)", "High"
    if val <= 50.0:
        return 2, "Class II: Fatal if swallowed (5 - 50 mg/kg)", "High"
    if val <= 300.0:
        return 3, "Class III: Toxic if swallowed (50 - 300 mg/kg)", "High"
    if val <= 2000.0:
        return 4, "Class IV: Harmful if swallowed (300 - 2000 mg/kg)", "Moderate"
    if val <= 5000.0:
        return 5, "Class V: May be harmful if swallowed (2000 - 5000 mg/kg)", "Low"
    return 6, "Class VI: Non-toxic (> 5000 mg/kg)", "Low"


def _convert_prediction_to_ld50_mg_kg(
    y_pred: float,
    mw: float,
    target_transform: Optional[str],
) -> float:
    """Convert predicted LD50 target to mg/kg honoring bundle['target_transform'].

    Default TDC LD50_Zhu convention: y = -log10(LD50 in mol/kg) = log10(1 / (mol/kg)),
    so LD50 (mg/kg) = 10^(-y) * MW * 1000.
    """
    tf = (target_transform or "neg_log10_mol_per_kg").strip().lower()
    if "raw" in tf and "mg" in tf:
        return max(1e-6, float(y_pred))
    if ("log10" in tf or "log_10" in tf) and "mg" in tf and "mol" not in tf:
        if "neg" in tf or "-log" in tf:
            exp = max(-6.0, min(8.0, -float(y_pred)))
        else:
            exp = max(-6.0, min(8.0, float(y_pred)))
        return float(10.0 ** exp)
    if ("ln" in tf or "loge" in tf) and "mol" in tf:
        exp = max(-15.0, min(15.0, -float(y_pred)))
        return max(1e-6, float(math.exp(exp) * mw * 1000.0))

    # Standard TDC LD50_Zhu molar transform: log10(1 / (mol/kg)) = -log10(mol/kg).
    exp = max(-8.0, min(8.0, -float(y_pred)))
    return max(1e-6, float((10.0 ** exp) * mw * 1000.0))


def _retrieve_top3_analogs(
    bundle: Dict[str, Any],
    morgan_bits: np.ndarray,
    ad_result: Optional[DualAxisADResult],
) -> List[Dict[str, Any]]:
    """Retrieve top-3 nearest training analogs with Tanimoto similarity and experimental LD50."""
    fp_packed = bundle.get("analog_fp_packed")
    analog_smiles = bundle.get("analog_smiles")
    analog_inchikeys = bundle.get("analog_inchikeys")
    analog_ld50_mg_kg = bundle.get("analog_ld50_mg_kg")
    analog_popcounts = bundle.get("analog_popcounts")

    if (
        fp_packed is not None
        and analog_smiles is not None
        and analog_ld50_mg_kg is not None
        and len(analog_smiles) > 0
    ):
        packed_arr = np.asarray(fp_packed, dtype=np.uint8)
        sims = vectorized_packed_tanimoto(morgan_bits, packed_arr, analog_popcounts)
        k = min(3, len(sims))
        top_idx = np.argsort(-sims)[:k]
        analogs: List[Dict[str, Any]] = []
        for rank, idx in enumerate(top_idx, start=1):
            i = int(idx)
            ld50_val = float(analog_ld50_mg_kg[i])
            ghs_c, ghs_l, _ = map_ld50_to_ghs(ld50_val)
            analogs.append(
                {
                    "rank": rank,
                    "smiles": str(analog_smiles[i]),
                    "inchikey": str(analog_inchikeys[i]) if analog_inchikeys is not None else "",
                    "tanimoto": round(float(sims[i]), 4),
                    "ld50_mg_kg": round(ld50_val, 2),
                    "ghs_class": ghs_c,
                    "ghs_label": ghs_l,
                }
            )
        return analogs

    # Fallback to DualAxisAD nearest neighbors if explicit analog index absent.
    if ad_result is not None and ad_result.nearest_neighbors:
        return [
            {
                "rank": idx + 1,
                "smiles": str(nn.get("smiles", "")),
                "inchikey": str(nn.get("inchikey", "")),
                "tanimoto": round(float(nn.get("tanimoto", 0.0)), 4),
                "ld50_mg_kg": nn.get("ld50_mg_kg"),
                "ghs_class": nn.get("ghs_class"),
                "ghs_label": nn.get("ghs_label", ""),
            }
            for idx, nn in enumerate(ad_result.nearest_neighbors[:3])
        ]
    return []


def predict_acute_toxicity(
    curated_or_smiles: MolInput,
    models_dir: Optional[Union[str, Path]] = None,
) -> AcuteToxicityReport:
    """Predict rodent oral LD50, UN GHS Rev. 10 Class I-VI, WHO flag, and top-3 analogs."""
    _, mol, warnings = resolve_curated_and_mol(curated_or_smiles, allow_raw_fallback=False)
    warnings.append(LD50_UNCERTAINTY_CAVEAT)

    if mol is None:
        warnings.append("Invalid or excluded molecule: unable to run acute LD50 model.")
        return AcuteToxicityReport(risk_level="Unknown", warnings=warnings)

    resolved_dir = _resolve_models_dir(models_dir)
    bundle = load_toxicity_bundle("ld50_zhu.joblib", resolved_dir)

    if bundle is None or (bundle.get("model") is None and not bundle.get("models")):
        warnings.append(
            f"Offline LD50_Zhu model artifact not found at {Path(resolved_dir) / 'ld50_zhu.joblib'}; "
            "run scripts/train_tab4_models.py to generate trained Tab 4 models."
        )
        return AcuteToxicityReport(risk_level="Unknown", warnings=warnings)

    X_2d, morgan_bits, physchem_raw = featurize_for_bundle(mol, bundle)
    ad_result = assess_ad_safely(bundle, morgan_bits, physchem_raw, top_k=5)

    models_list = bundle.get("models")
    if models_list:
        preds = [float(m.predict(X_2d)[0]) for m in models_list]
        y_pred = float(np.mean(preds))
        uncertainty: Optional[float] = float(np.std(preds))
    else:
        y_pred = float(bundle["model"].predict(X_2d)[0])
        uncertainty = None

    mw = float(Descriptors.MolWt(mol))
    target_transform = bundle.get("target_transform")
    ld50_mg_kg = _convert_prediction_to_ld50_mg_kg(y_pred, mw, target_transform)

    ghs_class, ghs_label, risk_level = map_ld50_to_ghs(ld50_mg_kg)
    who_flag = bool(ld50_mg_kg < 5.0)
    top3 = _retrieve_top3_analogs(bundle, morgan_bits, ad_result)

    if who_flag:
        warnings.append(
            f"WHO Highly Toxic alert: predicted oral LD50 ({ld50_mg_kg:.2f} mg/kg) < 5 mg/kg; "
            "requires special regulatory safety controls (wiki/acute-toxicity-ld50-ghs-and-protox.md)."
        )
    if ad_result is not None and ad_result.warning:
        warnings.append(ad_result.warning)

    evidence_notes = [
        f"Predicted molar log(1/(mol/kg)) = {y_pred:.4f} (transform={target_transform or 'neg_log10_mol_per_kg'}), "
        f"curated parent MW = {mw:.2f} Da -> LD50 = {ld50_mg_kg:.2f} mg/kg.",
        f"UN GHS Rev. 10 Oral Toxicity: {ghs_label} (WHO < 5 mg/kg highly toxic: {who_flag}).",
    ]
    if top3:
        evidence_notes.append(
            f"Nearest training analog read-across: top Tanimoto = {top3[0]['tanimoto']:.3f} "
            f"(LD50 = {top3[0]['ld50_mg_kg']} mg/kg)."
        )

    endpoint_pred = EndpointPrediction(
        endpoint=str(bundle.get("endpoint", "LD50_Zhu")),
        task_type=str(bundle.get("task_type", "regression")),
        prediction=round(ld50_mg_kg, 2),
        probability=None,
        value=round(ld50_mg_kg, 2),
        units="mg/kg",
        uncertainty=round(uncertainty, 4) if uncertainty is not None else None,
        risk_level=risk_level,
        ad_result=ad_result,
        model_name=str(bundle.get("model_name", "ld50_zhu_xgboost")),
        model_version=str(bundle.get("model_version", "1.0")),
        calibration_metrics=dict(bundle.get("metrics") or {}),
        evidence_notes=evidence_notes,
        warnings=list(warnings),
    )

    return AcuteToxicityReport(
        prediction=endpoint_pred,
        predicted_ld50_mg_kg=round(ld50_mg_kg, 2),
        predicted_log_ld50=round(y_pred, 4),
        ghs_class=ghs_class,
        ghs_label=ghs_label,
        who_highly_toxic_flag=who_flag,
        top3_analogs=top3,
        ad_result=ad_result,
        risk_level=risk_level,
        warnings=warnings,
    )


# ---------------------------------------------------------------------------
# 2. Tox21 12-Pathway Suite & OECD AOP MIE -> KE -> AO Mapping
# ---------------------------------------------------------------------------


def predict_aop_tox21(
    curated_or_smiles: MolInput,
    models_dir: Optional[Union[str, Path]] = None,
) -> AOPTox21Report:
    """Predict all 12 Tox21 pathways (7 NR + 5 SR) and map active hits to OECD AOP chains."""
    _, mol, warnings = resolve_curated_and_mol(curated_or_smiles, allow_raw_fallback=False)

    if mol is None:
        warnings.append("Invalid or excluded molecule: unable to run Tox21 AOP suite.")
        return AOPTox21Report(
            risk_level="Unknown",
            caveat=AOP_NON_APICAL_CAVEAT,
            warnings=warnings,
        )

    resolved_dir = _resolve_models_dir(models_dir)
    bundle = load_toxicity_bundle("tox21.joblib", resolved_dir)

    assays_dict: Optional[Dict[str, Any]] = None
    if isinstance(bundle, dict):
        if isinstance(bundle.get("assays"), dict):
            assays_dict = bundle["assays"]
        elif any(k in bundle for k in TOX21_ALL_ASSAYS):
            assays_dict = bundle

    if assays_dict is None:
        warnings.append(
            f"Offline Tox21 model artifact not found at {Path(resolved_dir) / 'tox21.joblib'}; "
            "run scripts/train_tab4_models.py to generate trained Tab 4 models."
        )
        missing_endpoints = {
            assay: EndpointPrediction(
                endpoint=assay,
                task_type="classification",
                prediction=None,
                probability=None,
                risk_level="Unknown",
                warnings=["Offline Tox21 model artifact not found."],
            )
            for assay in TOX21_ALL_ASSAYS
        }
        return AOPTox21Report(
            tox21_endpoints=missing_endpoints,
            mie_hits=[],
            linked_aops=[],
            active_nr_count=0,
            active_sr_count=0,
            risk_level="Unknown",
            caveat=AOP_NON_APICAL_CAVEAT,
            warnings=warnings,
        )

    # Share raw Morgan FP + RDKit 2D descriptor computation across all 12 assays for speed.
    raw_cache: Dict[Tuple[int, int, Tuple[str, ...]], Tuple[np.ndarray, np.ndarray]] = {}
    tox21_endpoints: Dict[str, EndpointPrediction] = {}
    mie_hits: List[Dict[str, Any]] = []
    linked_aops: List[Dict[str, Any]] = []
    active_nr = 0
    active_sr = 0
    missing_assays: List[str] = []

    for assay_name in TOX21_ALL_ASSAYS:
        sub_bundle = assays_dict.get(assay_name)
        aop_meta = TOX21_AOP_MAP[assay_name]
        if not isinstance(sub_bundle, dict) or (
            sub_bundle.get("model") is None and not sub_bundle.get("models")
        ):
            missing_assays.append(assay_name)
            tox21_endpoints[assay_name] = EndpointPrediction(
                endpoint=assay_name,
                task_type="classification",
                prediction=None,
                probability=None,
                risk_level="Unknown",
                warnings=[f"Tox21 assay bundle '{assay_name}' missing from tox21.joblib."],
            )
            continue

        X_2d, morgan_bits, physchem_raw = featurize_for_bundle(
            mol, sub_bundle, cached_raw=raw_cache
        )
        ad_result = assess_ad_safely(sub_bundle, morgan_bits, physchem_raw, top_k=5)

        models_list = sub_bundle.get("models")
        if models_list:
            probs = [float(m.predict_proba(X_2d)[0, 1]) for m in models_list]
            prob = float(np.mean(probs))
            uncertainty: Optional[float] = float(np.std(probs))
        else:
            prob = float(sub_bundle["model"].predict_proba(X_2d)[0, 1])
            uncertainty = None

        prob = max(0.0, min(1.0, prob))
        threshold = float(sub_bundle.get("threshold", 0.5))
        is_active = bool(prob >= threshold)
        ep_risk = (
            "High"
            if (is_active and prob >= max(threshold, 0.65))
            else "Moderate"
            if (is_active or prob >= 0.35)
            else "Low"
        )
        ep_warnings = [ad_result.warning] if (ad_result is not None and ad_result.warning) else []

        tox21_endpoints[assay_name] = EndpointPrediction(
            endpoint=assay_name,
            task_type="classification",
            prediction=int(is_active),
            probability=round(prob, 4),
            value=round(prob, 4),
            units="probability",
            uncertainty=round(uncertainty, 4) if uncertainty is not None else None,
            risk_level=ep_risk,
            ad_result=ad_result,
            model_name=str(sub_bundle.get("model_name", f"tox21_{assay_name}_xgboost")),
            model_version=str(sub_bundle.get("model_version", "1.0")),
            calibration_metrics=dict(sub_bundle.get("metrics") or {}),
            evidence_notes=[
                f"OECD {aop_meta['aop_id']}: {aop_meta['mie']} -> {aop_meta['adverse_outcome']}."
            ],
            warnings=ep_warnings,
        )

        if is_active:
            if aop_meta["group"] == "NR":
                active_nr += 1
            else:
                active_sr += 1
            ad_status = ad_result.ad_status if ad_result is not None else "Unknown"
            mie_hits.append(
                {
                    "assay": assay_name,
                    "group": aop_meta["group"],
                    "probability": round(prob, 4),
                    "threshold": threshold,
                    "ad_status": ad_status,
                    "mie": aop_meta["mie"],
                }
            )
            linked_aops.append(
                {
                    "assay": assay_name,
                    "aop_id": aop_meta["aop_id"],
                    "mie": aop_meta["mie"],
                    "key_events": list(aop_meta["key_events"]),
                    "adverse_outcome": aop_meta["adverse_outcome"],
                    "probability": round(prob, 4),
                    "caveat": AOP_NON_APICAL_CAVEAT,
                }
            )

    if missing_assays:
        warnings.append(f"Missing Tox21 assay sub-models: {', '.join(missing_assays)}.")

    total_active = active_nr + active_sr
    if total_active >= 3 or active_sr >= 2:
        overall_risk = "High"
    elif total_active >= 1:
        overall_risk = "Moderate"
    elif len(missing_assays) == len(TOX21_ALL_ASSAYS):
        overall_risk = "Unknown"
    else:
        overall_risk = "Low"

    if total_active > 0:
        warnings.append(AOP_NON_APICAL_CAVEAT)

    return AOPTox21Report(
        tox21_endpoints=tox21_endpoints,
        mie_hits=mie_hits,
        linked_aops=linked_aops,
        active_nr_count=active_nr,
        active_sr_count=active_sr,
        risk_level=overall_risk,
        caveat=AOP_NON_APICAL_CAVEAT,
        warnings=warnings,
    )


# ---------------------------------------------------------------------------
# 3. Clinical Trial Toxicity (ClinTox + PrOCTOR Target-Biology Caveats)
# ---------------------------------------------------------------------------


def predict_clintox(
    curated_or_smiles: MolInput,
    target_biology: Optional[Dict[str, Any]] = None,
    models_dir: Optional[Union[str, Path]] = None,
) -> ClinToxReport:
    """Predict clinical trial failure due to toxicity (ClinTox) with PrOCTOR guardrails.

    Parameters
    ----------
    curated_or_smiles : CuratedMolecule | rdkit.Chem.Mol | str
        Input molecule (standardized via ChEMBL curation if raw SMILES).
    target_biology : dict, optional
        Optional PrOCTOR target-biology metadata (GTEx tissue expression PCs,
        gene-network degree/betweenness, ExAC LoF frequency). When omitted,
        ``proctor_used_target_biology=False`` and explicit target-biology caveats apply.
    models_dir : str | Path, optional
        Directory containing ``clintox.joblib`` (defaults to ``models/tab4/toxicity/``).
    """
    _, mol, warnings = resolve_curated_and_mol(curated_or_smiles, allow_raw_fallback=False)
    warnings.append(CLINTOX_QED_PROCTOR_GUARDRAIL)
    warnings.append(CLINTOX_INDICATION_GUARDRAIL)

    if mol is None:
        warnings.append("Invalid or excluded molecule: unable to run ClinTox model.")
        return ClinToxReport(
            proctor_used_target_biology=False,
            risk_level="Unknown",
            warnings=warnings,
        )

    resolved_dir = _resolve_models_dir(models_dir)
    bundle = load_toxicity_bundle("clintox.joblib", resolved_dir)

    if bundle is None or (bundle.get("model") is None and not bundle.get("models")):
        warnings.append(
            f"Offline ClinTox model artifact not found at {Path(resolved_dir) / 'clintox.joblib'}; "
            "run scripts/train_tab4_models.py to generate trained Tab 4 models."
        )
        return ClinToxReport(
            proctor_used_target_biology=False,
            risk_level="Unknown",
            warnings=warnings,
        )

    X_2d, morgan_bits, physchem_raw = featurize_for_bundle(mol, bundle)
    ad_result = assess_ad_safely(bundle, morgan_bits, physchem_raw, top_k=5)

    models_list = bundle.get("models")
    if models_list:
        probs = [float(m.predict_proba(X_2d)[0, 1]) for m in models_list]
        prob = float(np.mean(probs))
        uncertainty: Optional[float] = float(np.std(probs))
    else:
        prob = float(bundle["model"].predict_proba(X_2d)[0, 1])
        uncertainty = None

    prob = max(0.0, min(1.0, prob))
    threshold = float(bundle.get("threshold", 0.5))
    pred_label = int(prob >= threshold)

    # PrOCTOR-like continuous log2 odds: log2(P(approval) / P(clinical_toxicity_failure)).
    p_fail = max(1e-4, min(1.0 - 1e-4, prob))
    proctor_score = round(math.log2((1.0 - p_fail) / p_fail), 4)
    used_target_bio = bool(
        isinstance(target_biology, dict)
        and any(
            k in target_biology
            for k in ("gtex_pc1", "network_degree", "exac_lof", "tissue_expression")
        )
    )
    if not used_target_bio:
        warnings.append(
            "Target-biology features (GTEx expression, gene network centrality, ExAC LoF) "
            "were not supplied (proctor_used_target_biology=False); score reflects "
            "structure-only ClinTox risk."
        )

    if ad_result is not None and ad_result.warning:
        warnings.append(ad_result.warning)

    if pred_label == 1 or prob >= 0.65:
        risk_level = "High"
    elif prob >= 0.35:
        risk_level = "Moderate"
    else:
        risk_level = "Low"

    evidence_notes = [
        f"ClinTox (CT_TOX) failure probability = {prob:.3f} (threshold = {threshold:.2f}); "
        f"structure-only PrOCTOR-style log2(P(approval)/P(fail)) = {proctor_score:+.3f}.",
        f"Target biology integrated (PrOCTOR GTEx/network/ExAC): {used_target_bio}.",
    ]

    endpoint_pred = EndpointPrediction(
        endpoint=str(bundle.get("endpoint", "ClinTox")),
        task_type=str(bundle.get("task_type", "classification")),
        prediction=pred_label,
        probability=round(prob, 4),
        value=round(prob, 4),
        units=str(bundle.get("units", "probability")),
        uncertainty=round(uncertainty, 4) if uncertainty is not None else None,
        risk_level=risk_level,
        ad_result=ad_result,
        model_name=str(bundle.get("model_name", "clintox_xgboost")),
        model_version=str(bundle.get("model_version", "1.0")),
        calibration_metrics=dict(bundle.get("metrics") or {}),
        evidence_notes=evidence_notes,
        warnings=list(warnings),
    )

    return ClinToxReport(
        prediction=endpoint_pred,
        clintox_probability=round(prob, 4),
        proctor_score=proctor_score,
        proctor_used_target_biology=used_target_bio,
        sider_matched_drug=None,
        sider_adrs=[],
        ad_result=ad_result,
        risk_level=risk_level,
        warnings=warnings,
    )


# ---------------------------------------------------------------------------
# 4. Mechanistic Nephrotoxicity & Neurotoxicity Rule / MIE Screen
# ---------------------------------------------------------------------------


def _infer_bbb_exposure(
    mol: Chem.Mol,
    admet_report: Optional[ADMETReport],
) -> Tuple[bool, str]:
    """Determine BBB permeability signal from ADMETReport or BOILED-Egg yolk heuristic."""
    if admet_report is not None:
        bbb_ep = admet_report.endpoints.get("bbb_martins") if admet_report.endpoints else None
        if bbb_ep is not None and bbb_ep.prediction is not None:
            is_bbb = bool(bbb_ep.prediction == 1)
            prob_str = f" (p={bbb_ep.probability:.2f})" if bbb_ep.probability is not None else ""
            return is_bbb, f"Tier-2 BBB_Martins model{prob_str}"
        if admet_report.boiled_egg and "bbb_permeant" in admet_report.boiled_egg:
            return bool(admet_report.boiled_egg["bbb_permeant"]), "Tier-1 BOILED-Egg Yolk"

    # Quick offline BOILED-Egg yolk approximation (Daina & Zoete 2016: WLOGP vs TPSA).
    wlogp = float(Descriptors.MolLogP(mol))
    tpsa = float(rdMolDescriptors.CalcTPSA(mol))
    # Approximate yolk ellipse (center ~ (TPSA=38.1, WLOGP=3.18), semi-axes ~ (41, 2.8))
    dx = (tpsa - 38.117) / 41.0
    dy = (wlogp - 3.177) / 2.8
    in_yolk = bool((dx * dx + dy * dy) <= 1.0 and tpsa < 79.0)
    return in_yolk, f"BOILED-Egg yolk heuristic (TPSA={tpsa:.1f}, WLOGP={wlogp:.2f})"


def screen_nephro_neuro_mechanistic(
    curated_or_smiles: MolInput,
    admet_report: Optional[ADMETReport] = None,
    aop_report: Optional[AOPTox21Report] = None,
) -> Dict[str, Any]:
    """Transparent rule/MIE-level screening for nephrotoxicity and neurotoxicity.

    Explicitly labeled as a mechanistic / MIE rule-based screen rather than proof
    of in vivo apical organ toxicity (wiki/adverse-outcome-pathways-aop.md).
    """
    evidence_level = "Mechanistic / MIE Rule-Based Screen (not apical in vivo proof)"
    caveat = (
        "Mechanistic / MIE structural alerts and BBB heuristics indicate pathway-level "
        "hypotheses only and do NOT constitute proof of in vivo clinical nephrotoxicity "
        "or neurotoxicity."
    )

    _, mol, warnings = resolve_curated_and_mol(curated_or_smiles, allow_raw_fallback=True)
    if mol is None:
        return {
            "evidence_level": evidence_level,
            "caveat": caveat,
            "nephrotoxicity": {
                "risk_level": "Unknown",
                "evidence_level": evidence_level,
                "alerts": [],
            },
            "neurotoxicity": {
                "risk_level": "Unknown",
                "evidence_level": evidence_level,
                "bbb_permeant": None,
                "alerts": [],
            },
            "warnings": warnings + ["Unable to parse molecule for nephro/neuro mechanistic screen."],
        }

    mw = float(Descriptors.MolWt(mol))
    n_basic_amines = (
        len(mol.GetSubstructMatches(_BASIC_AMINE_COUNT_PAT))
        if _BASIC_AMINE_COUNT_PAT is not None
        else 0
    )
    n_amides = (
        len(mol.GetSubstructMatches(_AMIDE_BOND_PAT))
        if _AMIDE_BOND_PAT is not None
        else 0
    )
    n_oh = (
        len(mol.GetSubstructMatches(_HYDROXYL_PAT))
        if _HYDROXYL_PAT is not None
        else 0
    )
    n_pyranose_o = (
        len(mol.GetSubstructMatches(_SAT_RING_O_PAT))
        if _SAT_RING_O_PAT is not None
        else 0
    )

    # --- Nephrotoxicity motifs ---
    nephro_alerts: List[Dict[str, Any]] = []
    for aid, name, pat, desc in _COMPILED_NEPHRO:
        matches = mol.GetSubstructMatches(pat)
        if matches:
            nephro_alerts.append(
                {
                    "alert_id": aid,
                    "name": name,
                    "mechanism": desc,
                    "match_count": len(matches),
                }
            )

    # Aminoglycoside poly-cationic glycoside motif (megalin uptake -> tubular necrosis).
    if n_basic_amines >= 3 and n_oh >= 3 and n_pyranose_o >= 1 and mw >= 300.0:
        nephro_alerts.append(
            {
                "alert_id": "NEPHRO_AMINOGLYCOSIDE",
                "name": "Aminoglycoside / Polycationic Glycoside Motif",
                "mechanism": (
                    f"Polycationic aminocyclitol/glycoside profile ({n_basic_amines} basic amines, "
                    f"{n_oh} hydroxyls, {n_pyranose_o} pyranose ring(s)) undergoes megalin-mediated "
                    "proximal tubular accumulation causing acute tubular necrosis."
                ),
                "match_count": 1,
            }
        )

    # Polymyxin / polycationic peptide motif.
    if mw > 700.0 and n_amides >= 4 and n_basic_amines >= 3:
        nephro_alerts.append(
            {
                "alert_id": "NEPHRO_POLYMYXIN_CATIONIC_PEPTIDE",
                "name": "Polymyxin / Polycationic Peptide Motif",
                "mechanism": (
                    f"Polycationic peptide profile (MW={mw:.1f}, {n_amides} amide bonds, "
                    f"{n_basic_amines} basic amines) associated with tubular membrane disruption."
                ),
                "match_count": 1,
            }
        )

    nephro_high_ids = {
        "NEPHRO_PLATIN_HEAVY_METAL",
        "NEPHRO_AMINOGLYCOSIDE",
        "NEPHRO_POLYMYXIN_CATIONIC_PEPTIDE",
        "NEPHRO_HALOGENATED_ALKENE",
    }
    if any(a["alert_id"] in nephro_high_ids for a in nephro_alerts):
        nephro_risk = "High"
    elif nephro_alerts:
        nephro_risk = "Moderate"
    else:
        nephro_risk = "Low"

    # --- Neurotoxicity motifs (BBB-informed + reactive / excitotoxic / AChE / AOP) ---
    bbb_permeant, bbb_source = _infer_bbb_exposure(mol, admet_report)
    neuro_alerts: List[Dict[str, Any]] = []

    for aid, name, pat, desc in _COMPILED_NEURO:
        matches = mol.GetSubstructMatches(pat)
        if not matches:
            continue
        # Electrophiles require CNS exposure (BBB+) to elevate neurotoxicity flag,
        # while direct AChE/excitotoxic/hydrazine motifs are reported regardless.
        if aid == "NEURO_REACTIVE_ELECTROPHILE" and not bbb_permeant:
            continue
        neuro_alerts.append(
            {
                "alert_id": aid,
                "name": name,
                "mechanism": desc,
                "bbb_permeant": bbb_permeant,
                "match_count": len(matches),
            }
        )

    # Link mitochondrial depolarization (Tox21 SR-MMP) + BBB permeability to CNS bioenergetic risk.
    if bbb_permeant and aop_report is not None and aop_report.tox21_endpoints:
        sr_mmp = aop_report.tox21_endpoints.get("SR-MMP")
        if sr_mmp is not None and sr_mmp.prediction == 1:
            neuro_alerts.append(
                {
                    "alert_id": "NEURO_BBB_MITOCHONDRIAL_AOP273",
                    "name": "BBB-Permeant Mitochondrial Membrane Potential Disruptor (SR-MMP)",
                    "mechanism": (
                        "Combined CNS exposure (BBB+) and Tox21 SR-MMP mitochondrial "
                        "depolarization (AOP 273) elevates neuronal bioenergetic vulnerability."
                    ),
                    "bbb_permeant": True,
                    "match_count": 1,
                }
            )

    direct_neuro_ids = {
        "NEURO_ORGANOPHOSPHATE",
        "NEURO_ARYL_CARBAMATE",
        "NEURO_EXCITOTOXIC_DICARBOXYLIC_AA",
    }
    if any(a["alert_id"] in direct_neuro_ids for a in neuro_alerts) or (
        bbb_permeant and len(neuro_alerts) >= 2
    ):
        neuro_risk = "High"
    elif neuro_alerts:
        neuro_risk = "Moderate"
    else:
        neuro_risk = "Low"

    return {
        "evidence_level": evidence_level,
        "caveat": caveat,
        "nephrotoxicity": {
            "risk_level": nephro_risk,
            "evidence_level": evidence_level,
            "alerts": nephro_alerts,
            "alert_count": len(nephro_alerts),
        },
        "neurotoxicity": {
            "risk_level": neuro_risk,
            "evidence_level": evidence_level,
            "bbb_permeant": bbb_permeant,
            "bbb_source": bbb_source,
            "alerts": neuro_alerts,
            "alert_count": len(neuro_alerts),
        },
        "warnings": warnings,
    }
