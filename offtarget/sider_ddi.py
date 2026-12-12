"""Offline SIDER 4 MedDRA SOC ADR mapping, Tier-1 PK/PD DDI alerting, and unified
OffTargetReport orchestration for Bio-Impact Analyzer (Bio_V2) Tab 4.

Implements:
- Lazy-loaded offline SIDER 4 marketed-drug Morgan2 index (27 MedDRA System Organ
  Classes) via ``models/tab4/offtarget/sider4_index.joblib`` with mandatory SIDER 4
  reporting-frequency (61% missing), placebo-control (19%), and post-marketing
  confounding caveats.
- Tier-1 Pharmacokinetic (PK) CYP450 DDI alerts from ``ADMETReport.cyp_profile``
  (CYP3A4, CYP2D6, CYP2C9, plus CYP1A2/2C19/2E1 when present) with concrete
  clinical victim-drug collision warnings.
- Tier-1 Pharmacodynamic (PD) DDI collision alerts anchored on Bowes Safety44
  high-liability targets (MAOA, SLC6A4/SERT, KCNH2/hERG, SCN5A/Nav1.5, HTR2B,
  OPRM1, plus HERGReport cross-check).
- Mandatory CSK-DDI inductive cold-start uncertainty warning (50.3% S1 / 23.8% S2
  Macro-F1; long-tail DDI classes <= 50 pairs) for unseen/novel scaffolds
  (``sider_max_tc < 0.85``).
- Unified ``predict_offtarget_and_ddi`` returning ``safety.schemas.OffTargetReport``
  and ``enrich_clintox_with_sider`` helper for ``ClinToxReport``.

Wiki Traceability:
- wiki/clinical-toxicity-clintox-and-sider.md (SIDER 4 scale, 27 MedDRA SOCs,
  39% frequency / 61% missing frequency data, 19% placebo comparisons, Phase IV /
  FAERS confounding caveats)
- wiki/drug-drug-interaction-prediction.md (PK CYP1A2/2C9/2C19/2D6/3A4/2E1 >90%
  drug metabolism, ketoconazole-simvastatin CYP3A4 mechanism, PD MAOA/SERT/hERG
  collisions, CSK-DDI S1 50.3% / S2 23.8% Macro-F1 cold-start ceiling, long-tail
  <= 50 pairs high false-negative rate)
- wiki/off-target-prediction-sea-and-safety44.md (Safety44 + multi-FP SEA +
  maxTC < 0.33 low-confidence guardrail)
- wiki/bowes-2012-safety44-profiling.md (Safety44 clinical ADR liabilities &
  Promiscuity Index)
- wiki/target-prediction-similarity-ml-2020.md (Morgan2 maxTC < 0.33 unreliable
  similarity boundary)
- wiki/chemical-structure-curation-rdkit.md (parent SMILES curation & InChIKey)
"""

from __future__ import annotations

import copy
import logging
import time
from functools import lru_cache
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import joblib
import numpy as np

from offtarget.safety44 import classify_max_tc_tier, get_safety44_by_gene
from offtarget.sea import (
    DEFAULT_OFFTARGET_MODELS_DIR,
    MolInput,
    _resolve_mol_input,
    clear_model_cache as _clear_sea_cache,
    compute_morgan2_packed,
    packed_tanimoto,
    screen_safety44,
)
from safety.schemas import (
    ADMETReport,
    ClinToxReport,
    CuratedMolecule,
    EndpointPrediction,
    HERGReport,
    OffTargetHit,
    OffTargetReport,
)

logger = logging.getLogger(__name__)

SIDER4_INDEX_FILENAME: str = "sider4_index.joblib"
COLD_START_KNOWN_DRUG_TC_THRESHOLD: float = 0.85

# Mandatory SIDER 4 caveats (wiki/clinical-toxicity-clintox-and-sider.md)
MANDATORY_SIDER4_CAVEATS: Tuple[str, ...] = (
    (
        "SIDER 4 frequency sparsity: 61% of SIDER 4 drug-ADR pairs lack quantitative "
        "reporting frequency data (only 39% include frequency values) and only 19% of "
        "frequency-annotated pairs provide placebo comparisons "
        "(Kuhn et al. 2016; wiki/clinical-toxicity-clintox-and-sider.md)."
    ),
    (
        "Marketed-drug & Phase IV bias: SIDER 4 captures FDA Structured Product Labels "
        "and post-marketing package inserts for approved drugs; ADR associations suffer "
        "from reporting bias, indication/concomitant-drug confounding, and do not "
        "represent unbiased incidence rates for novel preclinical scaffolds."
    ),
)

# Mandatory CSK-DDI inductive cold-start uncertainty warning
# (wiki/drug-drug-interaction-prediction.md)
CSK_DDI_COLD_START_WARNING_TEMPLATE: str = (
    "DDI cold-start uncertainty (novel/unseen scaffold, SIDER 4 maxTC={max_tc:.3f} < 0.85): "
    "Even SOTA knowledge-graph DDI models (CSK-DDI) drop to 50.3% Macro-F1 in S1 "
    "(one unseen drug) and 23.8% Macro-F1 in S2 (both drugs unseen) cold-start regimes, "
    "and long-tail DDI event classes (<= 50 training pairs) suffer high false-negative "
    "rates. Rely on Tier-1 mechanistic CYP450 and Safety44 PD alerts rather than "
    "uncalibrated multi-class DDI event labels (wiki/drug-drug-interaction-prediction.md)."
)

# Concrete PK / CYP450 DDI victim-drug collision catalog
# (wiki/drug-drug-interaction-prediction.md: 6 major CYPs account for >90% drug metabolism)
_CYP_DDI_CATALOG: Dict[str, Dict[str, Any]] = {
    "cyp3a4": {
        "isoform": "CYP3A4",
        "victim_drug_classes": [
            "HMG-CoA reductase inhibitors / statins (simvastatin, lovastatin, atorvastatin)",
            "Benzodiazepines (midazolam, triazolam, alprazolam)",
            "Calcineurin inhibitors (tacrolimus, cyclosporine)",
            "Calcium channel blockers (amlodipine, nifedipine, verapamil)",
            "Direct oral anticoagulants (apixaban, rivaroxaban)",
        ],
        "clinical_consequence": (
            "Elevated victim systemic exposure risking rhabdomyolysis/myopathy (statins, "
            "cf. ketoconazole-simvastatin mechanism), excessive CNS sedation (benzodiazepines), "
            "nephrotoxicity (calcineurin inhibitors), or major bleeding (DOACs)."
        ),
    },
    "cyp2d6": {
        "isoform": "CYP2D6",
        "victim_drug_classes": [
            "Beta-blockers (metoprolol, carvedilol, propranolol)",
            "SSRIs and tricyclic antidepressants (fluoxetine, paroxetine, amitriptyline)",
            "Opioid prodrugs (codeine, tramadol, hydrocodone)",
            "Antiarrhythmics (flecainide, propafenone) and tamoxifen",
        ],
        "clinical_consequence": (
            "Severe bradycardia/hypotension (beta-blockers), serotonergic or cardiac "
            "toxicity (TCAs/SSRIs), or loss of prodrug bioactivation/efficacy "
            "(codeine/tramadol analgesia, tamoxifen endoxifen formation)."
        ),
    },
    "cyp2c9": {
        "isoform": "CYP2C9",
        "victim_drug_classes": [
            "Vitamin K antagonists (S-warfarin)",
            "NSAIDs (celecoxib, ibuprofen, flurbiprofen)",
            "Sulfonylureas (glipizide, glyburide, tolbutamide)",
            "Phenytoin and losartan",
        ],
        "clinical_consequence": (
            "Supratherapeutic INR and major hemorrhage (warfarin), GI bleeding/ulceration "
            "(NSAIDs), severe prolonged hypoglycemia (sulfonylureas), or phenytoin neurotoxicity."
        ),
    },
    "cyp1a2": {
        "isoform": "CYP1A2",
        "victim_drug_classes": [
            "Methylxanthines (theophylline, caffeine)",
            "Atypical antipsychotics (clozapine, olanzapine)",
            "Tizanidine and duloxetine",
        ],
        "clinical_consequence": (
            "Theophylline arrhythmias/seizures, clozapine sedation/agranulocytosis-related "
            "toxicity, or profound tizanidine hypotension."
        ),
    },
    "cyp2c19": {
        "isoform": "CYP2C19",
        "victim_drug_classes": [
            "Clopidogrel (prodrug requiring CYP2C19 activation)",
            "Proton pump inhibitors (omeprazole, lansoprazole)",
            "Diazepam, citalopram, and voriconazole",
        ],
        "clinical_consequence": (
            "Impaired clopidogrel antiplatelet activation (stent thrombosis / MACE risk) "
            "or elevated benzodiazepine/SSRI exposure."
        ),
    },
    "cyp2e1": {
        "isoform": "CYP2E1",
        "victim_drug_classes": [
            "Acetaminophen (paracetamol)",
            "Chlorzoxazone and volatile anesthetics",
        ],
        "clinical_consequence": (
            "Altered metabolic clearance and reactive NAPQI hepatotoxic metabolite "
            "formation kinetics."
        ),
    },
}

# Critical Tier-1 PD / Safety44 collision catalog
# (wiki/drug-drug-interaction-prediction.md; wiki/bowes-2012-safety44-profiling.md)
_PRIMARY_PD_DDI_TARGETS: Dict[str, Dict[str, Any]] = {
    "MAOA": {
        "severity": "High",
        "collision_type": "Serotonin Syndrome & Hypertensive Crisis ('Cheese Effect')",
        "interacting_drug_classes": [
            "SSRIs / SNRIs (fluoxetine, sertraline, venlafaxine)",
            "Tricyclic antidepressants, linezolid, tramadol, meperidine, triptans",
            "Sympathomimetics & dietary tyramine",
        ],
        "mechanism": (
            "Inhibition of MAO-A blocks monoamine catabolism, precipitating fatal "
            "serotonin syndrome (hyperthermia, clonus, autonomic instability) with "
            "serotonergic drugs and acute hypertensive crisis with tyramine ('cheese effect')."
        ),
    },
    "SLC6A4": {
        "severity": "High",
        "collision_type": "Serotonergic Toxicity / Serotonin Syndrome & Bleeding",
        "interacting_drug_classes": [
            "MAO-A inhibitors (phenelzine, moclobemide, linezolid)",
            "SSRIs / SNRIs / triptans / tramadol",
            "Anticoagulants (warfarin, DOACs) and NSAIDs",
        ],
        "mechanism": (
            "SERT (SLC6A4) blockade elevates synaptic serotonin causing additive "
            "serotonin syndrome with MAOIs/serotonergic agents and impairs platelet "
            "serotonin uptake, amplifying GI bleeding risk with anticoagulants/NSAIDs."
        ),
    },
    "KCNH2": {
        "severity": "High",
        "collision_type": "Additive QT Prolongation / Torsades de Pointes (TdP)",
        "interacting_drug_classes": [
            "Class IA/III antiarrhythmics (amiodarone, sotalol, quinidine, dofetilide)",
            "Macrolide/fluoroquinolone antibiotics (clarithromycin, moxifloxacin)",
            "Antipsychotics (haloperidol, ziprasidone) and azole antifungals",
        ],
        "mechanism": (
            "hERG (Kv11.1 / KCNH2) channel block reduces cardiac repolarization reserve; "
            "co-administration with QT-prolonging or hypokalemia-inducing drugs causes "
            "synergistic QTc prolongation and potentially fatal Torsades de Pointes."
        ),
    },
    "SCN5A": {
        "severity": "High",
        "collision_type": "Additive QRS/PR Prolongation & Cardiac Conduction Block",
        "interacting_drug_classes": [
            "Class I antiarrhythmics (flecainide, propafenone, lidocaine, quinidine)",
            "Tricyclic antidepressants (amitriptyline, imipramine)",
            "Local anesthetics (bupivacaine) and sodium-channel anticonvulsants",
        ],
        "mechanism": (
            "Nav1.5 (SCN5A) inhibition slows ventricular depolarization, causing "
            "additive QRS widening, PR prolongation, AV conduction block, and re-entrant "
            "arrhythmia when paired with sodium-channel blockers."
        ),
    },
    "HTR2B": {
        "severity": "High",
        "collision_type": "Cardiac Valvulopathy & Pulmonary Arterial Hypertension",
        "interacting_drug_classes": [
            "Ergot-derived dopamine agonists (cabergoline, pergolide, bromocriptine)",
            "Serotonergic appetite suppressants / SSRIs",
        ],
        "mechanism": (
            "Sustained 5-HT2B (HTR2B) agonism drives valvular interstitial cell "
            "proliferation and mitral/aortic valve fibrosis (confirm agonist vs. "
            "antagonist functional mode experimentally)."
        ),
    },
    "OPRM1": {
        "severity": "High",
        "collision_type": "Additive CNS & Fatal Respiratory Depression",
        "interacting_drug_classes": [
            "Benzodiazepines (diazepam, alprazolam, midazolam)",
            "Opioid analgesics (morphine, fentanyl, oxycodone)",
            "Alcohol, barbiturates, gabapentinoids, and sedative-hypnotics",
        ],
        "mechanism": (
            "Mu-opioid receptor (OPRM1) agonism causes synergistic medullary respiratory "
            "depression, coma, and overdose mortality with CNS depressants (or acute "
            "withdrawal precipitation if antagonistic)."
        ),
    },
}

_SECONDARY_PD_DDI_TARGETS: Dict[str, Dict[str, Any]] = {
    "KCNQ1": {
        "severity": "High",
        "collision_type": "Repolarization Reserve Depletion / QT Prolongation",
        "interacting_drug_classes": [
            "hERG (KCNH2) blockers and QT-prolonging antiarrhythmics/antipsychotics",
        ],
        "mechanism": (
            "Blockade of IKs (KCNQ1/KCNE1) removes backup repolarization reserve and "
            "synergizes with hERG blockers to trigger Torsades de Pointes."
        ),
    },
    "ACHE": {
        "severity": "High",
        "collision_type": "Cholinergic Crisis & Severe Bradycardia",
        "interacting_drug_classes": [
            "Acetylcholinesterase inhibitors (donepezil, rivastigmine, pyridostigmine)",
            "Beta-blockers and depolarizing neuromuscular blockers (succinylcholine)",
        ],
        "mechanism": (
            "Acetylcholinesterase inhibition causes additive vagotonic bradycardia, "
            "bronchospasm, and SLUDGE cholinergic crisis."
        ),
    },
    "GABRA1": {
        "severity": "Moderate",
        "collision_type": "CNS Sedation / Respiratory Depression or Seizure Lowering",
        "interacting_drug_classes": [
            "Benzodiazepines, opioids, alcohol (PAMs/agonists)",
            "Fluoroquinolones, bupropion, theophylline (antagonists)",
        ],
        "mechanism": (
            "GABA-A modulation causes additive CNS depression (if agonist/PAM) or "
            "pro-convulsant seizure synergy (if antagonist; OECD AOP 10)."
        ),
    },
    "ADRA1A": {
        "severity": "Moderate",
        "collision_type": "Additive Orthostatic Hypotension / Syncope",
        "interacting_drug_classes": [
            "Alpha-1 blockers (tamsulosin, prazosin), PDE5 inhibitors (sildenafil), antihypertensives",
        ],
        "mechanism": (
            "Alpha-1A antagonism causes synergistic peripheral vasodilation, acute "
            "orthostatic hypotension, and syncope."
        ),
    },
}


# ---------------------------------------------------------------------------
# Lazy .joblib SIDER 4 Index Loader & Cache Control
# ---------------------------------------------------------------------------


def _resolve_sider_path(models_dir: Optional[Union[str, Path]]) -> Path:
    """Resolve the path to ``sider4_index.joblib``."""
    if models_dir is None:
        return (DEFAULT_OFFTARGET_MODELS_DIR / SIDER4_INDEX_FILENAME).resolve()

    base = Path(models_dir)
    if base.is_file():
        return base.resolve()
    direct = base / SIDER4_INDEX_FILENAME
    if direct.is_file():
        return direct.resolve()
    nested = base / "offtarget" / SIDER4_INDEX_FILENAME
    if nested.is_file():
        return nested.resolve()
    return direct.resolve()


@lru_cache(maxsize=8)
def _load_sider4_index_cached(path_str: str) -> Dict[str, Any]:
    """Load and cache the serialized offline SIDER 4 Morgan2 index (.joblib)."""
    bundle = joblib.load(path_str)
    if not isinstance(bundle, dict):
        raise ValueError(
            f"Expected dict bundle in {path_str}; got {type(bundle).__name__}."
        )
    return bundle


def load_sider4_index(
    models_dir: Optional[Union[str, Path]] = None,
) -> Optional[Dict[str, Any]]:
    """Load ``models/tab4/offtarget/sider4_index.joblib`` if present."""
    sider_path = _resolve_sider_path(models_dir)
    if not sider_path.is_file():
        return None
    try:
        return _load_sider4_index_cached(str(sider_path))
    except Exception as exc:
        logger.warning("Failed to load SIDER 4 index %s: %s", sider_path, exc)
        return None


def clear_model_cache() -> None:
    """Clear in-memory LRU caches for both SIDER 4 and Safety44 SEA bundles."""
    _load_sider4_index_cached.cache_clear()
    _clear_sea_cache()


# ---------------------------------------------------------------------------
# 1. Offline SIDER 4 MedDRA SOC ADR Mapping
# ---------------------------------------------------------------------------


def map_sider_adrs(
    curated_or_smiles: MolInput,
    safety44_hits: Optional[Sequence[OffTargetHit]] = None,
    models_dir: Optional[Union[str, Path]] = None,
    top_k: int = 5,
    safety44_path: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Map a molecule to SIDER 4 MedDRA SOC ADRs via Morgan2 nearest-neighbor lookup.

    Aggregates similarity-weighted MedDRA System Organ Class (SOC) liabilities
    across the top-K nearest marketed drugs in SIDER 4, cross-referenced with
    ``linked_sider_socs`` from predicted Safety44 hits. Always attaches mandatory
    SIDER 4 frequency-sparsity (61% missing), placebo-comparison (19%), and
    post-marketing reporting bias caveats.

    Args:
        curated_or_smiles: ``CuratedMolecule``, RDKit ``Chem.Mol``, or SMILES string.
        safety44_hits: Optional list of ``OffTargetHit`` objects from ``screen_safety44``.
        models_dir: Optional directory containing ``sider4_index.joblib``.
        top_k: Number of nearest SIDER 4 marketed drugs to aggregate (default 5).
        safety44_path: Optional custom path to ``safety44_targets.json``.

    Returns:
        Dictionary containing ``available``, ``n_drugs``, ``n_socs``, ``soc_names``,
        ``max_tc``, ``matched_drug``, ``nearest_drugs``, ``predicted_socs``,
        ``low_similarity_warning``, ``caveats``, and ``warnings``.
    """
    curated, mol, warnings_list = _resolve_mol_input(curated_or_smiles)
    caveats = list(MANDATORY_SIDER4_CAVEATS)

    base_out: Dict[str, Any] = {
        "available": False,
        "n_drugs": 0,
        "n_socs": 0,
        "soc_names": [],
        "max_tc": 0.0,
        "exact_inchikey_match": False,
        "matched_drug": None,
        "nearest_drugs": [],
        "predicted_socs": [],
        "low_similarity_warning": True,
        "caveats": caveats,
        "warnings": list(warnings_list),
    }

    if mol is None:
        base_out["warnings"].append(
            "Invalid or excluded molecule: unable to run offline SIDER 4 ADR lookup."
        )
        base_out["warnings"].extend(caveats)
        return base_out

    sider_path = _resolve_sider_path(models_dir)
    index = load_sider4_index(models_dir=models_dir)
    if index is None:
        base_out["warnings"].append(
            f"Offline SIDER 4 index not found at {sider_path}; "
            "run 'python scripts/train_tab4_models.py --endpoints offtarget' to build it."
        )
        base_out["warnings"].extend(caveats)
        return base_out

    soc_names: List[str] = [str(s) for s in (index.get("soc_names") or [])]
    soc_matrix = np.asarray(index["soc_matrix"], dtype=np.uint8)
    ref_packed = np.asarray(index["morgan2_packed"], dtype=np.uint8)
    ref_pops = np.asarray(index["morgan2_popcounts"], dtype=np.uint16)
    smiles_list: Sequence[str] = index.get("smiles") or []
    inchikeys_list: Sequence[str] = index.get("inchikeys") or []
    n_drugs = int(index.get("n_drugs", soc_matrix.shape[0]))
    n_socs = len(soc_names)

    q_packed, q_pop = compute_morgan2_packed(mol)
    tcs = packed_tanimoto(q_packed, q_pop, ref_packed, ref_pops)

    if tcs.size == 0 or n_socs == 0:
        base_out["warnings"].append("SIDER 4 index is empty.")
        base_out["warnings"].extend(caveats)
        return base_out

    k = max(1, min(int(top_k), int(tcs.size)))
    top_indices = np.argsort(-tcs)[:k]
    max_tc = float(tcs[top_indices[0]])
    low_sim_warning = bool(max_tc < 0.33)

    query_ik = curated.inchikey if curated is not None else ""
    exact_ik_match = False
    if query_ik and len(inchikeys_list) == tcs.size:
        for idx in top_indices:
            if str(inchikeys_list[int(idx)]) == query_ik:
                exact_ik_match = True
                break

    nearest_drugs: List[Dict[str, Any]] = []
    for rank, idx_np in enumerate(top_indices, start=1):
        idx = int(idx_np)
        tc_val = float(tcs[idx])
        row_socs = [soc_names[c] for c in range(n_socs) if int(soc_matrix[idx, c]) > 0]
        smi = str(smiles_list[idx]) if idx < len(smiles_list) else ""
        ik = str(inchikeys_list[idx]) if idx < len(inchikeys_list) else ""
        nearest_drugs.append(
            {
                "rank": rank,
                "tanimoto": round(tc_val, 4),
                "inchikey": ik,
                "smiles": smi,
                "n_active_socs": len(row_socs),
                "active_socs": row_socs,
            }
        )

    top_drug = nearest_drugs[0]
    match_label = "exact" if (exact_ik_match or max_tc >= 0.999) else "analog"
    matched_drug_str = (
        f"{top_drug['inchikey'] or top_drug['smiles']} "
        f"(SIDER 4 {match_label}, Morgan2 Tc={top_drug['tanimoto']:.3f})"
    )

    # Similarity-weighted MedDRA SOC aggregation across top-K SIDER 4 neighbors
    top_tcs = tcs[top_indices].astype(np.float64)
    tc_sum = float(top_tcs.sum())
    if tc_sum > 0.0:
        weights = top_tcs / tc_sum
    else:
        weights = np.full(k, 1.0 / float(k), dtype=np.float64)

    sub_matrix = soc_matrix[top_indices].astype(np.float64)
    sider_soc_scores = np.dot(weights, sub_matrix)  # shape (n_socs,)
    sider_soc_counts = sub_matrix.sum(axis=0).astype(int)

    # Cross-reference Safety44 hit linked_sider_socs (only for genuine hits)
    safety44_soc_links: Dict[str, List[str]] = {}
    if safety44_hits:
        registry = get_safety44_by_gene(path=safety44_path)
        for hit in safety44_hits:
            if hit.sea_votes < 1 and hit.max_tc_morgan2 < 0.33:
                continue
            gene = str(hit.gene_symbol).upper()
            meta = registry.get(gene)
            if not meta:
                continue
            for soc in meta.get("linked_sider_socs") or []:
                safety44_soc_links.setdefault(str(soc), [])
                if gene not in safety44_soc_links[str(soc)]:
                    safety44_soc_links[str(soc)].append(gene)

    conf_tier, _ = classify_max_tc_tier(max_tc)

    predicted_socs: List[Dict[str, Any]] = []
    seen_socs: set[str] = set()
    for c, soc in enumerate(soc_names):
        s_score = float(sider_soc_scores[c])
        s_count = int(sider_soc_counts[c])
        linked_genes = safety44_soc_links.get(soc, [])
        if s_count == 0 and not linked_genes:
            continue
        # Combine SIDER similarity-weighted score with Safety44 target support bonus
        s44_boost = min(0.30, 0.10 * len(linked_genes))
        combined = min(1.0, round(s_score * max(max_tc, 0.15) + s44_boost, 4))
        predicted_socs.append(
            {
                "soc": soc,
                "sider_similarity_score": round(s_score, 4),
                "sider_neighbor_count": s_count,
                "top_k": k,
                "safety44_linked_genes": linked_genes,
                "combined_score": combined,
                "confidence_tier": conf_tier,
            }
        )
        seen_socs.add(soc)

    # Include any Safety44-linked SOC not matching exact capitalization in soc_names
    for soc, linked_genes in safety44_soc_links.items():
        if soc not in seen_socs:
            predicted_socs.append(
                {
                    "soc": soc,
                    "sider_similarity_score": 0.0,
                    "sider_neighbor_count": 0,
                    "top_k": k,
                    "safety44_linked_genes": linked_genes,
                    "combined_score": round(min(1.0, 0.10 * len(linked_genes)), 4),
                    "confidence_tier": conf_tier,
                }
            )

    predicted_socs.sort(
        key=lambda r: (
            -float(r["combined_score"]),
            -float(r["sider_similarity_score"]),
            -len(r["safety44_linked_genes"]),
            r["soc"],
        )
    )

    warnings_out = list(warnings_list)
    if low_sim_warning:
        warnings_out.append(
            f"Low structural similarity to SIDER 4 marketed drugs "
            f"(Morgan2 maxTC = {max_tc:.3f} < 0.33): nearest-neighbor clinical ADR "
            "projections are low-confidence / out-of-domain."
        )
    warnings_out.extend(caveats)

    return {
        "available": True,
        "n_drugs": n_drugs,
        "n_socs": n_socs,
        "soc_names": soc_names,
        "max_tc": round(max_tc, 4),
        "exact_inchikey_match": exact_ik_match,
        "matched_drug": matched_drug_str,
        "nearest_drugs": nearest_drugs,
        "predicted_socs": predicted_socs,
        "low_similarity_warning": low_sim_warning,
        "caveats": caveats,
        "warnings": warnings_out,
    }


# ---------------------------------------------------------------------------
# 2. Tier-1 Mechanistic PK (CYP) & PD (Safety44) DDI Evaluation
# ---------------------------------------------------------------------------


def _extract_cyp_endpoints(
    admet_report: Optional[Union[ADMETReport, Dict[str, Any]]],
) -> Dict[str, Any]:
    """Extract CYP EndpointPrediction objects or dicts from ADMETReport."""
    if admet_report is None:
        return {}

    collected: Dict[str, Any] = {}
    if isinstance(admet_report, dict):
        cyp_prof = admet_report.get("cyp_profile") or {}
        endpoints = admet_report.get("endpoints") or {}
    else:
        cyp_prof = getattr(admet_report, "cyp_profile", None) or {}
        endpoints = getattr(admet_report, "endpoints", None) or {}

    if isinstance(endpoints, dict):
        for k, v in endpoints.items():
            if "cyp" in str(k).lower():
                collected[str(k)] = v
    if isinstance(cyp_prof, dict):
        for k, v in cyp_prof.items():
            collected[str(k)] = v
    return collected


def _is_cyp_positive(ep: Any) -> Tuple[bool, Optional[float], str]:
    """Determine if a CYP EndpointPrediction or dict signals positive inhibition."""
    if ep is None:
        return False, None, "Unknown"

    if isinstance(ep, EndpointPrediction):
        pred = ep.prediction
        prob = ep.probability
        risk = ep.risk_level or "Unknown"
    elif isinstance(ep, dict):
        pred = ep.get("prediction")
        prob = ep.get("probability")
        risk = str(ep.get("risk_level") or "Unknown")
    else:
        return False, None, "Unknown"

    prob_f: Optional[float] = None
    if prob is not None:
        try:
            prob_f = float(prob)
        except (TypeError, ValueError):
            prob_f = None

    if isinstance(pred, bool):
        is_pos = pred
    elif isinstance(pred, (int, float, np.integer, np.floating)):
        is_pos = float(pred) >= 0.5
    elif isinstance(pred, str):
        is_pos = pred.strip().lower() in {"1", "true", "yes", "inhibitor", "positive", "active"}
    elif prob_f is not None:
        is_pos = prob_f >= 0.5
    else:
        is_pos = False

    if is_pos and risk == "Unknown":
        risk = "High" if (prob_f is not None and prob_f >= 0.70) else "Moderate"
    return is_pos, prob_f, risk


def _match_cyp_catalog_key(endpoint_name: str) -> Optional[str]:
    """Match an endpoint name (e.g. 'cyp3a4_veith') to canonical CYP catalog key."""
    low = endpoint_name.lower()
    for key in _CYP_DDI_CATALOG:
        if key in low:
            return key
    return None


def evaluate_tier1_ddi(
    curated_or_smiles: MolInput,
    admet_report: Optional[Union[ADMETReport, Dict[str, Any]]] = None,
    herg_report: Optional[Union[HERGReport, Dict[str, Any]]] = None,
    safety44_hits: Optional[Sequence[OffTargetHit]] = None,
    sider_max_tc: float = 0.0,
) -> Dict[str, Any]:
    """Evaluate Tier-1 mechanistic PK (CYP450) and PD (Safety44) DDI alerts.

    Pairs:
    1. **PK / CYP DDI Alerts**: Evaluates ``admet_report.cyp_profile``
       (``cyp2c9_veith``, ``cyp2d6_veith``, ``cyp3a4_veith``, plus any additional
       CYP1A2/2C19/2E1 endpoints) and emits concrete victim-drug collision warnings.
    2. **PD / Safety44 Collision Alerts**: Evaluates predicted Safety44 hits
       (and ``herg_report``) for critical pharmacodynamic collisions on ``MAOA``,
       ``SLC6A4``, ``KCNH2``, ``SCN5A``, ``HTR2B``, ``OPRM1`` (plus ``KCNQ1``,
       ``ACHE``, ``GABRA1``, ``ADRA1A``).
    3. **Mandatory Cold-Start Warning**: Whenever ``sider_max_tc < 0.85`` (unseen
       or novel scaffold), emits an explicit CSK-DDI inductive cold-start warning
       (50.3% S1 / 23.8% S2 Macro-F1; long-tail DDI classes <= 50 pairs).

    Args:
        curated_or_smiles: ``CuratedMolecule``, RDKit ``Chem.Mol``, or SMILES string.
        admet_report: Optional Phase 2 ``ADMETReport`` providing ``cyp_profile``.
        herg_report: Optional Phase 2 ``HERGReport`` for additive QT/TdP checks.
        safety44_hits: Optional list of ``OffTargetHit`` records from ``screen_safety44``.
        sider_max_tc: Maximum Morgan2 Tanimoto similarity to SIDER 4 marketed drugs.

    Returns:
        Dict with ``cyp_ddi_alerts``, ``pd_ddi_collisions``,
        ``ddi_cold_start_warning``, ``ddi_risk_level``, and ``warnings``.
    """
    _, _, warnings_list = _resolve_mol_input(curated_or_smiles)

    # --- 1. PK / CYP450 DDI Alerts ---
    cyp_ddi_alerts: List[Dict[str, Any]] = []
    cyp_endpoints = _extract_cyp_endpoints(admet_report)
    seen_isoforms: set[str] = set()

    for ep_name, ep_obj in cyp_endpoints.items():
        is_pos, prob_f, ep_risk = _is_cyp_positive(ep_obj)
        if not is_pos:
            continue

        cat_key = _match_cyp_catalog_key(ep_name)
        if cat_key is not None:
            meta = _CYP_DDI_CATALOG[cat_key]
            isoform = meta["isoform"]
            victims = list(meta["victim_drug_classes"])
            consequence = meta["clinical_consequence"]
        else:
            isoform = ep_name.upper()
            victims = ["Co-administered substrates of " + isoform]
            consequence = (
                f"Predicted {isoform} inhibition may elevate systemic exposure of "
                "victim substrates metabolized by this cytochrome P450 isoform."
            )

        if isoform in seen_isoforms:
            continue
        seen_isoforms.add(isoform)

        severity = (
            "High"
            if (prob_f is not None and prob_f >= 0.70) or ep_risk == "High"
            else "Moderate"
        )
        prob_txt = f" (p={prob_f:.3f})" if prob_f is not None else ""
        cyp_ddi_alerts.append(
            {
                "isoform": isoform,
                "endpoint": ep_name,
                "mechanism": "PK / Cytochrome P450 Inhibition",
                "probability": round(prob_f, 4) if prob_f is not None else None,
                "severity": severity,
                "victim_drug_classes": victims,
                "clinical_consequence": consequence,
                "alert_message": (
                    f"{isoform} inhibition predicted{prob_txt}: victim-drug DDI risk with "
                    f"{'; '.join(victims[:3])}. {consequence}"
                ),
            }
        )

    # --- 2. PD / Safety44 Collision Alerts ---
    pd_ddi_collisions: List[Dict[str, Any]] = []
    alerted_pd_genes: set[str] = set()

    if safety44_hits:
        for hit in safety44_hits:
            gene = str(hit.gene_symbol).upper()
            if not gene or gene in alerted_pd_genes:
                continue

            # Only raise PD collision alerts on genuine predicted hits (not 0-vote low-TC fallback)
            is_genuine_hit = bool(
                int(hit.sea_votes) >= 1 or float(hit.max_tc_morgan2) >= 0.33
            )
            if not is_genuine_hit:
                continue

            if gene in _PRIMARY_PD_DDI_TARGETS:
                spec = _PRIMARY_PD_DDI_TARGETS[gene]
                alerted_pd_genes.add(gene)
                pd_ddi_collisions.append(
                    {
                        "gene_symbol": gene,
                        "target_name": hit.target_name,
                        "severity": spec["severity"],
                        "collision_type": spec["collision_type"],
                        "interacting_drug_classes": list(spec["interacting_drug_classes"]),
                        "mechanism": spec["mechanism"],
                        "evidence_source": "Safety44 SEA / maxTC",
                        "sea_votes": int(hit.sea_votes),
                        "max_tc_morgan2": float(hit.max_tc_morgan2),
                        "confidence_tier": hit.confidence_tier,
                        "low_confidence_flag": bool(hit.low_confidence_flag),
                    }
                )
            elif gene in _SECONDARY_PD_DDI_TARGETS and (
                int(hit.sea_votes) >= 2 or float(hit.max_tc_morgan2) >= 0.50
            ):
                spec = _SECONDARY_PD_DDI_TARGETS[gene]
                alerted_pd_genes.add(gene)
                pd_ddi_collisions.append(
                    {
                        "gene_symbol": gene,
                        "target_name": hit.target_name,
                        "severity": spec["severity"],
                        "collision_type": spec["collision_type"],
                        "interacting_drug_classes": list(spec["interacting_drug_classes"]),
                        "mechanism": spec["mechanism"],
                        "evidence_source": "Safety44 SEA / maxTC",
                        "sea_votes": int(hit.sea_votes),
                        "max_tc_morgan2": float(hit.max_tc_morgan2),
                        "confidence_tier": hit.confidence_tier,
                        "low_confidence_flag": bool(hit.low_confidence_flag),
                    }
                )

    # Cross-check Phase 2 HERGReport for KCNH2 additive QT/TdP PD collision
    if herg_report is not None:
        if isinstance(herg_report, dict):
            h_risk = str(herg_report.get("risk_level") or "Unknown")
            h_prob = herg_report.get("probability")
            h_margin_ok = herg_report.get("safety_margin_adequate")
        else:
            h_risk = str(getattr(herg_report, "risk_level", "Unknown") or "Unknown")
            h_prob = getattr(herg_report, "probability", None)
            h_margin_ok = getattr(herg_report, "safety_margin_adequate", None)

        herg_flagged = bool(
            h_risk in {"High", "Moderate"}
            or (h_prob is not None and float(h_prob) >= 0.5)
            or (h_margin_ok is False)
        )
        if herg_flagged:
            if "KCNH2" not in alerted_pd_genes:
                spec = _PRIMARY_PD_DDI_TARGETS["KCNH2"]
                alerted_pd_genes.add("KCNH2")
                pd_ddi_collisions.append(
                    {
                        "gene_symbol": "KCNH2",
                        "target_name": "hERG Potassium Channel (Kv11.1)",
                        "severity": "High" if (h_risk == "High" or h_margin_ok is False) else "Moderate",
                        "collision_type": spec["collision_type"],
                        "interacting_drug_classes": list(spec["interacting_drug_classes"]),
                        "mechanism": spec["mechanism"],
                        "evidence_source": "HERGReport (ICH S7B hERG QSAR)",
                        "herg_probability": round(float(h_prob), 4) if h_prob is not None else None,
                        "herg_risk_level": h_risk,
                        "safety_margin_adequate": h_margin_ok,
                    }
                )
            else:
                for col in pd_ddi_collisions:
                    if col["gene_symbol"] == "KCNH2":
                        col["evidence_source"] = "Safety44 SEA / maxTC + HERGReport (ICH S7B)"
                        col["herg_probability"] = (
                            round(float(h_prob), 4) if h_prob is not None else None
                        )
                        col["herg_risk_level"] = h_risk

    # --- 3. Mandatory CSK-DDI Cold-Start Uncertainty Warning ---
    sider_tc_val = float(sider_max_tc) if sider_max_tc is not None else 0.0
    if sider_tc_val < COLD_START_KNOWN_DRUG_TC_THRESHOLD:
        ddi_cold_start_warning = CSK_DDI_COLD_START_WARNING_TEMPLATE.format(
            max_tc=sider_tc_val
        )
    else:
        ddi_cold_start_warning = ""

    # Overall Tier-1 DDI risk summary
    if any(a.get("severity") == "High" for a in cyp_ddi_alerts) or any(
        c.get("severity") == "High" for c in pd_ddi_collisions
    ):
        ddi_risk_level = "High"
    elif cyp_ddi_alerts or pd_ddi_collisions:
        ddi_risk_level = "Moderate"
    else:
        ddi_risk_level = "Low"

    return {
        "cyp_ddi_alerts": cyp_ddi_alerts,
        "pd_ddi_collisions": pd_ddi_collisions,
        "ddi_cold_start_warning": ddi_cold_start_warning,
        "ddi_risk_level": ddi_risk_level,
        "warnings": warnings_list,
    }


# ---------------------------------------------------------------------------
# 3. ClinToxReport SIDER 4 Enrichment Helper
# ---------------------------------------------------------------------------


def enrich_clintox_with_sider(
    clintox_report: ClinToxReport,
    sider_result: Dict[str, Any],
) -> ClinToxReport:
    """Enrich a Phase 2 ``ClinToxReport`` with offline SIDER 4 ADR lookup results.

    Populates ``sider_matched_drug`` and ``sider_adrs`` and appends deduplicated
    SIDER 4 caveats / low-similarity warnings without mutating the input report.

    Args:
        clintox_report: Existing ``ClinToxReport`` instance.
        sider_result: Dictionary returned by ``map_sider_adrs(...)``.

    Returns:
        New enriched ``ClinToxReport`` instance.
    """
    enriched = copy.deepcopy(clintox_report)
    if not isinstance(sider_result, dict):
        return enriched

    if sider_result.get("available"):
        enriched.sider_matched_drug = sider_result.get("matched_drug")
        enriched.sider_adrs = list(sider_result.get("predicted_socs") or [])

    existing_warnings = set(enriched.warnings)
    for w in sider_result.get("warnings") or []:
        if w not in existing_warnings:
            enriched.warnings.append(w)
            existing_warnings.add(w)
    for c in sider_result.get("caveats") or []:
        if c not in existing_warnings:
            enriched.warnings.append(c)
            existing_warnings.add(c)
    return enriched


# ---------------------------------------------------------------------------
# 4. Unified Off-Target + SIDER 4 + Tier-1 DDI Entrypoint
# ---------------------------------------------------------------------------


def _dedupe_strings(items: Sequence[str]) -> List[str]:
    """Deduplicate string warnings/caveats while preserving order."""
    seen: set[str] = set()
    out: List[str] = []
    for item in items:
        s = str(item).strip()
        if s and s not in seen:
            seen.add(s)
            out.append(s)
    return out


def predict_offtarget_and_ddi(
    curated_or_smiles: MolInput,
    admet_report: Optional[Union[ADMETReport, Dict[str, Any]]] = None,
    herg_report: Optional[Union[HERGReport, Dict[str, Any]]] = None,
    models_dir: Optional[Union[str, Path]] = None,
    p_threshold: float = 0.05,
    top_k_sider: int = 5,
    safety44_path: Optional[Union[str, Path]] = None,
) -> OffTargetReport:
    """Run unified offline Safety44 SEA screening, SIDER 4 ADR mapping, and Tier-1 DDI.

    Args:
        curated_or_smiles: ``CuratedMolecule``, RDKit ``Chem.Mol``, or SMILES string.
        admet_report: Optional Phase 2 ``ADMETReport`` (for PK CYP DDI alerts).
        herg_report: Optional Phase 2 ``HERGReport`` (for additive QT/TdP PD checks).
        models_dir: Optional directory holding ``safety44_reference.joblib`` and
            ``sider4_index.joblib``.
        p_threshold: Multi-FP SEA EVD P-value vote cutoff (default ``0.05``).
        top_k_sider: Number of nearest SIDER 4 marketed drugs to aggregate (default 5).
        safety44_path: Optional custom path to ``safety44_targets.json``.

    Returns:
        Populated ``safety.schemas.OffTargetReport``.
    """
    t0 = time.perf_counter()

    # Curate once upfront so Safety44 SEA, SIDER 4, and DDI share the same parent
    curated, mol, init_warnings = _resolve_mol_input(curated_or_smiles)
    shared_input: MolInput = (
        curated if curated is not None else (mol if mol is not None else curated_or_smiles)
    )

    hits, sea_meta = screen_safety44(
        shared_input,
        models_dir=models_dir,
        p_threshold=p_threshold,
        safety44_path=safety44_path,
    )

    sider_res = map_sider_adrs(
        shared_input,
        safety44_hits=hits,
        models_dir=models_dir,
        top_k=top_k_sider,
        safety44_path=safety44_path,
    )

    ddi_res = evaluate_tier1_ddi(
        shared_input,
        admet_report=admet_report,
        herg_report=herg_report,
        safety44_hits=hits,
        sider_max_tc=float(sider_res.get("max_tc", 0.0)),
    )

    sider_summary_notes: List[str] = []
    if sider_res.get("available"):
        top_socs = [r["soc"] for r in (sider_res.get("predicted_socs") or [])[:5]]
        sider_summary_notes.append(
            f"SIDER 4 nearest marketed drug: {sider_res.get('matched_drug')} "
            f"(top MedDRA SOCs: {', '.join(top_socs) if top_socs else 'none'})."
        )

    combined_warnings = _dedupe_strings(
        list(init_warnings)
        + list(sea_meta.get("warnings") or [])
        + sider_summary_notes
        + list(sider_res.get("warnings") or [])
        + list(ddi_res.get("warnings") or [])
    )

    runtime_ms = round((time.perf_counter() - t0) * 1000.0, 2)

    return OffTargetReport(
        hits=hits,
        safety44_hits=[h for h in hits if h.is_safety44],
        promiscuity_index_pct=float(sea_meta.get("promiscuity_index_pct", 0.0)),
        promiscuity_tier=str(sea_meta.get("promiscuity_tier", "Selective")),
        max_tc_overall=float(sea_meta.get("max_tc_overall", 0.0)),
        low_similarity_warning=bool(sea_meta.get("low_similarity_warning", False)),
        cyp_ddi_alerts=list(ddi_res.get("cyp_ddi_alerts") or []),
        pd_ddi_collisions=list(ddi_res.get("pd_ddi_collisions") or []),
        ddi_cold_start_warning=str(ddi_res.get("ddi_cold_start_warning", "")),
        warnings=combined_warnings,
        runtime_ms=runtime_ms,
    )
