"""Tier-1 offline physicochemical, drug-likeness, BOILED-Egg, and screening-artifact rules
for Bio-Impact Analyzer (Bio_V2) Tab 4 ADMET profiling.

All calculations run 100% offline in RDKit (< 15 ms/ligand warm).

Wiki Traceability:
- wiki/admet-prediction-platforms.md (Bioavailability Radar bounds, ESOL solubility scale,
  SwissADME vs ADMETlab 3.0 vs pkCSM architecture & Tier-1 offline design)
- wiki/daina-2017-swissadme.md (Bioavailability Radar pink zone, WLOGP/TPSA including S & P,
  BOILED-Egg passive HIA/BBB + P-gp overlay, Abbott Bioavailability Score 4 classes,
  PAINS 481 / Brenk 105 alerts, Ertl SA Score)
- wiki/chemical-screening-artifacts.md (PAINS interference mechanisms, Shoichet colloidal
  aggregation physics, 0.01% Triton X-100 detergent counter-screen, pre/post-docking triage)
- wiki/clinical-toxicity-clintox-and-sider.md (QED clinical toxicity AUROC = 0.581 caveat;
  structure-only drug-likeness rules cannot predict clinical trial safety)
- wiki/ligand-preparation-and-protonation.md (covalent inhibitor & triage filtering guardrails)
- wiki/chemical-structure-curation-rdkit.md (standardized parent structure handling)

Primary Literature References (exact numeric rule cutoffs and equations beyond wiki summaries):
- Lipinski et al. (1997/2001), Adv. Drug Deliv. Rev. 46:3-26 (Rule of 5: MW<=500, LogP<=5,
  HBD<=5, HBA<=10, <=1 violation; SwissADME variant MLOGP<=4.15)
- Veber et al. (2002), J. Med. Chem. 45:2615-2623 (RotB<=10, TPSA<=140 A^2)
- Egan et al. (2000), J. Med. Chem. 43:3867-3877 (WLOGP<=5.88, TPSA<=131.6 A^2)
- Ghose et al. (1999), J. Comb. Chem. 1:55-68 (160<=MW<=480, -0.4<=WLOGP<=5.6,
  40<=MR<=130, 20<=total_atoms<=70)
- Muegge et al. (2001), J. Med. Chem. 44:1841-1846 (200<=MW<=600, -2<=LogP<=5,
  TPSA<=150, rings<=7, C>4, heteroatoms>1, RotB<=15, HBA<=10, HBD<=5)
- Bickerton et al. (2012), Nat. Chem. 4:90-98 (QED)
- Ertl & Schuffenhauer (2009), J. Cheminform. 1:8 (Synthetic Accessibility Score, 1-10)
- Martin (2005), J. Med. Chem. 48:3164-3170 (Abbott Bioavailability Score: 0.11/0.17/0.56/0.85)
- Delaney (2004), J. Chem. Inf. Comput. Sci. 44:1000-1005 (ESOL linear log S equation)
- Daina & Zoete (2016), ChemMedChem 11:1117-1121 (BOILED-Egg WLOGP vs TPSA ellipse parameters)
- Baell & Holloway (2010), J. Med. Chem. 53:2719-2740 (PAINS_A/B/C SMARTS)
- Brenk et al. (2008), ChemMedChem 3:435-444 (105 structural alert SMARTS)
- Irwin et al. (2015), J. Med. Chem. 58:7076-7087 (colloidal aggregation screening heuristic)
"""

from __future__ import annotations

import importlib.util
import logging
import math
import os
import time
from functools import lru_cache
from typing import Any, Dict, List, Optional, Tuple, Union

from rdkit import Chem
from rdkit.Chem import (
    Crippen,
    Descriptors,
    FilterCatalog,
    QED,
    RDConfig,
    rdMolDescriptors,
)

from safety.schemas import CuratedMolecule

logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# BOILED-Egg Ellipse Parameters (Daina & Zoete 2016, ChemMedChem 11:1117-1121)
# Coordinates in (TPSA [A^2], WLOGP) plane:
#   White (HIA passive): center=(71.051, 2.292), axes=(142.081, 8.740), angle=-1.031325 deg (-0.018 rad)
#   Yolk  (BBB passive): center=(38.117, 3.177), axes=(82.061, 5.557),  angle=-0.171887 deg (-0.003 rad)
# ---------------------------------------------------------------------------
_BOILED_EGG_WHITE: Dict[str, float] = {
    "cx": 71.051,
    "cy": 2.292,
    "a": 142.081 / 2.0,
    "b": 8.740 / 2.0,
    "angle_rad": math.radians(-1.031325),
}

_BOILED_EGG_YOLK: Dict[str, float] = {
    "cx": 38.117,
    "cy": 3.177,
    "a": 82.061 / 2.0,
    "b": 5.557 / 2.0,
    "angle_rad": math.radians(-0.171887),
}

# ---------------------------------------------------------------------------
# Compiled SMARTS patterns (cached once at module import)
# ---------------------------------------------------------------------------
# Acidic / anionic groups at physiological pH (Martin 2005 Abbott Bioavailability Score)
_ACIDIC_GROUP_SMARTS: Tuple[Tuple[str, str], ...] = (
    ("carboxylic_acid", "[CX3](=O)[OX2H1,OX1-]"),
    ("sulfonic_or_sulfinic_acid", "[SX4,SX3](=O)(=O)[OX2H1,OX1-]"),
    ("phosphonic_or_phosphoric_acid", "[PX4](=O)([OX2H1,OX1-])"),
    ("tetrazole", "c1nnn[nH]1"),
    ("acylsulfonamide", "[CX3](=O)[NX3H1][SX4](=O)(=O)"),
)

# Basic aliphatic amines (used to distinguish zwitterions from net anions)
_BASIC_AMINE_SMARTS: Tuple[Tuple[str, str], ...] = (
    ("aliphatic_amine", "[NX3;H2,H1,H0;!$(NC=O);!$(NS=O);!$(Nc);!$([N+](=O)[O-])]"),
    ("amidine_guanidine", "[CX3](=[NX2])[NX3]"),
)

# Colloidal aggregator heuristic scaffolds (wiki/chemical-screening-artifacts.md)
_AGGREGATOR_SCAFFOLD_SMARTS: Tuple[Tuple[str, str], ...] = (
    ("rhodanine", "[#6]1(=O)[#7][#6](=[S])[#16][#6]1"),
    ("para_quinone", "[#6]1(=O)[#6]=[#6][#6](=O)[#6]=[#6]1"),
    ("ortho_quinone", "[#6]1(=O)[#6](=O)[#6]=[#6][#6]=[#6]1"),
    ("catechol", "[c]([OX2H1])[c]([OX2H1])"),
    ("flavone", "O=c1cc(-c2ccccc2)oc2ccccc12"),
)

# Approved small-molecule kinase inhibitor core motifs (for triage guardrail context)
_KINASE_SCAFFOLD_SMARTS: Tuple[Tuple[str, str], ...] = (
    ("4_anilinoquinazoline", "c1ccc(Nc2ncnc3ccccc23)cc1"),
    ("2_anilinopyrimidine", "c1ccc(Nc2nccc(*)n2)cc1"),
    ("aminopyrazolopyrimidine", "Nc1ncnc2c1c(*)nn2*"),
    ("2_aminothiazole_kinase", "c1nc(Nc2ccccc2)sc1"),
    ("indolinone_kinase", "O=C1Nc2ccccc2C1=C"),
)


def _compile_smarts_table(
    entries: Tuple[Tuple[str, str], ...],
) -> List[Tuple[str, Chem.Mol]]:
    compiled: List[Tuple[str, Chem.Mol]] = []
    for name, sma in entries:
        pat = Chem.MolFromSmarts(sma)
        if pat is not None:
            compiled.append((name, pat))
    return compiled


_ACIDIC_PATS = _compile_smarts_table(_ACIDIC_GROUP_SMARTS)
_BASIC_PATS = _compile_smarts_table(_BASIC_AMINE_SMARTS)
_AGGREGATOR_PATS = _compile_smarts_table(_AGGREGATOR_SCAFFOLD_SMARTS)
_KINASE_SCAFFOLD_PATS = _compile_smarts_table(_KINASE_SCAFFOLD_SMARTS)


# ---------------------------------------------------------------------------
# Cached RDKit FilterCatalogs & Ertl SA_Score loader
# ---------------------------------------------------------------------------


@lru_cache(maxsize=1)
def _get_pains_catalog() -> FilterCatalog.FilterCatalog:
    """Build RDKit PAINS_A/B/C catalog once (Baell & Holloway 2010)."""
    params = FilterCatalog.FilterCatalogParams()
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS_A)
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS_B)
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS_C)
    return FilterCatalog.FilterCatalog(params)


@lru_cache(maxsize=1)
def _get_brenk_catalog() -> FilterCatalog.FilterCatalog:
    """Build RDKit Brenk 105-SMARTS structural alert catalog once (Brenk et al. 2008)."""
    params = FilterCatalog.FilterCatalogParams()
    params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    return FilterCatalog.FilterCatalog(params)


@lru_cache(maxsize=1)
def _load_sascorer_module() -> Optional[Any]:
    """Load Ertl & Schuffenhauer sascorer from RDKit Contrib without mutating sys.path."""
    sa_path = os.path.join(RDConfig.RDContribDir, "SA_Score", "sascorer.py")
    if not os.path.isfile(sa_path):
        logger.warning("RDKit Contrib SA_Score not found at %s; will use fallback.", sa_path)
        return None
    try:
        spec = importlib.util.spec_from_file_location("rdkit_contrib_sascorer", sa_path)
        if spec is None or spec.loader is None:
            return None
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        return module
    except Exception as exc:  # pragma: no cover - defensive fallback
        logger.warning("Failed to load RDKit sascorer.py (%s); will use fallback.", exc)
        return None


def compute_sa_score(mol: Chem.Mol) -> Tuple[float, str]:
    """Compute Ertl Synthetic Accessibility Score in [1.0, 10.0] (1=easy, 10=difficult).

    Uses RDKit's official Contrib/SA_Score/sascorer.py (Ertl & Schuffenhauer 2009;
    wiki/daina-2017-swissadme.md) with a deterministic structural-complexity fallback
    if the Contrib module is unavailable.
    """
    sascorer = _load_sascorer_module()
    if sascorer is not None:
        try:
            score = float(sascorer.calculateScore(mol))
            return float(max(1.0, min(10.0, score))), "rdkit_contrib_sascorer"
        except Exception as exc:  # pragma: no cover - defensive fallback
            logger.warning("sascorer.calculateScore failed (%s); using fallback.", exc)

    # Clean deterministic fallback approximating Ertl size/stereo/ring complexity
    n_atoms = max(1, mol.GetNumHeavyAtoms())
    n_chiral = len(Chem.FindMolChiralCenters(mol, includeUnassigned=True))
    n_spiro = rdMolDescriptors.CalcNumSpiroAtoms(mol)
    n_bridge = rdMolDescriptors.CalcNumBridgeheadAtoms(mol)
    ring_info = mol.GetRingInfo()
    n_macro = sum(1 for r in ring_info.AtomRings() if len(r) > 8)
    size_penalty = max(0.0, (n_atoms ** 1.005 - n_atoms) * 2.5)
    stereo_penalty = math.log10(n_chiral + 1.0) * 1.4
    spiro_penalty = math.log10(n_spiro + 1.0) * 1.2
    bridge_penalty = math.log10(n_bridge + 1.0) * 1.5
    macro_penalty = 1.2 if n_macro > 0 else 0.0
    raw = 1.8 + 0.06 * n_atoms + size_penalty + stereo_penalty + spiro_penalty + bridge_penalty + macro_penalty
    return float(max(1.0, min(10.0, raw))), "heuristic_fallback"


# ---------------------------------------------------------------------------
# Core Tier-1 Scientific Calculations
# ---------------------------------------------------------------------------


def _resolve_mol(mol_or_smiles: Union[Chem.Mol, CuratedMolecule, str]) -> Tuple[Chem.Mol, str]:
    """Convert RDKit Mol, CuratedMolecule, or SMILES string into an RDKit Mol + canonical SMILES."""
    if isinstance(mol_or_smiles, Chem.Mol):
        mol = mol_or_smiles
        smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
        return mol, smi

    if isinstance(mol_or_smiles, CuratedMolecule):
        smi_candidate = (mol_or_smiles.standardized_smiles or mol_or_smiles.raw_smiles or "").strip()
        mol = Chem.MolFromSmiles(smi_candidate) if smi_candidate else None
        if mol is None and mol_or_smiles.v2000_molblock:
            mol = Chem.MolFromMolBlock(mol_or_smiles.v2000_molblock, sanitize=True)
        if mol is None:
            raise ValueError(
                f"Unable to parse CuratedMolecule into RDKit Mol "
                f"(standardized_smiles={mol_or_smiles.standardized_smiles!r})."
            )
        smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
        return mol, smi

    if isinstance(mol_or_smiles, str):
        cleaned = mol_or_smiles.strip()
        if not cleaned:
            raise ValueError("Empty SMILES string provided to evaluate_tier1_admet.")
        mol = Chem.MolFromSmiles(cleaned)
        if mol is None:
            raise ValueError(f"Invalid SMILES string: {cleaned!r}")
        smi = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
        return mol, smi

    raise TypeError(
        f"Expected RDKit Mol, CuratedMolecule, or SMILES str; got {type(mol_or_smiles).__name__}."
    )


def compute_esol(mol: Chem.Mol, wlogp: Optional[float] = None, mw: Optional[float] = None,
                 rotb: Optional[int] = None) -> Tuple[float, str, float]:
    """Compute Delaney (2004) ESOL aqueous solubility log S (mol/L) & SwissADME class.

    Equation (Delaney 2004, J. Chem. Inf. Comput. Sci. 44:1000-1005):
        log S = 0.16 - 0.63 * cLogP - 0.0062 * MW + 0.066 * RB - 0.74 * AP

    Qualitative solubility scale (wiki/daina-2017-swissadme.md, wiki/admet-prediction-platforms.md):
        insoluble < -10 < poorly < -6 < moderately < -4 < soluble < -2 < very < 0 < highly
    """
    logp_val = Crippen.MolLogP(mol) if wlogp is None else wlogp
    mw_val = Descriptors.MolWt(mol) if mw is None else mw
    rb_val = rdMolDescriptors.CalcNumRotatableBonds(mol) if rotb is None else rotb

    n_heavy = mol.GetNumHeavyAtoms()
    n_aromatic_atoms = sum(1 for a in mol.GetAtoms() if a.GetIsAromatic())
    aromatic_prop = (float(n_aromatic_atoms) / float(n_heavy)) if n_heavy > 0 else 0.0

    log_s = 0.16 - 0.63 * logp_val - 0.0062 * mw_val + 0.066 * rb_val - 0.74 * aromatic_prop

    if log_s < -10.0:
        sol_class = "Insoluble"
    elif log_s < -6.0:
        sol_class = "Poorly soluble"
    elif log_s < -4.0:
        sol_class = "Moderately soluble"
    elif log_s < -2.0:
        sol_class = "Soluble"
    elif log_s < 0.0:
        sol_class = "Very soluble"
    else:
        sol_class = "Highly soluble"

    return float(log_s), sol_class, float(aromatic_prop)


def _point_in_ellipse(x: float, y: float, params: Dict[str, float]) -> bool:
    """Evaluate rotated ellipse containment ((u/a)^2 + (v/b)^2 <= 1.0)."""
    dx = x - params["cx"]
    dy = y - params["cy"]
    cos_t = math.cos(params["angle_rad"])
    sin_t = math.sin(params["angle_rad"])
    u = dx * cos_t + dy * sin_t
    v = -dx * sin_t + dy * cos_t
    val = (u / params["a"]) ** 2 + (v / params["b"]) ** 2
    return val <= 1.0


def evaluate_boiled_egg(wlogp: float, tpsa: float) -> Dict[str, Any]:
    """Classify passive HIA ('White') and passive BBB ('Yolk') via BOILED-Egg.

    Reference: Daina & Zoete (2016), ChemMedChem 11:1117-1121; wiki/daina-2017-swissadme.md.
    Returns placeholder `pgp_substrate=None` updated by Tier-2 `pgp_broccatelli` when loaded.
    """
    in_yolk = _point_in_ellipse(tpsa, wlogp, _BOILED_EGG_YOLK)
    in_white = _point_in_ellipse(tpsa, wlogp, _BOILED_EGG_WHITE)

    bbb_permeant = bool(in_yolk)
    hia_passive = bool(in_white or in_yolk)

    if bbb_permeant:
        region = "Yolk (BBB & HIA)"
    elif hia_passive:
        region = "White (HIA Only)"
    else:
        region = "Outside (Low Passive Absorption)"

    return {
        "wlogp": round(float(wlogp), 4),
        "tpsa": round(float(tpsa), 4),
        "hia_passive": hia_passive,
        "bbb_permeant": bbb_permeant,
        "region": region,
        "pgp_substrate": None,
        "pgp_probability": None,
        "pgp_marker": "Unknown (Tier-2 P-gp model not yet evaluated)",
        "note": (
            "BOILED-Egg evaluates passive gastrointestinal absorption (White) and passive "
            "blood-brain barrier permeation (Yolk) from WLOGP and TPSA only (Daina & Zoete 2016); "
            "active influx/efflux transporters beyond P-gp are not modeled "
            "(wiki/daina-2017-swissadme.md)."
        ),
    }


def compute_abbott_bioavailability_score(
    mol: Chem.Mol,
    tpsa: float,
    lipinski_violations: int,
) -> Tuple[float, str, bool]:
    """Compute Abbott Bioavailability Score (Martin 2005; wiki/daina-2017-swissadme.md).

    Probability of F >= 10% in rat (or measurable Caco-2 permeability) in four classes
    (0.11, 0.17, 0.56, 0.85):
    - Anionic at physiological pH (net negative charge):
        TPSA <= 75 A^2   -> 0.85
        75 < TPSA <= 150 -> 0.56
        TPSA > 150 A^2   -> 0.11
    - Non-anionic (neutral, cationic, or zwitterionic):
        Passes Lipinski Ro5 (<=1 violation) -> 0.56 (Martin 2005: 55%/56% class)
        Fails Lipinski Ro5  (>1 violation)  -> 0.17
    """
    formal_charge = Chem.GetFormalCharge(mol)
    n_acidic = sum(len(mol.GetSubstructMatches(pat)) for _, pat in _ACIDIC_PATS)
    n_basic = sum(len(mol.GetSubstructMatches(pat)) for _, pat in _BASIC_PATS)

    # Anionic if net formal charge < 0, OR acidic groups outnumber basic groups (non-zwitterionic anion)
    is_anionic = (formal_charge < 0) or (n_acidic > n_basic)

    if is_anionic:
        if tpsa <= 75.0:
            return 0.85, "High (85%, anionic & TPSA <= 75 A^2)", True
        if tpsa <= 150.0:
            return 0.56, "Moderate (56%, anionic & 75 < TPSA <= 150 A^2)", True
        return 0.11, "Low (11%, anionic & TPSA > 150 A^2)", True

    if lipinski_violations <= 1:
        return 0.56, "Moderate (56%, non-anionic & passes Lipinski Ro5)", False
    return 0.17, "Low (17%, non-anionic & fails Lipinski Ro5)", False


def _evaluate_screening_artifacts(
    mol: Chem.Mol,
    mw: float,
    wlogp: float,
    tpsa: float,
    is_covalent_intended: bool = False,
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]], Dict[str, Any], bool, str, List[str]]:
    """Run RDKit PAINS (A/B/C), Brenk (105 SMARTS), and Colloidal Aggregator heuristic."""
    warnings_list: List[str] = []

    pains_cat = _get_pains_catalog()
    pains_matches = pains_cat.GetMatches(mol)
    pains_alerts: List[Dict[str, Any]] = []
    seen_pains: set[str] = set()
    for entry in pains_matches:
        desc = str(entry.GetDescription())
        if desc not in seen_pains:
            seen_pains.add(desc)
            pains_alerts.append(
                {
                    "name": desc,
                    "catalog": "PAINS_A/B/C",
                    "triage_only": True,
                }
            )

    brenk_cat = _get_brenk_catalog()
    brenk_matches = brenk_cat.GetMatches(mol)
    brenk_alerts: List[Dict[str, Any]] = []
    seen_brenk: set[str] = set()
    for entry in brenk_matches:
        desc = str(entry.GetDescription())
        if desc not in seen_brenk:
            seen_brenk.add(desc)
            brenk_alerts.append(
                {
                    "name": desc,
                    "catalog": "BRENK",
                    "triage_only": True,
                }
            )

    # Colloidal aggregator heuristic (explicitly NOT Shoichet Aggregator Advisor)
    lipophilicity_flag = bool(wlogp > 3.5)
    mw_flag = bool(mw >= 300.0)
    tpsa_flag = bool(tpsa < 75.0)
    physchem_triad = lipophilicity_flag and mw_flag and tpsa_flag

    matched_agg_scaffolds: List[str] = [
        name for name, pat in _AGGREGATOR_PATS if mol.HasSubstructMatch(pat)
    ]

    if (physchem_triad and matched_agg_scaffolds) or (wlogp > 4.5 and mw_flag and tpsa_flag):
        agg_risk_level = "High"
    elif physchem_triad or matched_agg_scaffolds:
        agg_risk_level = "Moderate"
    else:
        agg_risk_level = "Low"

    agg_flagged = agg_risk_level in ("Moderate", "High")
    recommended_counter_screen = (
        "Run 0.01% Triton X-100 (or Tween-20) non-ionic detergent counter-screen, "
        "10x enzyme concentration shift, or DLS/centrifugation assay to rule out "
        "colloidal aggregation (wiki/chemical-screening-artifacts.md)."
        if agg_flagged
        else ""
    )

    aggregator_risk: Dict[str, Any] = {
        "flagged": agg_flagged,
        "risk_level": agg_risk_level,
        "lipophilicity_flag": lipophilicity_flag,
        "mw_flag": mw_flag,
        "tpsa_flag": tpsa_flag,
        "physchem_triad_triggered": physchem_triad,
        "matched_scaffolds": matched_agg_scaffolds,
        "is_shoichet_aggregator_advisor": False,
        "recommended_counter_screen": recommended_counter_screen,
        "method_note": (
            "Offline physicochemical + scaffold heuristic (logP > 3.5, MW >= 300, TPSA < 75, "
            "plus rhodanine/quinone/catechol/flavone SMARTS); explicitly NOT a live Shoichet "
            "Aggregator Advisor database lookup (wiki/chemical-screening-artifacts.md)."
        ),
    }

    if agg_flagged:
        warnings_list.append(
            f"Colloidal aggregator risk ({agg_risk_level}): {recommended_counter_screen}"
        )

    # Check approved kinase inhibitor core scaffold for covalent/electrophile guardrail
    matched_kinase_motifs = [
        name for name, pat in _KINASE_SCAFFOLD_PATS if mol.HasSubstructMatch(pat)
    ]
    kinase_scaffold_detected = bool(matched_kinase_motifs)

    if is_covalent_intended or kinase_scaffold_detected:
        reasons: List[str] = []
        if is_covalent_intended:
            reasons.append("is_covalent_intended=True")
        if kinase_scaffold_detected:
            reasons.append(f"approved kinase drug scaffold motif detected ({', '.join(matched_kinase_motifs)})")
        triage_guardrail_note = (
            f"Covalent / kinase triage guardrail active ({'; '.join(reasons)}): "
            "PAINS, Brenk, and electrophile/warhead alerts are triage flags ONLY and must NOT "
            "blindly reject genuine target-specific hits or intentionally covalent inhibitors "
            "(wiki/chemical-screening-artifacts.md; wiki/ligand-preparation-and-protonation.md)."
        )
        warnings_list.append(triage_guardrail_note)
    else:
        triage_guardrail_note = (
            "PAINS and Brenk structural alerts are medicinal-chemistry triage flags and should "
            "be interpreted in assay/target context rather than used as blind hard rejections "
            "(wiki/chemical-screening-artifacts.md; wiki/ligand-preparation-and-protonation.md)."
        )
        if pains_alerts or brenk_alerts:
            warnings_list.append(
                f"Structural triage alerts triggered (PAINS={len(pains_alerts)}, "
                f"Brenk={len(brenk_alerts)}): verify target specificity experimentally rather "
                f"than blindly discarding genuine hits (wiki/chemical-screening-artifacts.md)."
            )

    return (
        pains_alerts,
        brenk_alerts,
        aggregator_risk,
        kinase_scaffold_detected,
        triage_guardrail_note,
        warnings_list,
    )


def evaluate_tier1_admet(
    mol_or_smiles: Union[Chem.Mol, CuratedMolecule, str],
    is_covalent_intended: bool = False,
) -> Dict[str, Any]:
    """Run 100% offline Tier-1 RDKit ADMET, drug-likeness, BOILED-Egg & artifact rules.

    Args:
        mol_or_smiles: RDKit Mol, CuratedMolecule, or SMILES string.
        is_covalent_intended: Set True for intentional covalent inhibitors (e.g., acrylamide
            warheads like osimertinib/afatinib) so electrophile/Brenk alerts are explicitly
            flagged as expected triage signals rather than rejections.

    Returns:
        Dictionary containing `physchem`, `bioavailability_radar`, `drug_likeness`,
        `qed`, `sa_score`, `bioavailability_score`, `esol_log_s`, `esol_solubility_class`,
        `boiled_egg`, `pains_alerts`, `brenk_alerts`, `aggregator_risk`,
        `triage_guardrail_note`, `warnings`, and `runtime_ms`.
    """
    t0 = time.perf_counter()
    mol, canonical_smiles = _resolve_mol(mol_or_smiles)

    # Core physicochemical properties (TPSA includes S & P per SwissADME / Daina & Zoete 2016)
    mw = float(Descriptors.MolWt(mol))
    exact_mw = float(Descriptors.ExactMolWt(mol))
    wlogp = float(Crippen.MolLogP(mol))
    mr = float(Crippen.MolMR(mol))
    tpsa = float(rdMolDescriptors.CalcTPSA(mol, includeSandP=True))
    lipinski_hbd = int(rdMolDescriptors.CalcNumLipinskiHBD(mol))
    lipinski_hba = int(rdMolDescriptors.CalcNumLipinskiHBA(mol))
    rdkit_hbd = int(rdMolDescriptors.CalcNumHBD(mol))
    rdkit_hba = int(rdMolDescriptors.CalcNumHBA(mol))
    rotatable_bonds = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
    fsp3 = float(rdMolDescriptors.CalcFractionCSP3(mol))
    heavy_atoms = int(mol.GetNumHeavyAtoms())
    total_atoms = int(Chem.AddHs(mol).GetNumAtoms())
    ring_count = int(rdMolDescriptors.CalcNumRings(mol))
    aromatic_rings = int(rdMolDescriptors.CalcNumAromaticRings(mol))
    carbon_count = int(sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 6))
    heteroatom_count = int(rdMolDescriptors.CalcNumHeteroatoms(mol))
    formal_charge = int(Chem.GetFormalCharge(mol))

    # ESOL aqueous solubility (Delaney 2004) + SwissADME qualitative scale
    esol_log_s, esol_class, aromatic_prop = compute_esol(
        mol, wlogp=wlogp, mw=mw, rotb=rotatable_bonds
    )

    # SwissADME Bioavailability Radar optimal zone (wiki/daina-2017-swissadme.md)
    radar_axes: Dict[str, Dict[str, Any]] = {
        "mw": {
            "value": round(mw, 2),
            "min": 150.0,
            "max": 500.0,
            "in_range": bool(150.0 <= mw <= 500.0),
        },
        "tpsa": {
            "value": round(tpsa, 2),
            "min": 20.0,
            "max": 130.0,
            "in_range": bool(20.0 <= tpsa <= 130.0),
        },
        "wlogp": {
            "value": round(wlogp, 3),
            "min": -0.7,
            "max": 5.0,
            "in_range": bool(-0.7 <= wlogp <= 5.0),
        },
        "esol_log_s": {
            "value": round(esol_log_s, 3),
            "min": -6.0,
            "max": 6.0,
            "abs_max": 6.0,
            "in_range": bool(abs(esol_log_s) <= 6.0),
        },
        "fsp3": {
            "value": round(fsp3, 3),
            "min": 0.25,
            "max": 1.0,
            "in_range": bool(fsp3 >= 0.25),
        },
        "rotatable_bonds": {
            "value": rotatable_bonds,
            "min": 0,
            "max": 9,
            "in_range": bool(rotatable_bonds <= 9),
        },
    }
    out_of_range_axes = [k for k, v in radar_axes.items() if not v["in_range"]]
    bioavailability_radar: Dict[str, Any] = {
        **radar_axes,
        "all_in_range": len(out_of_range_axes) == 0,
        "violations_count": len(out_of_range_axes),
        "out_of_range_axes": out_of_range_axes,
    }

    # --- Drug-likeness rules ---
    # 1. Lipinski Rule of 5 (Lipinski et al. 1997/2001; SwissADME MLOGP <= 4.15 note)
    lipinski_violated: List[str] = []
    if mw > 500.0:
        lipinski_violated.append(f"MW={mw:.1f} > 500")
    if wlogp > 5.0:
        lipinski_violated.append(f"WLOGP={wlogp:.2f} > 5.0")
    if lipinski_hbd > 5:
        lipinski_violated.append(f"HBD={lipinski_hbd} > 5")
    if lipinski_hba > 10:
        lipinski_violated.append(f"HBA={lipinski_hba} > 10")
    lipinski_violations = len(lipinski_violated)
    lipinski_rule: Dict[str, Any] = {
        "passed": lipinski_violations <= 1,
        "violations": lipinski_violations,
        "violated_criteria": lipinski_violated,
        "thresholds": {
            "mw_max": 500.0,
            "logp_max": 5.0,
            "swissadme_mlogp_max": 4.15,
            "hbd_max": 5,
            "hba_max": 10,
            "max_allowed_violations": 1,
        },
        "reference": "Lipinski et al. (1997/2001); SwissADME uses MLOGP <= 4.15 (wiki/daina-2017-swissadme.md).",
    }

    # 2. Veber (2002)
    veber_violated: List[str] = []
    if rotatable_bonds > 10:
        veber_violated.append(f"RotB={rotatable_bonds} > 10")
    if tpsa > 140.0:
        veber_violated.append(f"TPSA={tpsa:.1f} > 140")
    veber_rule: Dict[str, Any] = {
        "passed": len(veber_violated) == 0,
        "violations": len(veber_violated),
        "violated_criteria": veber_violated,
        "thresholds": {"rotatable_bonds_max": 10, "tpsa_max": 140.0},
        "reference": "Veber et al. (2002), J. Med. Chem. 45:2615-2623.",
    }

    # 3. Egan (2000)
    egan_violated: List[str] = []
    if wlogp > 5.88:
        egan_violated.append(f"WLOGP={wlogp:.2f} > 5.88")
    if tpsa > 131.6:
        egan_violated.append(f"TPSA={tpsa:.1f} > 131.6")
    egan_rule: Dict[str, Any] = {
        "passed": len(egan_violated) == 0,
        "violations": len(egan_violated),
        "violated_criteria": egan_violated,
        "thresholds": {"wlogp_max": 5.88, "tpsa_max": 131.6},
        "reference": "Egan et al. (2000), J. Med. Chem. 43:3867-3877.",
    }

    # 4. Ghose (1999)
    ghose_violated: List[str] = []
    if not (160.0 <= mw <= 480.0):
        ghose_violated.append(f"MW={mw:.1f} outside [160, 480]")
    if not (-0.4 <= wlogp <= 5.6):
        ghose_violated.append(f"WLOGP={wlogp:.2f} outside [-0.4, 5.6]")
    if not (40.0 <= mr <= 130.0):
        ghose_violated.append(f"MR={mr:.1f} outside [40, 130]")
    if not (20 <= total_atoms <= 70):
        ghose_violated.append(f"total_atoms={total_atoms} outside [20, 70]")
    ghose_rule: Dict[str, Any] = {
        "passed": len(ghose_violated) == 0,
        "violations": len(ghose_violated),
        "violated_criteria": ghose_violated,
        "thresholds": {
            "mw": [160.0, 480.0],
            "wlogp": [-0.4, 5.6],
            "mr": [40.0, 130.0],
            "total_atoms": [20, 70],
        },
        "reference": "Ghose et al. (1999), J. Comb. Chem. 1:55-68.",
    }

    # 5. Muegge (2001)
    muegge_violated: List[str] = []
    if not (200.0 <= mw <= 600.0):
        muegge_violated.append(f"MW={mw:.1f} outside [200, 600]")
    if not (-2.0 <= wlogp <= 5.0):
        muegge_violated.append(f"WLOGP={wlogp:.2f} outside [-2.0, 5.0]")
    if tpsa > 150.0:
        muegge_violated.append(f"TPSA={tpsa:.1f} > 150")
    if ring_count > 7:
        muegge_violated.append(f"rings={ring_count} > 7")
    if carbon_count <= 4:
        muegge_violated.append(f"carbons={carbon_count} <= 4")
    if heteroatom_count <= 1:
        muegge_violated.append(f"heteroatoms={heteroatom_count} <= 1")
    if rotatable_bonds > 15:
        muegge_violated.append(f"RotB={rotatable_bonds} > 15")
    if lipinski_hba > 10:
        muegge_violated.append(f"HBA={lipinski_hba} > 10")
    if lipinski_hbd > 5:
        muegge_violated.append(f"HBD={lipinski_hbd} > 5")
    muegge_rule: Dict[str, Any] = {
        "passed": len(muegge_violated) == 0,
        "violations": len(muegge_violated),
        "violated_criteria": muegge_violated,
        "thresholds": {
            "mw": [200.0, 600.0],
            "logp": [-2.0, 5.0],
            "tpsa_max": 150.0,
            "rings_max": 7,
            "carbons_gt": 4,
            "heteroatoms_gt": 1,
            "rotatable_bonds_max": 15,
            "hba_max": 10,
            "hbd_max": 5,
        },
        "reference": "Muegge et al. (2001), J. Med. Chem. 44:1841-1846.",
    }

    # 6. QED, Ertl SA Score, Abbott Bioavailability Score
    qed_score = float(QED.qed(mol))
    sa_score, sa_backend = compute_sa_score(mol)
    bioavail_score, bioavail_class, is_anionic = compute_abbott_bioavailability_score(
        mol, tpsa=tpsa, lipinski_violations=lipinski_violations
    )

    qed_note = (
        "QED alone has AUROC 0.581 (p = 0.1069) for separating FDA-approved drugs from "
        "clinical trials failed for toxicity; do NOT use QED or Lipinski alone as a clinical "
        "safety filter (Gayvert et al. 2016; wiki/clinical-toxicity-clintox-and-sider.md)."
    )

    # 7. BOILED-Egg
    boiled_egg = evaluate_boiled_egg(wlogp=wlogp, tpsa=tpsa)

    # 8. Screening artifacts (PAINS, Brenk, Colloidal Aggregator) + covalent guardrail
    (
        pains_alerts,
        brenk_alerts,
        aggregator_risk,
        kinase_scaffold_detected,
        triage_guardrail_note,
        warnings_list,
    ) = _evaluate_screening_artifacts(
        mol=mol,
        mw=mw,
        wlogp=wlogp,
        tpsa=tpsa,
        is_covalent_intended=is_covalent_intended,
    )

    physchem: Dict[str, Any] = {
        "mw": round(mw, 3),
        "exact_mw": round(exact_mw, 4),
        "wlogp": round(wlogp, 4),
        "tpsa": round(tpsa, 3),
        "molar_refractivity": round(mr, 3),
        "hbd": lipinski_hbd,
        "hba": lipinski_hba,
        "rdkit_hbd": rdkit_hbd,
        "rdkit_hba": rdkit_hba,
        "rotatable_bonds": rotatable_bonds,
        "fsp3": round(fsp3, 4),
        "heavy_atoms": heavy_atoms,
        "total_atoms": total_atoms,
        "ring_count": ring_count,
        "aromatic_rings": aromatic_rings,
        "carbon_count": carbon_count,
        "heteroatom_count": heteroatom_count,
        "formal_charge": formal_charge,
        "aromatic_proportion": round(aromatic_prop, 4),
        "esol_log_s": round(esol_log_s, 4),
        "esol_solubility_class": esol_class,
        "bioavailability_radar": bioavailability_radar,
    }

    drug_likeness: Dict[str, Any] = {
        "lipinski": lipinski_rule,
        "veber": veber_rule,
        "egan": egan_rule,
        "ghose": ghose_rule,
        "muegge": muegge_rule,
        "qed": round(qed_score, 4),
        "qed_clinical_toxicity_note": qed_note,
        "sa_score": round(sa_score, 3),
        "sa_score_backend": sa_backend,
        "bioavailability_score": bioavail_score,
        "bioavailability_score_class": bioavail_class,
        "abbott_anionic_at_ph7": is_anionic,
    }

    elapsed_ms = (time.perf_counter() - t0) * 1000.0

    return {
        "smiles": canonical_smiles,
        "physchem": physchem,
        "bioavailability_radar": bioavailability_radar,
        "drug_likeness": drug_likeness,
        "qed": round(qed_score, 4),
        "sa_score": round(sa_score, 3),
        "bioavailability_score": bioavail_score,
        "esol_log_s": round(esol_log_s, 4),
        "esol_solubility_class": esol_class,
        "boiled_egg": boiled_egg,
        "pains_alerts": pains_alerts,
        "brenk_alerts": brenk_alerts,
        "aggregator_risk": aggregator_risk,
        "is_covalent_intended": bool(is_covalent_intended),
        "kinase_drug_scaffold_detected": kinase_scaffold_detected,
        "triage_guardrail_note": triage_guardrail_note,
        "warnings": warnings_list,
        "runtime_ms": round(elapsed_ms, 3),
    }


__all__ = [
    "compute_abbott_bioavailability_score",
    "compute_esol",
    "compute_sa_score",
    "evaluate_boiled_egg",
    "evaluate_tier1_admet",
]
