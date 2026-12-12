"""Transparent, wiki-cited SMARTS toxicophore rule engine and 3D planarity descriptors.

Implements:
1. Mutagenic toxicophores (Kazius et al., 2005) with the mandatory ortho-steric
   detoxification exception for nitroaromatics (bulky ortho substituents twist the
   nitro group out of the aromatic plane and abolish bioactivation) and fused
   polycyclic aromatic (3+ fused aromatic rings) DNA intercalation detection.
2. DILI reactive-metabolite, oxidative-stress (Nrf2/ARE AOP 220), and mitochondrial
   uncoupler / cationic-amphiphile (AOP 273) structural alerts.
3. Fast ETKDGv3 3D planarity descriptors (Plane of Best Fit / PBF and
   SpherocityIndex) aligned with DNA intercalation frameshift SAR (KE 1635 / KE 1194).
4. Shared internal helpers for molecule resolution and cached joblib model loading
   across the toxicity package.

Wiki Traceability:
- wiki/mutagenicity-ames-and-toxicophores.md
- wiki/dili-hepatotoxicity.md
- wiki/adverse-outcome-pathways-aop.md
- wiki/chemical-screening-artifacts.md
"""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple, Union

import joblib
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors

from qsar.curation import curate_smiles
from safety.schemas import CuratedMolecule, DualAxisADResult

logger = logging.getLogger(__name__)

# Precomputed 8-bit popcount lookup table for fast exact packed-bit Tanimoto.
_POPCOUNT_LUT = np.array([bin(i).count("1") for i in range(256)], dtype=np.uint16)

DEFAULT_TOXICITY_MODELS_DIR: Path = (
    Path(__file__).resolve().parent.parent / "models" / "tab4" / "toxicity"
)

MolInput = Union[CuratedMolecule, Chem.Mol, str]


@dataclass(frozen=True)
class SmartsAlertRule:
    """Single compiled SMARTS structural alert rule with mechanistic metadata."""

    alert_id: str
    name: str
    smarts: str
    category: str
    mechanisms: Tuple[str, ...]
    aop_ke: str
    description: str
    source: str


# ---------------------------------------------------------------------------
# Compiled SMARTS Rule Catalogs
# ---------------------------------------------------------------------------

# Nitroaromatic SMARTS matching both charge-separated ([c][N+](=O)[O-]) and
# neutral pentavalent ([c]N(=O)=O) forms; atom 0 = ipso aromatic C, atom 1 = N.
_NITROAROMATIC_SMARTS = "[c][$([N+](=O)[O-]),$(N(=O)=O)]"
_NITROAROMATIC_PAT = Chem.MolFromSmarts(_NITROAROMATIC_SMARTS)

# Standard mutagenic toxicophores (Kazius et al., 2005; wiki/mutagenicity-ames-and-toxicophores.md).
# Note: Nitroaromatics and 3+ fused polycyclic aromatics are handled with specialized
# geometric/topological rules below.
MUTAGENIC_ALERT_RULES: Tuple[SmartsAlertRule, ...] = (
    SmartsAlertRule(
        alert_id="MUT_AROM_AMINE_PRIMARY",
        name="Primary Aromatic Amine / Aniline",
        smarts="[c][NH2]",
        category="mutagenicity",
        mechanisms=("dna_reactive_bioactivation",),
        aop_ke="KE 97 (DNA alkylation/adducts) -> KE 185 (Increase, Mutations)",
        description=(
            "Primary aromatic amines/anilines undergo CYP/N-acetyltransferase bioactivation "
            "to electrophilic hydroxylamines and nitrenium ions forming covalent DNA adducts."
        ),
        source="Kazius et al. (2005); wiki/mutagenicity-ames-and-toxicophores.md",
    ),
    SmartsAlertRule(
        alert_id="MUT_AROM_HYDROXYLAMINE",
        name="Aromatic Hydroxylamine / N-O Ester",
        smarts="[c][NX3;H1,H0][OX2]",
        category="mutagenicity",
        mechanisms=("dna_reactive_bioactivation",),
        aop_ke="KE 97 (DNA alkylation/adducts) -> KE 185 (Increase, Mutations)",
        description=(
            "Aromatic hydroxylamines and N-O esters are proximate electrophilic mutagens "
            "generating reactive aryl nitrenium ions."
        ),
        source="Kazius et al. (2005); wiki/mutagenicity-ames-and-toxicophores.md",
    ),
    SmartsAlertRule(
        alert_id="MUT_AROM_ALKYLAMINE",
        name="N-Alkyl Aromatic Amine",
        smarts="[c][NX3;H1,H0;!$(NC=O);!$(NS(=O)=O);!$(N[c])]([CX4;!$(C=O)])",
        category="mutagenicity",
        mechanisms=("dna_reactive_bioactivation",),
        aop_ke="KE 97 (DNA alkylation/adducts) -> KE 185 (Increase, Mutations)",
        description=(
            "Aliphatic N-substituted anilines can undergo oxidative N-dealkylation and "
            "N-hydroxylation to mutagenic nitrenium intermediates."
        ),
        source="Kazius et al. (2005); wiki/mutagenicity-ames-and-toxicophores.md",
    ),
    SmartsAlertRule(
        alert_id="MUT_EPOXIDE",
        name="Epoxide (Oxirane)",
        smarts="[OX2r3]1[#6r3][#6r3]1",
        category="mutagenicity",
        mechanisms=("direct_electrophile",),
        aop_ke="KE 97 (DNA alkylation/adducts) -> KE 185 (Increase, Mutations)",
        description=(
            "Strained 3-membered oxirane ring directly alkylates nucleophilic DNA bases "
            "(primarily N7-guanine)."
        ),
        source="Kazius et al. (2005); wiki/mutagenicity-ames-and-toxicophores.md",
    ),
    SmartsAlertRule(
        alert_id="MUT_AZIRIDINE",
        name="Aziridine",
        smarts="[NX3r3]1[#6r3][#6r3]1",
        category="mutagenicity",
        mechanisms=("direct_electrophile",),
        aop_ke="KE 97 (DNA alkylation/adducts) -> KE 185 (Increase, Mutations)",
        description=(
            "Strained 3-membered aziridine ring acts as a direct-acting DNA alkylating agent."
        ),
        source="Kazius et al. (2005); wiki/mutagenicity-ames-and-toxicophores.md",
    ),
    SmartsAlertRule(
        alert_id="MUT_MUSTARD",
        name="Nitrogen / Sulfur Mustard",
        smarts="[NX3,SX2]CC[Cl,Br,I]",
        category="mutagenicity",
        mechanisms=("direct_electrophile",),
        aop_ke="KE 97 (DNA alkylation/adducts) -> KE 185 (Increase, Mutations)",
        description=(
            "Beta-haloethyl amine/thioether forms reactive aziridinium/episulfonium ions "
            "that covalently alkylate and crosslink DNA."
        ),
        source="Kazius et al. (2005); wiki/mutagenicity-ames-and-toxicophores.md",
    ),
    SmartsAlertRule(
        alert_id="MUT_ALKYL_HALIDE",
        name="Aliphatic Alkyl Halide",
        smarts="[CX4;H2,H3][Cl,Br,I]",
        category="mutagenicity",
        mechanisms=("direct_electrophile",),
        aop_ke="KE 97 (DNA alkylation/adducts) -> KE 185 (Increase, Mutations)",
        description=(
            "Unhindered primary aliphatic halide susceptible to SN2 nucleophilic attack "
            "by DNA bases."
        ),
        source="Kazius et al. (2005); wiki/mutagenicity-ames-and-toxicophores.md",
    ),
    SmartsAlertRule(
        alert_id="MUT_ALKYL_SULFONATE",
        name="Alkyl Sulfonate / Sulfate Ester",
        smarts="[CX4]OS(=O)(=O)[#6,O]",
        category="mutagenicity",
        mechanisms=("direct_electrophile",),
        aop_ke="KE 97 (DNA alkylation/adducts) -> KE 185 (Increase, Mutations)",
        description=(
            "Alkyl sulfonates and sulfate esters (e.g., mesylates, tosylates) are potent "
            "SN2 DNA alkylating mutagens."
        ),
        source="Kazius et al. (2005); wiki/mutagenicity-ames-and-toxicophores.md",
    ),
    SmartsAlertRule(
        alert_id="MUT_MICHAEL_ACCEPTOR",
        name="Michael Acceptor (Alpha,Beta-Unsaturated Carbonyl/Nitrile/Sulfone)",
        smarts="[CH2,CH1;!a]=[C;!a]-[$([CX3]=O),$([CX2]#N),$([SX4](=O)(=O))]",
        category="mutagenicity",
        mechanisms=("direct_electrophile",),
        aop_ke="KE 97 (DNA alkylation/adducts) -> KE 185 (Increase, Mutations)",
        description=(
            "Conjugated electrophilic alkene capable of Michael addition with cellular "
            "nucleophiles and DNA exocyclic amines."
        ),
        source="Kazius et al. (2005); wiki/mutagenicity-ames-and-toxicophores.md",
    ),
    SmartsAlertRule(
        alert_id="MUT_NITROSAMINE",
        name="N-Nitrosamine / N-Nitrosamide",
        smarts="[NX3][NX2]=O",
        category="mutagenicity",
        mechanisms=("dna_reactive_bioactivation",),
        aop_ke="KE 97 (DNA alkylation/adducts) -> KE 185 (Increase, Mutations)",
        description=(
            "N-nitroso compounds (ICH M7 cohort of concern) undergo alpha-hydroxylation "
            "to potent DNA-alkylating diazonium ions."
        ),
        source="Kazius et al. (2005); wiki/mutagenicity-ames-and-toxicophores.md",
    ),
    SmartsAlertRule(
        alert_id="MUT_AZIDE",
        name="Organic Azide",
        smarts="[#6][$([NX2]=[NX2+]=[NX1-]),$([NX2-][NX2+]#[NX1]),$([NX2]=[NX2]=[NX1])]",
        category="mutagenicity",
        mechanisms=("dna_reactive_bioactivation",),
        aop_ke="KE 97 (DNA alkylation/adducts) -> KE 185 (Increase, Mutations)",
        description=(
            "Organic azides can form mutagenic nitrene or azidoalanine-like intermediates."
        ),
        source="Kazius et al. (2005); wiki/mutagenicity-ames-and-toxicophores.md",
    ),
    SmartsAlertRule(
        alert_id="MUT_HYDRAZINE",
        name="Aliphatic / Aromatic Hydrazine or Hydrazide",
        smarts="[#7;X3;!a]-[#7;X3;!a]",
        category="mutagenicity",
        mechanisms=("dna_reactive_bioactivation", "oxidative_stress"),
        aop_ke="KE 97 (DNA alkylation) & KE 1634 (Oxidative stress) -> KE 185",
        description=(
            "Hydrazines and hydrazides undergo oxidative activation to carbon-centered "
            "free radicals and diazonium species causing base-pair substitutions."
        ),
        source="Kazius et al. (2005); wiki/mutagenicity-ames-and-toxicophores.md",
    ),
    SmartsAlertRule(
        alert_id="MUT_AROM_AZO",
        name="Aromatic Azo Compound",
        smarts="[c][NX2]=[NX2][c]",
        category="mutagenicity",
        mechanisms=("dna_reactive_bioactivation",),
        aop_ke="KE 97 (DNA alkylation/adducts) -> KE 185 (Increase, Mutations)",
        description=(
            "Aromatic azo linkages undergo azoreductase cleavage to mutagenic aromatic amines."
        ),
        source="Kazius et al. (2005); wiki/mutagenicity-ames-and-toxicophores.md",
    ),
    SmartsAlertRule(
        alert_id="MUT_TRIAZENE",
        name="Triazenyl Group",
        smarts="[#7;X3]-[#7;X2]=[#7;X2]",
        category="mutagenicity",
        mechanisms=("dna_reactive_bioactivation",),
        aop_ke="KE 97 (DNA alkylation/adducts) -> KE 185 (Increase, Mutations)",
        description=(
            "Triazenes decompose or metabolize into reactive alkylating diazonium intermediates."
        ),
        source="Kazius et al. (2005); wiki/mutagenicity-ames-and-toxicophores.md",
    ),
)

# DILI reactive-metabolite & oxidative-stress SMARTS rules (wiki/dili-hepatotoxicity.md).
DILI_ALERT_RULES: Tuple[SmartsAlertRule, ...] = (
    SmartsAlertRule(
        alert_id="DILI_FURAN",
        name="Furan Ring (Reactive Metabolite Precursor)",
        smarts="o1cccc1",
        category="dili",
        mechanisms=("reactive_metabolite",),
        aop_ke="Reactive Metabolite (RM) covalent hepatic protein modification",
        description=(
            "Furan rings undergo CYP-mediated ring opening to electrophilic "
            "cis-2-butene-1,4-dial reactive metabolites."
        ),
        source="wiki/dili-hepatotoxicity.md",
    ),
    SmartsAlertRule(
        alert_id="DILI_THIOPHENE",
        name="Thiophene Ring (Reactive Metabolite Precursor)",
        smarts="s1cccc1",
        category="dili",
        mechanisms=("reactive_metabolite",),
        aop_ke="Reactive Metabolite (RM) covalent hepatic protein modification",
        description=(
            "Thiophenes undergo CYP S-oxidation or epoxidation to electrophilic "
            "thiophene-S-oxides / epoxides that deplete hepatic GSH."
        ),
        source="wiki/dili-hepatotoxicity.md",
    ),
    SmartsAlertRule(
        alert_id="DILI_ANILINE",
        name="Aniline / Primary Aromatic Amine",
        smarts="[c][NH2]",
        category="dili",
        mechanisms=("reactive_metabolite", "oxidative_stress_aop220"),
        aop_ke="RM bioactivation & AOP 220 (Oxidative stress / Nrf2-ARE)",
        description=(
            "Anilines bioactivate to reactive nitroso/quinoneimine intermediates linked "
            "to idiosyncratic and covalent hepatotoxicity."
        ),
        source="wiki/dili-hepatotoxicity.md",
    ),
    SmartsAlertRule(
        alert_id="DILI_PARA_QUINONE",
        name="Para-Quinone (Redox-Cycling Electrophile)",
        smarts="O=C1C=CC(=O)C=C1",
        category="dili",
        mechanisms=("reactive_metabolite", "oxidative_stress_aop220"),
        aop_ke="AOP 220 (ROS generation, GSH depletion, Nrf2/ARE activation)",
        description=(
            "Para-quinones undergo redox cycling generating ROS and direct thiol "
            "arylation in hepatocytes."
        ),
        source="wiki/dili-hepatotoxicity.md",
    ),
    SmartsAlertRule(
        alert_id="DILI_ORTHO_QUINONE",
        name="Ortho-Quinone (Redox-Cycling Electrophile)",
        smarts="O=C1C(=O)C=CC=C1",
        category="dili",
        mechanisms=("reactive_metabolite", "oxidative_stress_aop220"),
        aop_ke="AOP 220 (ROS generation, GSH depletion, Nrf2/ARE activation)",
        description=(
            "Ortho-quinones are strong electrophiles and redox-cycling ROS generators."
        ),
        source="wiki/dili-hepatotoxicity.md",
    ),
    SmartsAlertRule(
        alert_id="DILI_CATECHOL",
        name="Catechol (Ortho-Quinone Precursor)",
        smarts="c1ccc(O)c(O)c1",
        category="dili",
        mechanisms=("reactive_metabolite", "oxidative_stress_aop220"),
        aop_ke="AOP 220 (Oxidative stress / Nrf2-ARE activation)",
        description=(
            "Catechols oxidize to electrophilic ortho-quinones causing GSH depletion "
            "and oxidative stress."
        ),
        source="wiki/dili-hepatotoxicity.md",
    ),
    SmartsAlertRule(
        alert_id="DILI_HYDROQUINONE",
        name="Hydroquinone (Para-Quinone Precursor)",
        smarts="c1cc(O)ccc1O",
        category="dili",
        mechanisms=("reactive_metabolite", "oxidative_stress_aop220"),
        aop_ke="AOP 220 (Oxidative stress / Nrf2-ARE activation)",
        description=(
            "Hydroquinones oxidize to reactive para-quinones driving Nrf2/ARE oxidative stress."
        ),
        source="wiki/dili-hepatotoxicity.md",
    ),
    SmartsAlertRule(
        alert_id="DILI_HYDRAZINE",
        name="Hydrazine / Hydrazide",
        smarts="[#7;X3;!a]-[#7;X3;!a]",
        category="dili",
        mechanisms=("reactive_metabolite", "oxidative_stress_aop220"),
        aop_ke="AOP 220 (CYP2E1 bioactivation, ROS & hepatic necrosis)",
        description=(
            "Hydrazines/hydrazides (e.g., isoniazid class) undergo CYP2E1 free-radical "
            "bioactivation causing hepatocellular injury."
        ),
        source="wiki/dili-hepatotoxicity.md",
    ),
    SmartsAlertRule(
        alert_id="DILI_ACYL_HALIDE",
        name="Acyl Halide",
        smarts="[CX3](=O)[Cl,Br,I]",
        category="dili",
        mechanisms=("reactive_metabolite",),
        aop_ke="Direct covalent acylation of hepatic proteins/GSH",
        description="Acyl halides directly acylate cellular nucleophiles and proteins.",
        source="wiki/dili-hepatotoxicity.md",
    ),
    SmartsAlertRule(
        alert_id="DILI_EPOXIDE_AZIRIDINE",
        name="Epoxide / Aziridine",
        smarts="[OX2r3,NX3r3]1[#6r3][#6r3]1",
        category="dili",
        mechanisms=("reactive_metabolite",),
        aop_ke="Direct covalent alkylation of hepatic macromolecules",
        description=(
            "Strained 3-membered oxiranes/aziridines covalently modify hepatic proteins "
            "and deplete glutathione."
        ),
        source="wiki/dili-hepatotoxicity.md",
    ),
    SmartsAlertRule(
        alert_id="DILI_MICHAEL_ACCEPTOR",
        name="Michael Acceptor (Thiol-Reactive Electrophile)",
        smarts="[CH2,CH1;!a]=[C;!a]-[$([CX3]=O),$([CX2]#N),$([SX4](=O)(=O))]",
        category="dili",
        mechanisms=("reactive_metabolite", "oxidative_stress_aop220"),
        aop_ke="AOP 220 (Keap1/Nrf2 activation & GSH depletion)",
        description=(
            "Alpha,beta-unsaturated electrophiles react with hepatic glutathione and "
            "Keap1 cysteines, activating Nrf2/ARE oxidative stress."
        ),
        source="wiki/dili-hepatotoxicity.md",
    ),
    SmartsAlertRule(
        alert_id="DILI_NITROAROMATIC",
        name="Nitroaromatic Group",
        smarts=_NITROAROMATIC_SMARTS,
        category="dili",
        mechanisms=("reactive_metabolite", "oxidative_stress_aop220", "mitochondrial_aop273"),
        aop_ke="AOP 220 (Nitroreduction ROS) & AOP 273 (Mitochondrial dysfunction)",
        description=(
            "Nitroaromatics undergo hepatic nitroreduction producing nitroso/hydroxylamine "
            "reactive intermediates, ROS, and mitochondrial toxicity (e.g., tolcapone/flutamide)."
        ),
        source="wiki/dili-hepatotoxicity.md",
    ),
)

_COMPILED_MUTAGENIC: List[Tuple[SmartsAlertRule, Chem.Mol]] = [
    (rule, Chem.MolFromSmarts(rule.smarts))
    for rule in MUTAGENIC_ALERT_RULES
    if Chem.MolFromSmarts(rule.smarts) is not None
]

_COMPILED_DILI: List[Tuple[SmartsAlertRule, Chem.Mol]] = [
    (rule, Chem.MolFromSmarts(rule.smarts))
    for rule in DILI_ALERT_RULES
    if Chem.MolFromSmarts(rule.smarts) is not None
]

# Helper SMARTS for mitochondrial uncoupler / cationic amphiphile screening (AOP 273).
_BASIC_ALIPHATIC_AMINE_PAT = Chem.MolFromSmarts(
    "[NX3;H2,H1,H0;!a;!$(NC=O);!$(NS(=O)=O);!$(N=*);!$(N[c])]"
)
_QUATERNARY_CATION_PAT = Chem.MolFromSmarts("[#7+;!$([N+](=O)[O-])]")
_PHENOLIC_UNCOUPLER_PAT = Chem.MolFromSmarts(
    "[c]([OH]):[c]([$([N+](=O)[O-]),$(N(=O)=O),Cl,Br,I])"
)
_PARA_NITRO_HALO_PHENOL_PAT = Chem.MolFromSmarts(
    "c1([OH])ccc([$([N+](=O)[O-]),$(N(=O)=O),Cl,Br,I])cc1"
)


# ---------------------------------------------------------------------------
# Shared Internal Helpers (Molecule Resolution, Cached Model Loading, AD)
# ---------------------------------------------------------------------------


def resolve_curated_and_mol(
    curated_or_smiles: MolInput,
    allow_raw_fallback: bool = False,
) -> Tuple[CuratedMolecule, Optional[Chem.Mol], List[str]]:
    """Resolve a CuratedMolecule, RDKit Mol, or raw SMILES into (CuratedMolecule, Mol, warnings).

    Enforces ChEMBL structure standardization (qsar.curation.curate_smiles) for raw SMILES
    inputs per AGENTS.md.
    """
    extra_warnings: List[str] = []

    if isinstance(curated_or_smiles, CuratedMolecule):
        curated = curated_or_smiles
        mol: Optional[Chem.Mol] = None
        if curated.standardized_smiles:
            mol = Chem.MolFromSmiles(curated.standardized_smiles)
        if mol is None and curated.v2000_molblock:
            mol = Chem.MolFromMolBlock(curated.v2000_molblock)
        if mol is None and allow_raw_fallback and curated.raw_smiles:
            mol = Chem.MolFromSmiles(curated.raw_smiles)
        if curated.warnings:
            extra_warnings.extend(str(w) for w in curated.warnings)
        if curated.exclude_flag and curated.exclude_reason:
            extra_warnings.append(f"Curation exclusion flag: {curated.exclude_reason}")
        return curated, mol, extra_warnings

    if isinstance(curated_or_smiles, Chem.Mol):
        smi = Chem.MolToSmiles(curated_or_smiles, isomericSmiles=True)
        curated = CuratedMolecule(
            raw_smiles=smi,
            standardized_smiles=smi,
            is_valid=True,
        )
        return curated, curated_or_smiles, extra_warnings

    if isinstance(curated_or_smiles, str):
        raw_smi = curated_or_smiles.strip()
        curated = curate_smiles(raw_smi)
        mol = None
        if curated.standardized_smiles:
            mol = Chem.MolFromSmiles(curated.standardized_smiles)
        if mol is None and curated.v2000_molblock:
            mol = Chem.MolFromMolBlock(curated.v2000_molblock)
        if mol is None and allow_raw_fallback and raw_smi:
            mol = Chem.MolFromSmiles(raw_smi)
        if curated.warnings:
            extra_warnings.extend(str(w) for w in curated.warnings)
        if curated.exclude_flag and curated.exclude_reason:
            extra_warnings.append(f"Curation exclusion flag: {curated.exclude_reason}")
        return curated, mol, extra_warnings

    raise TypeError(
        f"Expected CuratedMolecule, RDKit Mol, or SMILES str; got {type(curated_or_smiles)!r}"
    )


def _resolve_models_dir(models_dir: Optional[Union[str, Path]]) -> str:
    """Normalize models_dir to an absolute string key suitable for lru_cache."""
    base = Path(models_dir) if models_dir is not None else DEFAULT_TOXICITY_MODELS_DIR
    return str(base.resolve())


@lru_cache(maxsize=32)
def load_toxicity_bundle(
    filename: str,
    models_dir_resolved: str,
) -> Optional[Dict[str, Any]]:
    """Lazily load and cache a serialized .joblib toxicity bundle.

    Returns None gracefully if the artifact file does not exist or fails to load.
    """
    path = Path(models_dir_resolved) / filename
    if not path.is_file():
        return None
    try:
        bundle = joblib.load(path)
        if isinstance(bundle, dict):
            return bundle
        logger.warning("Unexpected non-dict artifact at %s", path)
        return None
    except Exception as exc:  # pragma: no cover - defensive I/O guard
        logger.warning("Failed to load toxicity bundle %s: %s", path, exc)
        return None


def clear_shared_bundle_cache() -> None:
    """Clear the shared lru_cache for all toxicity .joblib artifacts."""
    load_toxicity_bundle.cache_clear()


def featurize_for_bundle(
    mol: Chem.Mol,
    bundle: Dict[str, Any],
    cached_raw: Optional[Dict[Tuple[int, int, Tuple[str, ...]], Tuple[np.ndarray, np.ndarray]]] = None,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute (X_2d, morgan_bits_1d, physchem_raw_1d) matching bundle['feature_config'].

    Supports an optional per-call raw descriptor cache so multi-assay bundles (such as
    the 12-assay Tox21 suite) compute RDKit descriptors and Morgan fingerprints once.
    """
    from qsar.features import (
        DESCRIPTOR_NAMES,
        compute_morgan_fp,
        compute_rdkit_2d_descriptors,
        featurize_molecule,
    )

    fcfg = bundle.get("feature_config") or {}
    radius = int(fcfg.get("morgan_radius", 2))
    nbits = int(fcfg.get("morgan_nbits", 2048))
    desc_names = fcfg.get("descriptor_names")
    selected_idx = fcfg.get("selected_descriptor_indices")
    desc_scaler = fcfg.get("desc_scaler")
    desc_medians = fcfg.get("desc_medians")

    if cached_raw is None:
        X_1d, morgan_bits, physchem_raw = featurize_molecule(
            mol,
            radius=radius,
            nbits=nbits,
            descriptor_names=desc_names,
            desc_scaler=desc_scaler,
            desc_medians=desc_medians,
            selected_descriptor_indices=selected_idx,
        )
        return X_1d.reshape(1, -1), morgan_bits, physchem_raw

    names_key = tuple(desc_names) if desc_names is not None else tuple(DESCRIPTOR_NAMES)
    cache_key = (radius, nbits, names_key)
    if cache_key not in cached_raw:
        morgan_bits = compute_morgan_fp(mol, radius=radius, nbits=nbits)
        physchem_raw = compute_rdkit_2d_descriptors(mol, descriptor_names=list(names_key))
        cached_raw[cache_key] = (morgan_bits, physchem_raw)
    else:
        morgan_bits, physchem_raw = cached_raw[cache_key]

    desc_vec = np.asarray(physchem_raw, dtype=np.float32).copy()
    if selected_idx is not None:
        idx_arr = np.asarray(selected_idx, dtype=int)
        if desc_medians is not None:
            med_arr = np.asarray(desc_medians, dtype=np.float32)
            if med_arr.shape[0] == desc_vec.shape[0]:
                nan_mask = ~np.isfinite(desc_vec)
                desc_vec[nan_mask] = med_arr[nan_mask]
                desc_vec = desc_vec[idx_arr]
            else:
                desc_vec = desc_vec[idx_arr]
                nan_mask = ~np.isfinite(desc_vec)
                if med_arr.shape[0] == desc_vec.shape[0]:
                    desc_vec[nan_mask] = med_arr[nan_mask]
        else:
            desc_vec = desc_vec[idx_arr]
    elif desc_medians is not None:
        med_arr = np.asarray(desc_medians, dtype=np.float32)
        nan_mask = ~np.isfinite(desc_vec)
        if med_arr.shape[0] == desc_vec.shape[0]:
            desc_vec[nan_mask] = med_arr[nan_mask]

    desc_vec = np.where(np.isfinite(desc_vec), desc_vec, 0.0).astype(np.float32)
    if desc_scaler is not None:
        desc_vec = np.asarray(
            desc_scaler.transform(desc_vec.reshape(1, -1)), dtype=np.float32
        ).ravel()
        desc_vec = np.where(np.isfinite(desc_vec), desc_vec, 0.0).astype(np.float32)

    X_1d = np.concatenate([morgan_bits.astype(np.float32), desc_vec], axis=0)
    return X_1d.reshape(1, -1), morgan_bits, physchem_raw


def assess_ad_safely(
    bundle: Dict[str, Any],
    morgan_bits: np.ndarray,
    physchem_raw: np.ndarray,
    top_k: int = 5,
) -> Optional[DualAxisADResult]:
    """Run bundle['ad'].assess(...) while handling full vs selected descriptor dimensions."""
    ad = bundle.get("ad")
    if ad is None or not hasattr(ad, "assess"):
        return None

    fcfg = bundle.get("feature_config") or {}
    selected_idx = fcfg.get("selected_descriptor_indices")

    # Determine expected physchem vector length from the fitted DualAxisAD attributes.
    physchem_for_ad = physchem_raw
    expected_n: Optional[int] = None
    n_desc_raw = getattr(ad, "n_desc_raw_", None)
    if n_desc_raw is not None and int(n_desc_raw) > 0:
        expected_n = int(n_desc_raw)
    if expected_n is None:
        for attr in ("scaler_", "_scaler", "desc_scaler_", "physchem_scaler_"):
            scaler_obj = getattr(ad, attr, None)
            if scaler_obj is not None and hasattr(scaler_obj, "n_features_in_"):
                expected_n = int(scaler_obj.n_features_in_)
                break
    if expected_n is None:
        for attr in ("_desc_medians", "physchem_medians_", "medians_", "_medians"):
            med_obj = getattr(ad, attr, None)
            if med_obj is not None:
                expected_n = int(len(med_obj))
                break

    if (
        expected_n is not None
        and physchem_raw.shape[0] != expected_n
        and selected_idx is not None
        and len(selected_idx) == expected_n
    ):
        physchem_for_ad = physchem_raw[np.asarray(selected_idx, dtype=int)]

    try:
        return ad.assess(morgan_bits, physchem_for_ad, top_k=top_k)
    except Exception:
        if selected_idx is not None and physchem_for_ad is physchem_raw:
            try:
                return ad.assess(
                    morgan_bits,
                    physchem_raw[np.asarray(selected_idx, dtype=int)],
                    top_k=top_k,
                )
            except Exception as exc:  # pragma: no cover
                logger.warning("DualAxisAD assessment failed: %s", exc)
                return None
        return None


def vectorized_packed_tanimoto(
    query_bits_uint8: np.ndarray,
    packed_matrix: np.ndarray,
    ref_popcounts: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Compute exact Tanimoto similarity against packed uint8 bit-vectors in < 2 ms."""
    q_packed = np.packbits(np.asarray(query_bits_uint8, dtype=np.uint8))
    has_bwc = hasattr(np, "bitwise_count")
    if has_bwc:
        q_pop = int(np.bitwise_count(q_packed).sum())
        ref_pop = (
            np.bitwise_count(packed_matrix).sum(axis=1, dtype=np.int32)
            if ref_popcounts is None
            else np.asarray(ref_popcounts, dtype=np.int32)
        )
        inter = np.bitwise_count(np.bitwise_and(packed_matrix, q_packed)).sum(
            axis=1, dtype=np.int32
        )
    else:
        q_pop = int(_POPCOUNT_LUT[q_packed].sum())
        ref_pop = (
            _POPCOUNT_LUT[packed_matrix].sum(axis=1, dtype=np.int32)
            if ref_popcounts is None
            else np.asarray(ref_popcounts, dtype=np.int32)
        )
        inter = _POPCOUNT_LUT[np.bitwise_and(packed_matrix, q_packed)].sum(
            axis=1, dtype=np.int32
        )
    denom = q_pop + ref_pop - inter
    return np.where(denom > 0, inter / np.maximum(denom, 1), 0.0).astype(np.float64)


# ---------------------------------------------------------------------------
# Nitroaromatic Ortho-Steric Detoxification Exception (Kazius 2005 / Wiki)
# ---------------------------------------------------------------------------


def _count_branch_heavy_atoms(
    mol: Chem.Mol,
    start_idx: int,
    blocked_idx: int,
    ring_atoms: Set[int],
    max_depth: int = 4,
) -> int:
    """Count heavy atoms in an exocyclic substituent attached to an ortho ring carbon."""
    visited: Set[int] = {blocked_idx}
    queue: List[Tuple[int, int]] = [(start_idx, 0)]
    count = 0
    while queue:
        idx, depth = queue.pop(0)
        if idx in visited:
            continue
        visited.add(idx)
        atom = mol.GetAtomWithIdx(idx)
        if atom.GetAtomicNum() <= 1:
            continue
        count += 1
        if depth >= max_depth:
            continue
        for nbr in atom.GetNeighbors():
            n_idx = nbr.GetIdx()
            if n_idx not in visited and n_idx not in ring_atoms:
                queue.append((n_idx, depth + 1))
    return count


def _check_nitroaromatic_ortho_detox(
    mol: Chem.Mol,
    ipso_c_idx: int,
    nitro_n_idx: int,
) -> Tuple[bool, str]:
    """Evaluate Kazius / wiki ortho-steric detoxification exception for one nitroaromatic site.

    Per wiki/mutagenicity-ames-and-toxicophores.md:
    Introducing bulky alkyl / branched substituents ortho to a nitroaromatic group twists
    the nitro group out of the aromatic plane, abolishing bioactivation and mutagenicity.

    Returns (is_detoxified, explanation_str).
    """
    ring_info = mol.GetRingInfo()
    ipso_rings: List[Set[int]] = [
        set(ring) for ring in ring_info.AtomRings() if ipso_c_idx in ring
    ]
    ipso_ring_atoms: Set[int] = set().union(*ipso_rings) if ipso_rings else {ipso_c_idx}

    ipso_atom = mol.GetAtomWithIdx(ipso_c_idx)
    ortho_atoms = [
        nbr
        for nbr in ipso_atom.GetNeighbors()
        if nbr.GetIdx() != nitro_n_idx and nbr.GetIdx() in ipso_ring_atoms
    ]

    ortho_substituent_count = 0
    bulky_ortho_details: List[str] = []

    for ortho_atom in ortho_atoms:
        ortho_idx = ortho_atom.GetIdx()
        exocyclic_nbrs = [
            nbr
            for nbr in ortho_atom.GetNeighbors()
            if nbr.GetIdx() not in ipso_ring_atoms and nbr.GetAtomicNum() > 1
        ]
        if not exocyclic_nbrs:
            continue
        ortho_substituent_count += 1

        for sub in exocyclic_nbrs:
            sub_idx = sub.GetIdx()
            # Count heavy neighbors of the substituent root atom excluding the ortho carbon.
            sub_other_heavy = sum(
                1
                for n in sub.GetNeighbors()
                if n.GetIdx() != ortho_idx and n.GetAtomicNum() > 1
            )
            branch_size = _count_branch_heavy_atoms(
                mol, sub_idx, ortho_idx, ipso_ring_atoms
            )
            # Branched alkyl (isopropyl: sub_other_heavy==2, tert-butyl: sub_other_heavy==3)
            # or bulky >=3-heavy-atom substituent (e.g., CF3, tert-butyl, aryl)
            if sub.GetAtomicNum() == 6 and not sub.GetIsAromatic() and sub_other_heavy >= 2:
                label = (
                    "tert-butyl/quaternary alkyl"
                    if sub_other_heavy >= 3
                    else "branched alkyl (iso-propyl/sec-alkyl)"
                )
                bulky_ortho_details.append(
                    f"ortho-{label} at atom {ortho_idx} ({branch_size} heavy atoms)"
                )
            elif branch_size >= 3:
                bulky_ortho_details.append(
                    f"bulky ortho substituent at atom {ortho_idx} ({branch_size} heavy atoms)"
                )

    if bulky_ortho_details:
        return (
            True,
            "Ortho-steric nitroaromatic detoxification exception triggered "
            f"(nitro N atom {nitro_n_idx} on ipso C {ipso_c_idx}): "
            + "; ".join(bulky_ortho_details)
            + " twists the nitro group out of the aromatic plane, abolishing bioactivation "
            "(wiki/mutagenicity-ames-and-toxicophores.md).",
        )

    if ortho_substituent_count >= 2:
        return (
            True,
            "Di-ortho steric nitroaromatic detoxification exception triggered "
            f"(nitro N atom {nitro_n_idx} on ipso C {ipso_c_idx}): both ortho positions "
            "carry non-hydrogen substituents, forcing out-of-plane nitro twist "
            "(wiki/mutagenicity-ames-and-toxicophores.md).",
        )

    return False, ""


# ---------------------------------------------------------------------------
# Fused Polycyclic Aromatic (3+ Rings) Intercalation Detection
# ---------------------------------------------------------------------------


def _detect_fused_polycyclic_aromatic(mol: Chem.Mol) -> Optional[Dict[str, Any]]:
    """Detect fused polycyclic aromatic ring systems with >= 3 fused aromatic rings.

    Aligned with DNA intercalation frameshift mutagenicity (KE 1635 / KE 1194) in
    wiki/mutagenicity-ames-and-toxicophores.md.
    """
    ring_info = mol.GetRingInfo()
    atom_rings = ring_info.AtomRings()
    aromatic_rings: List[Set[int]] = []
    for ring in atom_rings:
        if all(mol.GetAtomWithIdx(idx).GetIsAromatic() for idx in ring):
            aromatic_rings.append(set(ring))

    n_arom = len(aromatic_rings)
    if n_arom < 3:
        return None

    # Build fused adjacency graph (two aromatic rings sharing >= 2 atoms are fused).
    adj: Dict[int, List[int]] = {i: [] for i in range(n_arom)}
    for i in range(n_arom):
        for j in range(i + 1, n_arom):
            if len(aromatic_rings[i].intersection(aromatic_rings[j])) >= 2:
                adj[i].append(j)
                adj[j].append(i)

    visited: Set[int] = set()
    max_comp_rings: List[int] = []
    for i in range(n_arom):
        if i in visited:
            continue
        comp: List[int] = []
        stack = [i]
        while stack:
            node = stack.pop()
            if node in visited:
                continue
            visited.add(node)
            comp.append(node)
            stack.extend(adj[node])
        if len(comp) > len(max_comp_rings):
            max_comp_rings = comp

    if len(max_comp_rings) < 3:
        return None

    matched_atoms = sorted(set().union(*(aromatic_rings[i] for i in max_comp_rings)))
    return {
        "alert_id": "MUT_FUSED_PAH_INTERCALATOR",
        "name": f"Fused Polycyclic Aromatic Scaffold ({len(max_comp_rings)} Fused Aromatic Rings)",
        "smarts": "topological:fused_aromatic_rings>=3",
        "category": "mutagenicity",
        "mechanisms": ["dna_intercalation_frameshift"],
        "aop_ke": "KE 1635 (DNA strand breaks) & KE 1194 (DNA damage) -> KE 185",
        "fused_aromatic_ring_count": len(max_comp_rings),
        "matched_atoms": matched_atoms,
        "description": (
            f"Extended planar polycyclic aromatic system ({len(max_comp_rings)} fused rings) "
            "capable of DNA base-pair intercalation and frameshift mutagenesis."
        ),
        "source": "Kazius et al. (2005); wiki/mutagenicity-ames-and-toxicophores.md",
    }


# ---------------------------------------------------------------------------
# Public Toxicophore & 3D Planarity API
# ---------------------------------------------------------------------------


def screen_mutagenic_toxicophores(
    mol_or_smiles: MolInput,
) -> Dict[str, Any]:
    """Screen a molecule for Kazius (2005) mutagenic toxicophores with steric exceptions.

    Returns a dictionary containing:
    - ``alerts``: List of active mutagenic alert dicts.
    - ``steric_detoxification_exceptions``: List of ortho-steric nitroaromatic exceptions.
    - ``has_alert``: bool indicating whether >= 1 active mutagenic alert fired.
    """
    _, mol, warnings = resolve_curated_and_mol(mol_or_smiles, allow_raw_fallback=True)
    if mol is None:
        return {
            "alerts": [],
            "steric_detoxification_exceptions": [],
            "has_alert": False,
            "warnings": warnings or ["Unable to parse molecule for toxicophore screening."],
        }

    alerts: List[Dict[str, Any]] = []
    steric_exceptions: List[str] = []

    # 1. Nitroaromatic screening with mandatory ortho-steric detoxification exception.
    if _NITROAROMATIC_PAT is not None:
        nitro_matches = mol.GetSubstructMatches(_NITROAROMATIC_PAT)
        active_nitro_atoms: List[List[int]] = []
        seen_nitro_n: Set[int] = set()
        for match in nitro_matches:
            ipso_c_idx, nitro_n_idx = int(match[0]), int(match[1])
            if nitro_n_idx in seen_nitro_n:
                continue
            seen_nitro_n.add(nitro_n_idx)
            is_detox, reason = _check_nitroaromatic_ortho_detox(mol, ipso_c_idx, nitro_n_idx)
            if is_detox:
                steric_exceptions.append(reason)
            else:
                active_nitro_atoms.append(list(match))

        if active_nitro_atoms:
            alerts.append(
                {
                    "alert_id": "MUT_NITROAROMATIC",
                    "name": "Nitroaromatic Group",
                    "smarts": "[c][N+](=O)[O-]",
                    "category": "mutagenicity",
                    "mechanisms": ["dna_reactive_bioactivation"],
                    "aop_ke": "KE 97 (DNA alkylation/adducts) -> KE 185 (Increase, Mutations)",
                    "match_count": len(active_nitro_atoms),
                    "matched_atoms": sorted({a for m in active_nitro_atoms for a in m}),
                    "description": (
                        "Unhindered nitroaromatic group undergoes nitroreductase bioactivation "
                        "to electrophilic hydroxylamines/nitrenium ions forming DNA adducts."
                    ),
                    "source": "Kazius et al. (2005); wiki/mutagenicity-ames-and-toxicophores.md",
                }
            )

    # 2. Remaining SMARTS-based Kazius mutagenic alerts.
    for rule, pat in _COMPILED_MUTAGENIC:
        matches = mol.GetSubstructMatches(pat)
        if matches:
            alerts.append(
                {
                    "alert_id": rule.alert_id,
                    "name": rule.name,
                    "smarts": rule.smarts,
                    "category": rule.category,
                    "mechanisms": list(rule.mechanisms),
                    "aop_ke": rule.aop_ke,
                    "match_count": len(matches),
                    "matched_atoms": sorted({int(a) for m in matches for a in m}),
                    "description": rule.description,
                    "source": rule.source,
                }
            )

    # 3. Fused polycyclic aromatic (3+ fused aromatic rings) intercalation alert.
    pah_alert = _detect_fused_polycyclic_aromatic(mol)
    if pah_alert is not None:
        alerts.append(pah_alert)

    return {
        "alerts": alerts,
        "steric_detoxification_exceptions": steric_exceptions,
        "has_alert": len(alerts) > 0,
        "warnings": warnings,
    }


def screen_dili_alerts(mol_or_smiles: MolInput) -> Dict[str, Any]:
    """Screen a molecule for DILI reactive-metabolite, Nrf2/ARE, and mitochondrial alerts.

    Returns a dictionary containing:
    - ``all_alerts``: All matched DILI structural alerts.
    - ``reactive_metabolite_alerts``: Subset with reactive-metabolite mechanism.
    - ``oxidative_stress_alerts``: Subset linked to Nrf2/ARE oxidative stress (AOP 220).
    - ``mitochondrial_alerts``: Subset linked to mitochondrial dysfunction/uncoupling (AOP 273).
    """
    _, mol, warnings = resolve_curated_and_mol(mol_or_smiles, allow_raw_fallback=True)
    if mol is None:
        return {
            "all_alerts": [],
            "reactive_metabolite_alerts": [],
            "oxidative_stress_alerts": [],
            "mitochondrial_alerts": [],
            "warnings": warnings or ["Unable to parse molecule for DILI alert screening."],
        }

    all_alerts: List[Dict[str, Any]] = []
    for rule, pat in _COMPILED_DILI:
        matches = mol.GetSubstructMatches(pat)
        if matches:
            all_alerts.append(
                {
                    "alert_id": rule.alert_id,
                    "name": rule.name,
                    "smarts": rule.smarts,
                    "category": rule.category,
                    "mechanisms": list(rule.mechanisms),
                    "aop_ke": rule.aop_ke,
                    "match_count": len(matches),
                    "matched_atoms": sorted({int(a) for m in matches for a in m}),
                    "description": rule.description,
                    "source": rule.source,
                }
            )

    # Lipophilic basic/cationic amphiphiles & phenolic mitochondrial uncouplers (AOP 273).
    logp = float(Descriptors.MolLogP(mol))
    mw = float(Descriptors.MolWt(mol))

    phenolic_matches: List[Tuple[int, ...]] = []
    if _PHENOLIC_UNCOUPLER_PAT is not None:
        phenolic_matches.extend(mol.GetSubstructMatches(_PHENOLIC_UNCOUPLER_PAT))
    if _PARA_NITRO_HALO_PHENOL_PAT is not None:
        phenolic_matches.extend(mol.GetSubstructMatches(_PARA_NITRO_HALO_PHENOL_PAT))
    if phenolic_matches and logp >= 1.5:
        all_alerts.append(
            {
                "alert_id": "DILI_PHENOLIC_UNCOUPLER",
                "name": "Electron-Deficient Phenolic Mitochondrial Uncoupler",
                "smarts": "[c]([OH])~[c]([NO2,Cl,Br,I])",
                "category": "dili",
                "mechanisms": ["mitochondrial_aop273", "oxidative_stress_aop220"],
                "aop_ke": "AOP 273 (Protonophore uncoupling / MMP collapse)",
                "match_count": len(phenolic_matches),
                "matched_atoms": sorted({int(a) for m in phenolic_matches for a in m}),
                "description": (
                    "Acidic electron-deficient phenols (e.g., nitro/halo-phenols) shuttle "
                    "protons across the inner mitochondrial membrane, collapsing MMP."
                ),
                "source": "wiki/dili-hepatotoxicity.md",
            }
        )

    basic_matches: List[Tuple[int, ...]] = []
    if _BASIC_ALIPHATIC_AMINE_PAT is not None:
        basic_matches.extend(mol.GetSubstructMatches(_BASIC_ALIPHATIC_AMINE_PAT))
    if _QUATERNARY_CATION_PAT is not None:
        basic_matches.extend(mol.GetSubstructMatches(_QUATERNARY_CATION_PAT))

    if basic_matches and logp >= 3.5 and mw >= 250.0:
        all_alerts.append(
            {
                "alert_id": "DILI_LIPOPHILIC_CATIONIC_MITO",
                "name": "Lipophilic Basic / Cationic Mitochondrial Amphiphile",
                "smarts": "lipophilic_cationic(logP>=3.5,MW>=250)",
                "category": "dili",
                "mechanisms": ["mitochondrial_aop273"],
                "aop_ke": "AOP 273 (Mitochondrial matrix accumulation & Complex I-V inhibition)",
                "match_count": len(basic_matches),
                "matched_atoms": sorted({int(a) for m in basic_matches for a in m}),
                "description": (
                    f"Lipophilic basic/cationic amphiphile (logP={logp:.2f}, MW={mw:.1f}) "
                    "accumulates in the negatively charged mitochondrial matrix, risking "
                    "electron-transport inhibition and phospholipidosis."
                ),
                "source": "wiki/dili-hepatotoxicity.md",
            }
        )

    reactive = [a for a in all_alerts if "reactive_metabolite" in a["mechanisms"]]
    oxidative = [a for a in all_alerts if "oxidative_stress_aop220" in a["mechanisms"]]
    mito = [a for a in all_alerts if "mitochondrial_aop273" in a["mechanisms"]]

    return {
        "all_alerts": all_alerts,
        "reactive_metabolite_alerts": reactive,
        "oxidative_stress_alerts": oxidative,
        "mitochondrial_alerts": mito,
        "warnings": warnings,
    }


def compute_planarity_descriptors(
    mol_or_smiles: MolInput,
    random_seed: int = 42,
) -> Dict[str, Any]:
    """Compute 3D planarity / DNA-intercalation descriptors via fast ETKDGv3 embedding.

    Calculates RDKit ``CalcPBF`` (Plane of Best Fit; lower = flatter) and
    ``CalcSpherocityIndex`` (0 = perfectly planar, 1 = spherical) per
    wiki/mutagenicity-ames-and-toxicophores.md (KE 1635 / KE 1194).
    Falls back safely with None values if 3D conformer embedding fails.
    """
    _, mol, warnings = resolve_curated_and_mol(mol_or_smiles, allow_raw_fallback=True)
    if mol is None or mol.GetNumHeavyAtoms() < 3:
        return {
            "planarity_pbf": None,
            "spherocity_index": None,
            "is_highly_planar": False,
            "conformer_embedded": False,
            "method": "ETKDGv3",
            "warnings": warnings or ["Insufficient atoms (< 3 heavy atoms) for 3D planarity."],
        }

    try:
        mol3d = Chem.AddHs(mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = int(random_seed)
        params.useSmallRingTorsions = True
        params.maxIterations = 50
        status = AllChem.EmbedMolecule(mol3d, params)
        if status != 0:
            params.useRandomCoords = True
            status = AllChem.EmbedMolecule(mol3d, params)
        if status != 0 or mol3d.GetNumConformers() == 0:
            return {
                "planarity_pbf": None,
                "spherocity_index": None,
                "is_highly_planar": False,
                "conformer_embedded": False,
                "method": "ETKDGv3",
                "warnings": warnings + ["ETKDGv3 3D conformer embedding failed; planarity unavailable."],
            }

        mol3d_no_h = Chem.RemoveHs(mol3d)
        pbf = float(rdMolDescriptors.CalcPBF(mol3d_no_h))
        spherocity = float(rdMolDescriptors.CalcSpherocityIndex(mol3d_no_h))
        if not (math.isfinite(pbf) and math.isfinite(spherocity)):
            return {
                "planarity_pbf": None,
                "spherocity_index": None,
                "is_highly_planar": False,
                "conformer_embedded": False,
                "method": "ETKDGv3",
                "warnings": warnings + ["Non-finite 3D planarity descriptors; returning None."],
            }

        return {
            "planarity_pbf": round(pbf, 4),
            "spherocity_index": round(spherocity, 4),
            "is_highly_planar": bool(pbf < 0.25 and spherocity < 0.15),
            "conformer_embedded": True,
            "method": "ETKDGv3",
            "warnings": warnings,
        }
    except Exception as exc:  # pragma: no cover - defensive fallback
        return {
            "planarity_pbf": None,
            "spherocity_index": None,
            "is_highly_planar": False,
            "conformer_embedded": False,
            "method": "ETKDGv3",
            "warnings": warnings + [f"3D planarity calculation failed: {exc}"],
        }
