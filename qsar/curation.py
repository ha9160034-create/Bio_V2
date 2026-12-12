"""Chemical structure and ChEMBL bioactivity curation for Bio-Impact Analyzer (Bio_V2).

Implements the 3-stage ChEMBL RDKit structure curation protocol (Checker, Standardizer,
GetParent), Fourches post-desalt InChIKey deduplication, and ChEMBL bioactivity
harmonization/filtering guardrails required by OECD QSAR validation principles.

Wiki Traceability:
- wiki/chemical-structure-curation-rdkit.md
- wiki/chembl-bioactivity-curation.md
- wiki/qsar-modeling-and-oecd-principles.md
- wiki/bento-2020-chembl-structure-curation.md
"""

from __future__ import annotations

import logging
import math
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import inchi as rd_inchi
from rdkit.Chem import rdDepictor
from rdkit.Chem.MolStandardize import rdMolStandardize

from safety.schemas import CuratedMolecule

logger = logging.getLogger(__name__)

# Optional primary backend: EMBL-EBI chembl_structure_pipeline (Bento et al. 2020).
try:
    from chembl_structure_pipeline import checker as _csp_checker
    from chembl_structure_pipeline import exclude_flag as _csp_exclude_flag
    from chembl_structure_pipeline import standardizer as _csp_standardizer

    _HAS_CHEMBL_PIPELINE = True
except ImportError:  # pragma: no cover - fallback path when package absent
    _csp_checker = None
    _csp_exclude_flag = None
    _csp_standardizer = None
    _HAS_CHEMBL_PIPELINE = False


# Inorganic / organometallic exclusion rules per Bento et al. (2020)
# (wiki/chemical-structure-curation-rdkit.md & wiki/bento-2020-chembl-structure-curation.md):
# Exclude molecules with > 7 boron atoms OR any of the 69 transition, lanthanide,
# actinide, and heavy/post-transition metals whose coordination bonds cannot be
# faithfully represented in V2000 molfiles or SMILES.
MAX_ALLOWED_BORON_ATOMS: int = 7

EXCLUDED_METAL_ATOMIC_NUMBERS: frozenset[int] = frozenset(
    list(range(21, 31))     # Sc (21) .. Zn (30): 3d transition metals (10)
    + [31, 32]              # Ga (31), Ge (32)
    + list(range(39, 49))   # Y (39) .. Cd (48): 4d transition metals (10)
    + [49, 50, 51]          # In (49), Sn (50), Sb (51)
    + list(range(57, 81))   # La (57) .. Hg (80): lanthanides + 5d transition metals (24)
    + list(range(81, 85))   # Tl (81), Pb (82), Bi (83), Po (84) (4)
    + list(range(89, 113))  # Ac (89) .. Cn (112): actinides + transactinides (24)
)

# Potency endpoint compatibility groups for filter_chembl_activities
# (wiki/chembl-bioactivity-curation.md; AGENTS.md: never mix IC50 with Ki/Kd).
_ENDPOINT_COMPATIBILITY_GROUP: Dict[str, str] = {
    "IC50": "inhibitory_concentration",
    "GI50": "inhibitory_concentration",
    "AC50": "inhibitory_concentration",
    "XC50": "inhibitory_concentration",
    "EC50": "functional_potency",
    "ED50": "functional_potency",
    "POTENCY": "functional_potency",
    "KI": "equilibrium_affinity",
    "KD": "equilibrium_affinity",
    "MIC": "antimicrobial_mic",
    "LD50": "acute_lethality",
}

# Opposing pharmacological action classes from ChEMBL ACTIVITIES.ACTION_TYPE
# (wiki/chembl-bioactivity-curation.md).
_AGONIST_ACTION_TYPES: frozenset[str] = frozenset(
    {
        "AGONIST",
        "PARTIAL AGONIST",
        "POSITIVE ALLOSTERIC MODULATOR",
        "ACTIVATOR",
        "OPENER",
    }
)
_ANTAGONIST_INHIBITOR_ACTION_TYPES: frozenset[str] = frozenset(
    {
        "ANTAGONIST",
        "INVERSE AGONIST",
        "INHIBITOR",
        "BLOCKER",
        "NEGATIVE ALLOSTERIC MODULATOR",
        "SUBSTRATE INHIBITOR",
    }
)


def _format_checker_issues(issues: Sequence[Tuple[int, str]]) -> List[str]:
    """Normalize checker (score, message) pairs into deterministic string entries."""
    formatted: List[str] = []
    for score, msg in issues:
        formatted.append(f"[Score {int(score)}] {str(msg).strip()}")
    return formatted


def _check_inorganic_or_organometallic(mol: Chem.Mol) -> Tuple[bool, str]:
    """Apply ChEMBL Stage 1/2 inorganic and organometallic exclusion rules.

    Per wiki/chemical-structure-curation-rdkit.md and
    wiki/bento-2020-chembl-structure-curation.md:
    - Exclude molecules containing > 7 boron atoms (carboranes/boron clusters).
    - Exclude molecules containing transition, lanthanide, actinide, or heavy metals.
    """
    if mol is None:
        return False, ""

    boron_count = 0
    offending_metals: List[Tuple[int, str]] = []
    seen_z: Set[int] = set()

    for atom in mol.GetAtoms():
        z = atom.GetAtomicNum()
        if z == 5:
            boron_count += 1
        elif z in EXCLUDED_METAL_ATOMIC_NUMBERS and z not in seen_z:
            seen_z.add(z)
            offending_metals.append((z, atom.GetSymbol()))

    reasons: List[str] = []
    if boron_count > MAX_ALLOWED_BORON_ATOMS:
        reasons.append(
            f"Contains {boron_count} boron atoms (exceeds ChEMBL limit of {MAX_ALLOWED_BORON_ATOMS})"
        )
    if offending_metals:
        metal_desc = ", ".join(f"{sym}(Z={z})" for z, sym in sorted(offending_metals))
        reasons.append(f"Contains excluded inorganic/organometallic element(s): {metal_desc}")

    # Also cross-check chembl_structure_pipeline's own exclude_flag when available
    if not reasons and _HAS_CHEMBL_PIPELINE and _csp_exclude_flag is not None:
        try:
            if _csp_exclude_flag.exclude_flag(mol, includeRDKitSanitization=False):
                reasons.append(
                    "Flagged by chembl_structure_pipeline.exclude_flag "
                    "(inorganic/organometallic or boron cluster)"
                )
        except Exception:
            pass

    if reasons:
        return True, "; ".join(reasons)
    return False, ""


def _fallback_check_molblock(
    molblock: str,
    mol: Optional[Chem.Mol],
    from_smiles: bool = False,
) -> List[Tuple[int, str]]:
    """Minimal Stage 1 Checker fallback when chembl_structure_pipeline is unavailable."""
    issues: List[Tuple[int, str]] = []
    if not molblock or not molblock.strip():
        issues.append((7, "Empty or missing molblock"))
        return issues

    if "V3000" in molblock:
        issues.append((6, "V3000 molfile format detected"))

    if mol is None:
        issues.append((7, "Unable to parse structure with RDKit"))
        return issues

    num_atoms = mol.GetNumAtoms()
    if num_atoms < 1:
        issues.append((6, "Empty structure (< 1 atom)"))
        return issues

    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 0 or atom.GetSymbol() == "*":
            issues.append((7, "Unknown/dummy element (*) detected"))
            break

    for atom in mol.GetAtoms():
        if atom.GetNumRadicalElectrons() > 0:
            issues.append((6, f"Radical electron(s) detected on {atom.GetSymbol()}"))
            break

    if not from_smiles and num_atoms > 1 and mol.GetNumConformers() > 0:
        conf = mol.GetConformer()
        coords = [conf.GetAtomPosition(i) for i in range(num_atoms)]
        if all(abs(p.x) < 1e-6 and abs(p.y) < 1e-6 and abs(p.z) < 1e-6 for p in coords):
            issues.append((6, "All atoms have zero coordinates"))
        elif any(abs(p.z) > 1e-4 for p in coords):
            issues.append((6, "3D coordinates detected in molfile"))

    return issues


def _compute_inchikey_and_connectivity(mol: Chem.Mol) -> Tuple[str, str]:
    """Compute Standard InChIKey and its 14-character connectivity block."""
    try:
        ikey = rd_inchi.MolToInchiKey(mol) or ""
    except Exception as exc:
        logger.warning("InChIKey generation failed: %s", exc)
        ikey = ""
    connectivity = ikey.split("-")[0] if ikey else ""
    return ikey, connectivity


def _canonical_isomeric_smiles(mol: Optional[Chem.Mol]) -> str:
    """Return canonical isomeric SMILES without altering stereocenters or tautomers."""
    if mol is None:
        return ""
    return Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)


def _run_curation_on_molblock(
    molblock: str,
    raw_smiles: str = "",
    reject_score_6: bool = True,
    from_smiles: bool = False,
) -> CuratedMolecule:
    """Execute the 3-stage ChEMBL curation protocol on a V2000 molblock.

    Stage 1 (Checker): Validates structure & assigns penalty scores (2, 5, 6, 7),
        plus checks inorganic/organometallic exclusion (> 7 B or 69 metals).
    Stage 2 (Standardizer): Kekulizes, removes non-special Hs, normalizes
        functional groups, neutralizes charges, straightens triple bonds/allenes.
    Stage 3 (GetParent): Strips isotopes, 9 solvents, and 163 USAN salts, then
        re-neutralizes parent while preserving quaternary N charges and therapeutic
        mixtures. Deliberately skips canonical tautomerization to protect chiral
        centers (wiki/chemical-structure-curation-rdkit.md).
    """
    warnings_list: List[str] = []
    backend = (
        "chembl_structure_pipeline"
        if _HAS_CHEMBL_PIPELINE
        else "rdkit_molstandardize_fallback"
    )
    if not _HAS_CHEMBL_PIPELINE:
        warnings_list.append(
            "chembl_structure_pipeline is not importable; using pure-RDKit "
            "rdkit.Chem.MolStandardize fallback (salt stripping may differ from "
            "ChEMBL's 163-salt USAN list)."
        )

    if not isinstance(molblock, str) or not molblock.strip():
        return CuratedMolecule(
            raw_smiles=raw_smiles,
            checker_max_score=7,
            checker_issues=["[Score 7] Empty or invalid molblock input"],
            pipeline_backend=backend,
            is_valid=False,
            warnings=warnings_list + ["Empty or invalid molblock input."],
        )

    # Parse raw molecule for exclusion inspection (try sanitized first, then unsanitized)
    raw_mol = Chem.MolFromMolBlock(molblock, sanitize=True, removeHs=False)
    if raw_mol is None:
        raw_mol = Chem.MolFromMolBlock(molblock, sanitize=False, removeHs=False)

    # ------------------------------------------------------------------
    # Stage 1: Checker (penalty scores 2, 5, 6, 7) + Exclusion check
    # ------------------------------------------------------------------
    raw_issues: List[Tuple[int, str]] = []
    if _HAS_CHEMBL_PIPELINE and _csp_checker is not None:
        try:
            raw_issues = list(_csp_checker.check_molblock(molblock))
        except Exception as exc:
            raw_issues = [(7, f"Checker exception: {exc}")]
    else:
        raw_issues = _fallback_check_molblock(molblock, raw_mol, from_smiles=from_smiles)

    checker_max_score = max((int(score) for score, _ in raw_issues), default=0)
    checker_issues = _format_checker_issues(raw_issues)

    # Log score-5 moderate issues and score-2 minor issues appropriately
    for score, msg in raw_issues:
        s_int = int(score)
        if s_int == 5:
            warnings_list.append(f"Checker Score 5 (review): {msg}")
            logger.warning("Checker Score 5 for %r: %s", raw_smiles or "<molblock>", msg)
        elif s_int == 6 and not reject_score_6:
            warnings_list.append(f"Checker Score 6 (allowed by reject_score_6=False): {msg}")
            logger.warning("Checker Score 6 (not rejected) for %r: %s", raw_smiles or "<molblock>", msg)

    # Always check inorganic/organometallic exclusion before returning on checker errors
    # so organometallics (e.g. single-atom [Pt] or cisplatin) always get exclude_flag=True.
    exclude_flag, exclude_reason = _check_inorganic_or_organometallic(raw_mol)
    if exclude_flag:
        warnings_list.append(f"Excluded structure: {exclude_reason}")
        return CuratedMolecule(
            raw_smiles=raw_smiles,
            v2000_molblock=molblock,
            checker_max_score=checker_max_score,
            checker_issues=checker_issues,
            exclude_flag=True,
            exclude_reason=exclude_reason,
            salts_stripped=False,
            pipeline_backend=backend,
            is_valid=False,
            warnings=warnings_list,
        )

    # Score 7 is ALWAYS fatal; Score 6 is fatal when reject_score_6=True
    if checker_max_score >= 7:
        warnings_list.append(
            f"Rejected by Stage 1 Checker with fatal Score {checker_max_score}."
        )
        return CuratedMolecule(
            raw_smiles=raw_smiles,
            v2000_molblock=molblock,
            checker_max_score=checker_max_score,
            checker_issues=checker_issues,
            exclude_flag=False,
            exclude_reason="",
            salts_stripped=False,
            pipeline_backend=backend,
            is_valid=False,
            warnings=warnings_list,
        )

    if checker_max_score == 6 and reject_score_6:
        warnings_list.append(
            "Rejected by Stage 1 Checker with severe Score 6 (reject_score_6=True)."
        )
        return CuratedMolecule(
            raw_smiles=raw_smiles,
            v2000_molblock=molblock,
            checker_max_score=checker_max_score,
            checker_issues=checker_issues,
            exclude_flag=False,
            exclude_reason="",
            salts_stripped=False,
            pipeline_backend=backend,
            is_valid=False,
            warnings=warnings_list,
        )

    # ------------------------------------------------------------------
    # Stage 2 (Standardizer) & Stage 3 (GetParent)
    # DELIBERATELY DO NOT run canonical tautomerization
    # (per wiki/chemical-structure-curation-rdkit.md & bento-2020:
    # canonical tautomerization can invert/destroy stereocenters such as
    # R/S-thalidomide; uniqueness is governed by tautomer-independent InChIKey).
    # ------------------------------------------------------------------
    if _HAS_CHEMBL_PIPELINE and _csp_standardizer is not None:
        try:
            std_molblock = _csp_standardizer.standardize_molblock(molblock)
        except Exception as exc:
            warnings_list.append(f"Stage 2 Standardizer failed: {exc}")
            return CuratedMolecule(
                raw_smiles=raw_smiles,
                v2000_molblock=molblock,
                checker_max_score=max(checker_max_score, 7),
                checker_issues=checker_issues + [f"[Score 7] Standardizer error: {exc}"],
                exclude_flag=False,
                exclude_reason="",
                salts_stripped=False,
                pipeline_backend=backend,
                is_valid=False,
                warnings=warnings_list,
            )

        try:
            parent_molblock, parent_exclude = _csp_standardizer.get_parent_molblock(
                std_molblock
            )
        except Exception as exc:
            warnings_list.append(f"Stage 3 GetParent failed: {exc}")
            return CuratedMolecule(
                raw_smiles=raw_smiles,
                v2000_molblock=std_molblock,
                checker_max_score=max(checker_max_score, 7),
                checker_issues=checker_issues + [f"[Score 7] GetParent error: {exc}"],
                exclude_flag=False,
                exclude_reason="",
                salts_stripped=False,
                pipeline_backend=backend,
                is_valid=False,
                warnings=warnings_list,
            )

        if bool(parent_exclude):
            reason = (
                "Flagged as excluded inorganic/organometallic by "
                "chembl_structure_pipeline.standardizer.get_parent_molblock"
            )
            warnings_list.append(reason)
            return CuratedMolecule(
                raw_smiles=raw_smiles,
                v2000_molblock=parent_molblock,
                checker_max_score=checker_max_score,
                checker_issues=checker_issues,
                exclude_flag=True,
                exclude_reason=reason,
                salts_stripped=False,
                pipeline_backend=backend,
                is_valid=False,
                warnings=warnings_list,
            )

        std_mol = Chem.MolFromMolBlock(std_molblock, sanitize=True, removeHs=False)
        parent_mol = Chem.MolFromMolBlock(parent_molblock, sanitize=True, removeHs=False)
        if parent_mol is None:
            warnings_list.append("Failed to parse V2000 parent molblock after GetParent.")
            return CuratedMolecule(
                raw_smiles=raw_smiles,
                v2000_molblock=parent_molblock,
                checker_max_score=max(checker_max_score, 7),
                checker_issues=checker_issues + ["[Score 7] Unparseable parent molblock"],
                exclude_flag=False,
                exclude_reason="",
                salts_stripped=False,
                pipeline_backend=backend,
                is_valid=False,
                warnings=warnings_list,
            )
    else:
        # Pure-RDKit MolStandardize fallback (NO tautomer canonicalization!)
        try:
            mol_work = Chem.MolFromMolBlock(molblock, sanitize=True, removeHs=False)
            if mol_work is None:
                raise ValueError("RDKit could not sanitize input molblock.")
            std_mol = rdMolStandardize.Cleanup(mol_work)
            std_mol = rdMolStandardize.Normalizer().normalize(std_mol)
            std_mol = rdMolStandardize.Uncharger().uncharge(std_mol)

            # Stage 3 fallback: strip salts/solvents via FragmentParent + Uncharger
            parent_mol = rdMolStandardize.FragmentParent(std_mol)
            parent_mol = rdMolStandardize.Uncharger().uncharge(parent_mol)
            rdDepictor.Compute2DCoords(parent_mol)
            parent_molblock = Chem.MolToMolBlock(parent_mol)
        except Exception as exc:
            warnings_list.append(f"RDKit MolStandardize fallback failed: {exc}")
            return CuratedMolecule(
                raw_smiles=raw_smiles,
                v2000_molblock=molblock,
                checker_max_score=max(checker_max_score, 7),
                checker_issues=checker_issues + [f"[Score 7] Fallback curation error: {exc}"],
                exclude_flag=False,
                exclude_reason="",
                salts_stripped=False,
                pipeline_backend=backend,
                is_valid=False,
                warnings=warnings_list,
            )

    # Determine if GetParent altered the standardized structure (salts/solvents/isotopes stripped)
    std_smiles = _canonical_isomeric_smiles(std_mol)
    parent_smiles = _canonical_isomeric_smiles(parent_mol)
    std_ikey, _ = _compute_inchikey_and_connectivity(std_mol) if std_mol is not None else ("", "")
    parent_ikey, parent_conn = _compute_inchikey_and_connectivity(parent_mol)

    if not parent_ikey:
        warnings_list.append("Could not generate Standard InChIKey for parent structure.")
        return CuratedMolecule(
            raw_smiles=raw_smiles,
            standardized_smiles=parent_smiles,
            v2000_molblock=parent_molblock,
            inchikey="",
            inchikey_connectivity="",
            checker_max_score=max(checker_max_score, 7),
            checker_issues=checker_issues + ["[Score 7] InChIKey generation failed"],
            exclude_flag=False,
            exclude_reason="",
            salts_stripped=(std_smiles != parent_smiles),
            pipeline_backend=backend,
            is_valid=False,
            warnings=warnings_list,
        )

    n_frags_std = len(Chem.GetMolFrags(std_mol)) if std_mol is not None else 1
    n_frags_parent = len(Chem.GetMolFrags(parent_mol))
    salts_stripped = (
        (n_frags_parent < n_frags_std)
        or (std_smiles != parent_smiles)
        or (bool(std_ikey) and std_ikey != parent_ikey)
    )

    if n_frags_parent > 1:
        warnings_list.append(
            f"Multi-component parent preserved ({n_frags_parent} fragments; "
            "possible therapeutic mixture or all-salt compound)."
        )

    return CuratedMolecule(
        raw_smiles=raw_smiles,
        standardized_smiles=parent_smiles,
        v2000_molblock=parent_molblock,
        inchikey=parent_ikey,
        inchikey_connectivity=parent_conn,
        checker_max_score=checker_max_score,
        checker_issues=checker_issues,
        exclude_flag=False,
        exclude_reason="",
        salts_stripped=salts_stripped,
        pipeline_backend=backend,
        is_valid=True,
        warnings=warnings_list,
    )


def curate_molblock(
    molblock: str,
    raw_smiles: str = "",
    reject_score_6: bool = True,
) -> CuratedMolecule:
    """Curate a V2000/V3000 molblock via the 3-stage ChEMBL curation protocol.

    Args:
        molblock: Raw MDL molblock string.
        raw_smiles: Optional original SMILES string for provenance tracking.
        reject_score_6: If True (default), Stage 1 Checker penalty score 6 sets
            ``is_valid=False``. Score 7 is always fatal regardless of this flag.

    Returns:
        CuratedMolecule dataclass with standardized SMILES, V2000 molblock,
        Standard InChIKey, connectivity block, checker diagnostics, and flags.
    """
    return _run_curation_on_molblock(
        molblock=molblock,
        raw_smiles=raw_smiles,
        reject_score_6=reject_score_6,
        from_smiles=False,
    )


def curate_smiles(
    smiles: str,
    reject_score_6: bool = True,
) -> CuratedMolecule:
    """Curate a SMILES string via the 3-stage ChEMBL curation protocol.

    Generates 2D coordinates before V2000 molblock conversion so valid SMILES
    inputs do not falsely trigger Stage 1 Checker Score 6 ("all atoms have zero
    coordinates"). Deliberately avoids canonical tautomerization to preserve
    stereocenters (wiki/chemical-structure-curation-rdkit.md).

    Args:
        smiles: Raw input SMILES string.
        reject_score_6: If True (default), Stage 1 Checker penalty score 6 sets
            ``is_valid=False``. Score 7 is always fatal.

    Returns:
        CuratedMolecule dataclass with standardized parent SMILES, V2000 molblock,
        Standard InChIKey, 14-char connectivity block, and curation metadata.
    """
    backend = (
        "chembl_structure_pipeline"
        if _HAS_CHEMBL_PIPELINE
        else "rdkit_molstandardize_fallback"
    )

    if not isinstance(smiles, str) or not smiles.strip():
        return CuratedMolecule(
            raw_smiles="" if smiles is None else str(smiles),
            checker_max_score=7,
            checker_issues=["[Score 7] Empty or non-string SMILES input"],
            pipeline_backend=backend,
            is_valid=False,
            warnings=["Empty or non-string SMILES input."],
        )

    cleaned_smiles = smiles.strip()
    mol = Chem.MolFromSmiles(cleaned_smiles)
    if mol is None:
        # Inspect unsanitized mol to report inorganic exclusion if applicable
        raw_unsan = Chem.MolFromSmiles(cleaned_smiles, sanitize=False)
        excl, excl_reason = _check_inorganic_or_organometallic(raw_unsan)
        return CuratedMolecule(
            raw_smiles=cleaned_smiles,
            checker_max_score=7,
            checker_issues=["[Score 7] RDKit failed to parse/sanitize SMILES"],
            exclude_flag=excl,
            exclude_reason=excl_reason,
            pipeline_backend=backend,
            is_valid=False,
            warnings=[
                f"Invalid SMILES: RDKit could not parse/sanitize '{cleaned_smiles}'."
            ]
            + ([f"Excluded structure: {excl_reason}"] if excl else []),
        )

    if mol.GetNumAtoms() < 1:
        return CuratedMolecule(
            raw_smiles=cleaned_smiles,
            checker_max_score=6 if reject_score_6 else 7,
            checker_issues=["[Score 6] Empty molecule (< 1 atom)"],
            pipeline_backend=backend,
            is_valid=False,
            warnings=["Empty molecule (< 1 atom)."],
        )

    # Check inorganic/organometallic exclusion before 2D depiction / molblock export
    # (single-atom metals like [Pt] also have trivial (0,0,0) coordinates).
    excl, excl_reason = _check_inorganic_or_organometallic(mol)
    if excl:
        try:
            rdDepictor.Compute2DCoords(mol)
            mb = Chem.MolToMolBlock(mol)
        except Exception:
            mb = ""
        return CuratedMolecule(
            raw_smiles=cleaned_smiles,
            v2000_molblock=mb,
            checker_max_score=0,
            checker_issues=[],
            exclude_flag=True,
            exclude_reason=excl_reason,
            salts_stripped=False,
            pipeline_backend=backend,
            is_valid=False,
            warnings=[f"Excluded structure: {excl_reason}"],
        )

    # Generate 2D coordinates so valid SMILES do not falsely trigger Checker Score 6
    # ("All atoms have zero coordinates"). For 1-atom organic molecules (e.g. methane),
    # shift the single atom off the exact origin to avoid the zero-coordinate check.
    try:
        rdDepictor.Compute2DCoords(mol)
        if mol.GetNumAtoms() == 1 and mol.GetNumConformers() > 0:
            conf = mol.GetConformer()
            pos = conf.GetAtomPosition(0)
            if abs(pos.x) < 1e-6 and abs(pos.y) < 1e-6 and abs(pos.z) < 1e-6:
                conf.SetAtomPosition(0, (1.0, 0.0, 0.0))
        molblock = Chem.MolToMolBlock(mol)
    except Exception as exc:
        return CuratedMolecule(
            raw_smiles=cleaned_smiles,
            checker_max_score=7,
            checker_issues=[f"[Score 7] MolBlock conversion failed: {exc}"],
            pipeline_backend=backend,
            is_valid=False,
            warnings=[f"Failed to convert SMILES to V2000 molblock: {exc}"],
        )

    return _run_curation_on_molblock(
        molblock=molblock,
        raw_smiles=cleaned_smiles,
        reject_score_6=reject_score_6,
        from_smiles=True,
    )


def deduplicate_dataset(
    df: pd.DataFrame,
    smiles_col: str = "smiles",
    target_col: str = "y",
    task_type: str = "classification",
    reject_score_6: bool = True,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """Curate and deduplicate a QSAR/ADMET dataset on post-desalt Standard InChIKey.

    Follows the mandatory Fourches / ChEMBL curation order
    (wiki/chemical-structure-curation-rdkit.md; wiki/qsar-modeling-and-oecd-principles.md):
    1. Curate every row through the full 3-stage pipeline (Checker -> Standardizer -> GetParent).
    2. Drop invalid, excluded (inorganic/organometallic/>7 B), and missing-target records.
    3. Deduplicate on post-desalt Standard InChIKey BEFORE any train/validation/test split
       to prevent salt/parent data leakage.
    4. Aggregate replicates per Fourches protocol:
       - ``regression``: median of numeric target values.
       - ``classification``: majority vote; exact ties are dropped.
       When selecting representative metadata for collapsed duplicates, tested
       parent forms (``salts_stripped == False``) are preferred over salt-derived forms.

    Args:
        df: Input DataFrame containing SMILES and target columns.
        smiles_col: Name of the raw SMILES column.
        target_col: Name of the target label/activity column.
        task_type: Either ``"classification"`` or ``"regression"``.
        reject_score_6: Passed through to ``curate_smiles``.

    Returns:
        Tuple of ``(curated_df, stats_dict)`` where ``curated_df`` includes
        ``standardized_smiles``, ``inchikey``, and ``inchikey_connectivity`` columns.
    """
    if smiles_col not in df.columns:
        raise ValueError(f"SMILES column '{smiles_col}' not found in DataFrame.")
    if target_col not in df.columns:
        raise ValueError(f"Target column '{target_col}' not found in DataFrame.")

    task = str(task_type).strip().lower()
    if task not in {"classification", "regression"}:
        raise ValueError(
            f"Unsupported task_type '{task_type}'. Expected 'classification' or 'regression'."
        )

    n_input = int(len(df))
    stats: Dict[str, Any] = {
        "n_input": n_input,
        "n_valid_before_dedup": 0,
        "n_invalid_dropped": 0,
        "n_excluded_inorganic_organometallic": 0,
        "n_missing_target_dropped": 0,
        "n_salts_stripped": 0,
        "n_duplicate_groups": 0,
        "n_duplicate_rows_removed": 0,
        "n_ties_dropped": 0,
        "n_output": 0,
        "task_type": task,
        "dedup_key": "inchikey",
        "pipeline_backend": (
            "chembl_structure_pipeline"
            if _HAS_CHEMBL_PIPELINE
            else "rdkit_molstandardize_fallback"
        ),
    }

    if n_input == 0:
        empty_out = df.copy()
        for col in ("standardized_smiles", "inchikey", "inchikey_connectivity", "salts_stripped"):
            if col not in empty_out.columns:
                empty_out[col] = pd.Series(dtype="object")
        return empty_out.reset_index(drop=True), stats

    # Step 1: Curate every row (full GetParent) BEFORE deduplication
    valid_records: List[Dict[str, Any]] = []
    for _, row in df.iterrows():
        raw_smi = row[smiles_col]
        raw_smi_str = "" if pd.isna(raw_smi) else str(raw_smi)
        curated = curate_smiles(raw_smi_str, reject_score_6=reject_score_6)

        if curated.exclude_flag:
            stats["n_excluded_inorganic_organometallic"] += 1

        if not curated.is_valid or not curated.inchikey:
            stats["n_invalid_dropped"] += 1
            continue

        target_val = row[target_col]
        if pd.isna(target_val):
            stats["n_missing_target_dropped"] += 1
            continue

        if task == "regression":
            try:
                num_target = float(target_val)
            except (TypeError, ValueError):
                stats["n_missing_target_dropped"] += 1
                continue
            if not math.isfinite(num_target):
                stats["n_missing_target_dropped"] += 1
                continue
            cleaned_target: Any = num_target
        else:
            cleaned_target = target_val

        if curated.salts_stripped:
            stats["n_salts_stripped"] += 1

        rec = row.to_dict()
        rec[target_col] = cleaned_target
        rec["standardized_smiles"] = curated.standardized_smiles
        rec["inchikey"] = curated.inchikey
        rec["inchikey_connectivity"] = curated.inchikey_connectivity
        rec["salts_stripped"] = curated.salts_stripped
        valid_records.append(rec)

    stats["n_valid_before_dedup"] = len(valid_records)
    if not valid_records:
        empty_cols = list(df.columns) + [
            c
            for c in ("standardized_smiles", "inchikey", "inchikey_connectivity", "salts_stripped")
            if c not in df.columns
        ]
        return pd.DataFrame(columns=empty_cols), stats

    valid_df = pd.DataFrame(valid_records)

    # Step 2: Deduplicate on post-desalt Standard InChIKey
    dedup_rows: List[Dict[str, Any]] = []
    for _, group in valid_df.groupby("inchikey", sort=False):
        n_grp = len(group)
        if n_grp > 1:
            stats["n_duplicate_groups"] += 1

        # Prefer tested parent form (salts_stripped == False) as representative row
        parent_rows = group[group["salts_stripped"] == False]  # noqa: E712
        rep_row = (parent_rows.iloc[0] if len(parent_rows) > 0 else group.iloc[0]).to_dict()

        if n_grp == 1:
            dedup_rows.append(rep_row)
            continue

        if task == "regression":
            vals = pd.to_numeric(group[target_col], errors="coerce").dropna().to_numpy(dtype=float)
            if len(vals) == 0:
                stats["n_missing_target_dropped"] += n_grp
                continue
            rep_row[target_col] = float(np.median(vals))
            stats["n_duplicate_rows_removed"] += n_grp - 1
            dedup_rows.append(rep_row)
        else:
            # Binary/categorical classification: majority vote; drop exact ties
            counts = group[target_col].value_counts(dropna=True)
            if len(counts) == 0:
                stats["n_missing_target_dropped"] += n_grp
                continue
            max_count = int(counts.iloc[0])
            top_labels = counts[counts == max_count].index.tolist()
            if len(top_labels) > 1:
                # Exact tie -> drop compound per Fourches protocol
                stats["n_ties_dropped"] += 1
                stats["n_duplicate_rows_removed"] += n_grp
                continue
            rep_row[target_col] = top_labels[0]
            stats["n_duplicate_rows_removed"] += n_grp - 1
            dedup_rows.append(rep_row)

    if not dedup_rows:
        result_df = pd.DataFrame(columns=list(valid_df.columns))
    else:
        result_df = pd.DataFrame(dedup_rows).reset_index(drop=True)

    stats["n_output"] = int(len(result_df))
    return result_df, stats


def _find_column(df: pd.DataFrame, candidates: Sequence[str]) -> Optional[str]:
    """Case-insensitive column lookup matching the first candidate present in df."""
    lower_map = {str(col).strip().lower(): col for col in df.columns}
    for cand in candidates:
        key = cand.strip().lower()
        if key in lower_map:
            return lower_map[key]
    return None


def _validate_standard_types_compatibility(allowed_standard_types: Iterable[str]) -> Tuple[str, ...]:
    """Validate that allowed_standard_types do not mix incompatible potency endpoints.

    Raises ValueError when endpoints from incompatible thermodynamic/functional
    families (e.g. IC50 together with Ki or Kd, or EC50 together with IC50/Ki/Kd)
    are combined (wiki/chembl-bioactivity-curation.md; AGENTS.md).
    """
    normalized: List[str] = []
    for st in allowed_standard_types:
        s = str(st).strip().upper()
        if s and s not in normalized:
            normalized.append(s)

    if not normalized:
        raise ValueError("allowed_standard_types must contain at least one endpoint type.")

    groups_seen: Dict[str, List[str]] = {}
    for st in normalized:
        grp = _ENDPOINT_COMPATIBILITY_GROUP.get(st, f"custom:{st}")
        groups_seen.setdefault(grp, []).append(st)

    if len(groups_seen) > 1:
        detail = ", ".join(
            f"{grp}={types}" for grp, types in sorted(groups_seen.items())
        )
        raise ValueError(
            "Incompatible ChEMBL potency endpoints cannot be mixed in a single QSAR "
            f"dataset ({detail}). Separate IC50, Ki/Kd, and EC50 endpoints per "
            "wiki/chembl-bioactivity-curation.md and Cheng-Prusoff constraints."
        )

    return tuple(normalized)


def _is_truthy_flag(val: Any) -> bool:
    """Interpret ChEMBL boolean/integer prodrug flags robustly."""
    if pd.isna(val):
        return False
    if isinstance(val, (bool, np.bool_)):
        return bool(val)
    if isinstance(val, (int, float, np.integer, np.floating)):
        return float(val) != 0.0
    s = str(val).strip().lower()
    return s in {"1", "1.0", "true", "t", "yes", "y"}


def _has_variant_annotation(val: Any) -> bool:
    """Return True if a ChEMBL variant_id / VARIANT_SEQUENCES value denotes a mutant."""
    if pd.isna(val):
        return False
    s = str(val).strip().lower()
    if s in {"", "none", "nan", "null", "wt", "wild-type", "wildtype", "wild type"}:
        return False
    return True


def filter_chembl_activities(
    df: pd.DataFrame,
    allowed_standard_types: Tuple[str, ...] = ("IC50",),
    allowed_assay_types: Tuple[str, ...] = ("B",),
    min_confidence_score: int = 8,
    require_exact_relation: bool = True,
    exclude_prodrugs: bool = True,
    allow_variants: bool = False,
) -> Tuple[pd.DataFrame, Dict[str, Any]]:
    """Filter and harmonize ChEMBL bioactivity records for QSAR/ADMET modeling.

    Enforces all bioactivity curation guardrails in wiki/chembl-bioactivity-curation.md:
    - Raises ``ValueError`` if incompatible potency endpoints are mixed in
      ``allowed_standard_types`` (e.g. ``("IC50", "Ki")`` or ``("IC50", "Kd")``).
    - Filters ``TARGET_TYPE == 'SINGLE PROTEIN'`` when column is present.
    - Filters ``ASSAY_TYPE`` to ``allowed_assay_types`` (default Binding ``"B"``).
    - Isolates wild-type assays by excluding ``VARIANT_SEQUENCES`` / ``variant_id``
      records when ``allow_variants=False``.
    - Excludes masked prodrugs (``PRODRUG`` flag) when ``exclude_prodrugs=True``.
    - Enforces ``confidence_score >= min_confidence_score`` (default ``8``).
    - Enforces exact ``standard_relation == '='`` when ``require_exact_relation=True``.
    - Retains only valid finite numeric ``pChEMBL`` / ``pchembl_value`` measurements.
    - Detects and logs ``ACTION_TYPE`` mechanistic conflicts (e.g., mixed agonists
      and antagonists/inhibitors) in ``stats_dict["warnings"]``.

    Args:
        df: Raw ChEMBL bioactivity DataFrame.
        allowed_standard_types: Allowed compatible potency endpoint types.
        allowed_assay_types: Allowed ChEMBL assay types (e.g. ``("B",)``).
        min_confidence_score: Minimum ChEMBL assay-to-target confidence score.
        require_exact_relation: If True, keep only ``standard_relation == '='``.
        exclude_prodrugs: If True, exclude rows flagged as prodrugs.
        allow_variants: If False, exclude mutant/protein-variant assays.

    Returns:
        Tuple of ``(filtered_df, stats_dict)``.
    """
    allowed_types_norm = _validate_standard_types_compatibility(allowed_standard_types)
    allowed_assays_norm = tuple(
        str(a).strip().upper() for a in allowed_assay_types if str(a).strip()
    )
    if not allowed_assays_norm:
        raise ValueError("allowed_assay_types must contain at least one assay type.")

    warnings_list: List[str] = []
    stats: Dict[str, Any] = {
        "n_input": int(len(df)),
        "n_dropped_standard_type": 0,
        "n_dropped_target_type": 0,
        "n_dropped_assay_type": 0,
        "n_dropped_variants": 0,
        "n_dropped_prodrugs": 0,
        "n_dropped_confidence_score": 0,
        "n_dropped_relation": 0,
        "n_dropped_invalid_pchembl": 0,
        "n_output": 0,
        "allowed_standard_types": allowed_types_norm,
        "allowed_assay_types": allowed_assays_norm,
        "min_confidence_score": int(min_confidence_score),
        "action_types_observed": [],
        "action_type_conflict": False,
        "warnings": warnings_list,
    }

    if len(df) == 0:
        return df.copy().reset_index(drop=True), stats

    work = df.copy()

    # 1. Standard type filter (endpoint homogeneity)
    std_type_col = _find_column(work, ("standard_type", "STANDARD_TYPE"))
    if std_type_col is not None:
        mask = (
            work[std_type_col]
            .fillna("")
            .astype(str)
            .str.strip()
            .str.upper()
            .isin(allowed_types_norm)
        )
        stats["n_dropped_standard_type"] = int((~mask).sum())
        work = work.loc[mask]

    # 2. Target type filter (SINGLE PROTEIN for target-specific QSAR)
    target_type_col = _find_column(work, ("target_type", "TARGET_TYPE"))
    if target_type_col is not None and len(work) > 0:
        mask = (
            work[target_type_col]
            .fillna("")
            .astype(str)
            .str.strip()
            .str.upper()
            == "SINGLE PROTEIN"
        )
        stats["n_dropped_target_type"] = int((~mask).sum())
        work = work.loc[mask]

    # 3. Assay type separation (B / F / A / T)
    assay_type_col = _find_column(work, ("assay_type", "ASSAY_TYPE"))
    if assay_type_col is not None and len(work) > 0:
        mask = (
            work[assay_type_col]
            .fillna("")
            .astype(str)
            .str.strip()
            .str.upper()
            .isin(allowed_assays_norm)
        )
        stats["n_dropped_assay_type"] = int((~mask).sum())
        work = work.loc[mask]

    # 4. Protein variant isolation (VARIANT_SEQUENCES / variant_id)
    if not allow_variants and len(work) > 0:
        variant_cols = [
            col
            for col in (
                _find_column(work, ("variant_id", "VARIANT_ID")),
                _find_column(
                    work, ("variant_sequences", "VARIANT_SEQUENCES", "variant_sequence")
                ),
            )
            if col is not None
        ]
        # Deduplicate column names while preserving order
        variant_cols = list(dict.fromkeys(variant_cols))
        if variant_cols:
            is_variant = pd.Series(False, index=work.index)
            for vcol in variant_cols:
                is_variant = is_variant | work[vcol].map(_has_variant_annotation)
            stats["n_dropped_variants"] = int(is_variant.sum())
            work = work.loc[~is_variant]

    # 5. Prodrug exclusion
    if exclude_prodrugs and len(work) > 0:
        prodrug_col = _find_column(work, ("prodrug", "PRODRUG", "is_prodrug"))
        if prodrug_col is not None:
            is_prodrug = work[prodrug_col].map(_is_truthy_flag)
            stats["n_dropped_prodrugs"] = int(is_prodrug.sum())
            work = work.loc[~is_prodrug]

    # 6. Assay-to-target confidence_score threshold
    conf_col = _find_column(work, ("confidence_score", "CONFIDENCE_SCORE"))
    if conf_col is not None and len(work) > 0:
        conf_vals = pd.to_numeric(work[conf_col], errors="coerce")
        mask = conf_vals.notna() & (conf_vals >= min_confidence_score)
        stats["n_dropped_confidence_score"] = int((~mask).sum())
        work = work.loc[mask]

    # 7. Exact standard_relation ('=') filter
    if require_exact_relation and len(work) > 0:
        rel_col = _find_column(work, ("standard_relation", "STANDARD_RELATION", "relation"))
        if rel_col is not None:
            mask = work[rel_col].fillna("").astype(str).str.strip() == "="
            stats["n_dropped_relation"] = int((~mask).sum())
            work = work.loc[mask]

    # 8. Valid finite numeric pChEMBL / pchembl_value filter
    pchembl_col = _find_column(work, ("pchembl_value", "pChEMBL", "PCHEMBL_VALUE", "pchembl"))
    if pchembl_col is not None and len(work) > 0:
        pchembl_num = pd.to_numeric(work[pchembl_col], errors="coerce")
        mask = pchembl_num.notna() & np.isfinite(pchembl_num.to_numpy(dtype=float))
        stats["n_dropped_invalid_pchembl"] = int((~mask).sum())
        work = work.loc[mask].copy()
        work[pchembl_col] = pchembl_num.loc[mask].astype(float)

    # 9. ACTION_TYPE mechanistic conflict check (agonists vs antagonists/inhibitors)
    action_col = _find_column(work, ("action_type", "ACTION_TYPE"))
    if action_col is not None and len(work) > 0:
        observed = sorted(
            {
                str(v).strip().upper()
                for v in work[action_col].dropna().tolist()
                if str(v).strip() and str(v).strip().lower() not in {"none", "nan", "null"}
            }
        )
        stats["action_types_observed"] = observed
        has_agonist = any(a in _AGONIST_ACTION_TYPES for a in observed)
        has_antagonist = any(a in _ANTAGONIST_INHIBITOR_ACTION_TYPES for a in observed)
        if has_agonist and has_antagonist:
            stats["action_type_conflict"] = True
            msg = (
                "ACTION_TYPE conflict detected: filtered dataset mixes opposing "
                f"mechanisms ({observed}). Separate agonists from antagonists/inhibitors "
                "before QSAR potency modeling (wiki/chembl-bioactivity-curation.md)."
            )
            warnings_list.append(msg)
            logger.warning(msg)

    work = work.reset_index(drop=True)
    stats["n_output"] = int(len(work))
    return work, stats
