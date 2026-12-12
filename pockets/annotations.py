"""
M-CSA, UniProt, Co-Crystal Ligand, and ASD2023 Pocket Annotations.

Wiki References (Mandatory Traceability):
- wiki/active-site-classification-mcsa.md: M-CSA curated catalytic residues, UniProt active/binding
  sites, M-CSA catalytic amino acid propensity (His=7.0, Cys/Asp/Glu/Lys/Arg > 1, Ala/Leu/Gly/Val < 1),
  CHED metal-coordination triad, and M-CSA coverage gap guardrail (non-enzymatic targets).
- wiki/allosteric-site-prediction.md: ASD2023 experimental allosteric site annotations vs.
  computational Human Allosteric Pocketome predictions (AlloSite score > 0.6).
- wiki/binding-site-detection.md: Co-crystal ligand contact mapping for experimental binding sites.
"""

from __future__ import annotations

import json
import re
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
from scipy.spatial import cKDTree

from pockets.detectors import (
    STANDARD_AA_3TO1,
    ProteinAtom,
    extract_pdb_hetatm_ligands,
    parse_ligand_heavy_coords,
)


# ---------------------------------------------------------------------------
# M-CSA Catalytic Amino Acid Propensity Table (Ribeiro et al., NAR 2018)
# ---------------------------------------------------------------------------
# Histidine is 7x more likely to be catalytic than expected by random chance;
# Cys, Asp, Glu, Lys, Arg > 1.0; hydrophobic Ala, Leu, Gly, Val < 1.0.
MCSA_CATALYTIC_PROPENSITY: Dict[str, float] = {
    "HIS": 7.0, "HSD": 7.0, "HSE": 7.0, "HSP": 7.0, "HID": 7.0, "HIE": 7.0, "HIP": 7.0,
    "CYS": 3.5,
    "ASP": 3.1,
    "GLU": 2.3,
    "LYS": 2.0,
    "ARG": 2.0,
    "TYR": 1.5,
    "SER": 1.5,
    "THR": 1.1,
    "ASN": 0.9,
    "TRP": 0.9,
    "GLN": 0.8,
    "GLY": 0.7,
    "PHE": 0.6,
    "MET": 0.6, "MSE": 0.6,
    "ALA": 0.5,
    "PRO": 0.4,
    "VAL": 0.3,
    "ILE": 0.3,
    "LEU": 0.3,
}

CHED_METAL_RESNAMES: Set[str] = {
    "CYS", "HIS", "HSD", "HSE", "HSP", "HID", "HIE", "HIP", "GLU", "ASP",
}

_CACHE_DATA: Optional[Dict[str, Any]] = None


# ---------------------------------------------------------------------------
# Data Structures
# ---------------------------------------------------------------------------

@dataclass
class TargetAnnotations:
    pdb_id: str = ""
    uniprot_id: str = ""
    protein_name: str = ""
    mcsa_id: str = ""
    oligomeric_cooperativity: bool = False
    mcsa_catalytic_resnums: Set[int] = field(default_factory=set)
    mcsa_catalytic_labels: Dict[int, str] = field(default_factory=dict)
    uniprot_binding_resnums: Set[int] = field(default_factory=set)
    uniprot_binding_labels: Dict[int, str] = field(default_factory=dict)
    allosteric_sites: List[Dict[str, Any]] = field(default_factory=list)
    cocrystal_contacts_4a: Set[str] = field(default_factory=set)
    cocrystal_contacts_6a: Set[str] = field(default_factory=set)
    cocrystal_ligand_names: List[str] = field(default_factory=list)
    source: str = "offline_cache"
    warnings: List[str] = field(default_factory=list)


# ---------------------------------------------------------------------------
# Offline Cache Loader
# ---------------------------------------------------------------------------

def _cache_path() -> Path:
    return Path(__file__).resolve().parent.parent / "data" / "tab4" / "mcsa_uniprot_cache.json"


def load_offline_annotation_cache(force_reload: bool = False) -> Dict[str, Any]:
    """Load data/tab4/mcsa_uniprot_cache.json safely."""
    global _CACHE_DATA
    if _CACHE_DATA is not None and not force_reload:
        return _CACHE_DATA
    path = _cache_path()
    if not path.exists():
        _CACHE_DATA = {"entries_by_pdb": {}, "entries_by_uniprot": {}}
        return _CACHE_DATA
    try:
        _CACHE_DATA = json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        _CACHE_DATA = {"entries_by_pdb": {}, "entries_by_uniprot": {}}
    return _CACHE_DATA


def _parse_resnum(token: str) -> Optional[int]:
    """Extract integer residue number from tokens like 'K721', 'A:721', 'LYS721', '721'."""
    m = re.search(r"(-?\d+)$", str(token).strip())
    return int(m.group(1)) if m else None


# ---------------------------------------------------------------------------
# Optional Non-Blocking Online Lookup (Disabled by Default, Timeout <= 3s)
# ---------------------------------------------------------------------------

def _fetch_json_safe(url: str, timeout: float = 2.5) -> Optional[Dict[str, Any]]:
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "Bio_V2/1.0"})
        with urllib.request.urlopen(req, timeout=min(timeout, 3.0)) as resp:
            if resp.status != 200:
                return None
            return json.loads(resp.read().decode("utf-8", errors="ignore"))
    except Exception:
        return None


def _query_online_annotations(pdb_id: str, timeout: float = 2.5) -> Tuple[Optional[str], Set[int], Set[int], List[str]]:
    """Optional RCSB -> UniProt -> M-CSA online lookup with strict <= 3s timeout."""
    warnings: List[str] = []
    pdb_u = pdb_id.strip().upper()
    if len(pdb_u) != 4:
        return None, set(), set(), warnings

    uniprot_id: Optional[str] = None
    mcsa_res: Set[int] = set()
    uniprot_res: Set[int] = set()

    # 1. RCSB polymer entity -> UniProt ID
    rcsb = _fetch_json_safe(
        f"https://data.rcsb.org/rest/v1/core/polymer_entity/{pdb_u}/1",
        timeout=timeout,
    )
    if isinstance(rcsb, dict):
        ids = rcsb.get("rcsb_polymer_entity_container_identifiers", {}).get("uniprot_ids", [])
        if ids:
            uniprot_id = str(ids[0]).strip().upper()

    # 2. UniProt active/binding site features
    if uniprot_id:
        up = _fetch_json_safe(
            f"https://rest.uniprot.org/uniprotkb/{uniprot_id}.json",
            timeout=timeout,
        )
        if isinstance(up, dict):
            for feat in up.get("features", []):
                ftype = str(feat.get("type", "")).lower()
                if ftype in ("active site", "binding site"):
                    loc = feat.get("location", {})
                    start = loc.get("start", {}).get("value")
                    end = loc.get("end", {}).get("value")
                    if isinstance(start, int) and isinstance(end, int):
                        for r in range(start, min(end + 1, start + 30)):
                            if ftype == "active site":
                                mcsa_res.add(r)
                            uniprot_res.add(r)

    if not uniprot_id:
        warnings.append(f"Online RCSB/UniProt lookup unavailable or returned no UniProt mapping for {pdb_u}; using offline cache.")
    return uniprot_id, mcsa_res, uniprot_res, warnings


# ---------------------------------------------------------------------------
# Co-Crystal Ligand Contact Extraction
# ---------------------------------------------------------------------------

def extract_cocrystal_contacts(
    atoms: Sequence[ProteinAtom],
    ref_ligand_pdb: str = "",
    raw_pdb_text: str = "",
) -> Tuple[Set[str], Set[str], List[str]]:
    """Find protein residues within <= 4.0 A and <= 6.0 A of co-crystallized ligand heavy atoms."""
    if not atoms:
        return set(), set(), []

    lig_sets: List[Tuple[str, np.ndarray]] = []
    if ref_ligand_pdb and ref_ligand_pdb.strip():
        coords = parse_ligand_heavy_coords(ref_ligand_pdb, first_model_only=True)
        if len(coords) >= 3:
            lig_sets.append(("ref_ligand", coords))

    if raw_pdb_text and raw_pdb_text.strip():
        for name, coords in extract_pdb_hetatm_ligands(raw_pdb_text).items():
            lig_sets.append((name, coords))

    if not lig_sets:
        return set(), set(), []

    atom_coords = np.array([[a.x, a.y, a.z] for a in atoms], dtype=np.float64)
    atom_tree = cKDTree(atom_coords)

    contacts_4a: Set[str] = set()
    contacts_6a: Set[str] = set()
    ligand_names: List[str] = []

    for name, l_coords in lig_sets:
        ligand_names.append(name)
        idx4 = atom_tree.query_ball_point(l_coords, r=4.0)
        idx6 = atom_tree.query_ball_point(l_coords, r=6.0)
        for sub in idx4:
            for i in sub:
                contacts_4a.add(atoms[i].residue_key)
        for sub in idx6:
            for i in sub:
                contacts_6a.add(atoms[i].residue_key)

    return contacts_4a, contacts_6a, ligand_names


# ---------------------------------------------------------------------------
# Unified Target Annotation Resolver
# ---------------------------------------------------------------------------

def resolve_target_annotations(
    pdb_id: str,
    atoms: Sequence[ProteinAtom],
    ref_ligand_pdb: str = "",
    raw_pdb_text: str = "",
    enable_online: bool = False,
    online_timeout: float = 2.5,
) -> TargetAnnotations:
    """Resolve M-CSA, UniProt, ASD2023, and co-crystal contact annotations for a protein target."""
    cache = load_offline_annotation_cache()
    pdb_u = (pdb_id or "").strip().upper()

    # Attempt to infer PDB ID from HEADER record if not explicitly provided
    if not pdb_u and raw_pdb_text:
        for line in raw_pdb_text.splitlines()[:10]:
            if line.startswith("HEADER") and len(line) >= 66:
                cand = line[62:66].strip().upper()
                if len(cand) == 4 and cand[0].isdigit():
                    pdb_u = cand
                    break

    ann = TargetAnnotations(pdb_id=pdb_u)
    entry = cache.get("entries_by_pdb", {}).get(pdb_u)

    if isinstance(entry, dict):
        ann.uniprot_id = str(entry.get("uniprot_id", ""))
        ann.protein_name = str(entry.get("protein_name", ""))
        ann.mcsa_id = str(entry.get("mcsa_id", ""))
        ann.oligomeric_cooperativity = bool(entry.get("oligomeric_cooperativity", False))
        for tok in entry.get("mcsa_catalytic_residues", []):
            rn = _parse_resnum(tok)
            if rn is not None:
                ann.mcsa_catalytic_resnums.add(rn)
                ann.mcsa_catalytic_labels[rn] = str(tok)
        for tok in entry.get("uniprot_binding_residues", []):
            rn = _parse_resnum(tok)
            if rn is not None:
                ann.uniprot_binding_resnums.add(rn)
                ann.uniprot_binding_labels[rn] = str(tok)
        ann.allosteric_sites = list(entry.get("allosteric_sites", []))
        ann.source = "offline_cache"
    else:
        ann.source = "unannotated_offline"

    if enable_online and pdb_u:
        up_id, on_mcsa, on_up, on_warn = _query_online_annotations(pdb_u, timeout=online_timeout)
        ann.warnings.extend(on_warn)
        if up_id and not ann.uniprot_id:
            ann.uniprot_id = up_id
        if on_mcsa or on_up:
            ann.mcsa_catalytic_resnums.update(on_mcsa)
            ann.uniprot_binding_resnums.update(on_up)
            ann.source = "offline_cache+online" if entry else "online_rcsb_uniprot"

    c4, c6, lig_names = extract_cocrystal_contacts(atoms, ref_ligand_pdb=ref_ligand_pdb, raw_pdb_text=raw_pdb_text)
    ann.cocrystal_contacts_4a = c4
    ann.cocrystal_contacts_6a = c6
    ann.cocrystal_ligand_names = lig_names

    return ann


# ---------------------------------------------------------------------------
# Per-Pocket Annotation Matching & Catalytic Propensity
# ---------------------------------------------------------------------------

def annotate_pocket_overlap(
    pocket_residues: Sequence[str],
    pocket_residue_names: Sequence[str],
    annotations: TargetAnnotations,
) -> Dict[str, Any]:
    """Compute M-CSA, UniProt, co-crystal, ASD2023 overlaps, catalytic propensity, and CHED triad."""
    res_set = set(pocket_residues)
    resnum_to_key: Dict[int, List[str]] = {}
    resnum_to_resname: Dict[int, str] = {}

    for key in pocket_residues:
        rn = _parse_resnum(key)
        if rn is not None:
            resnum_to_key.setdefault(rn, []).append(key)

    resnames_for_propensity: List[str] = []
    for label in pocket_residue_names:
        # Format like "A:LYS721" or "LYS721"
        body = label.split(":", 1)[1] if ":" in label else label
        m = re.match(r"^([A-Za-z]{3})(-?\d+)$", body.strip())
        if m:
            r3 = m.group(1).upper()
            rn = int(m.group(2))
            resnames_for_propensity.append(r3)
            resnum_to_resname[rn] = r3

    # M-CSA catalytic overlap
    mcsa_overlap: List[str] = []
    for rn in sorted(annotations.mcsa_catalytic_resnums):
        if rn in resnum_to_key:
            label = annotations.mcsa_catalytic_labels.get(rn, f"{resnum_to_resname.get(rn, 'RES')}{rn}")
            mcsa_overlap.append(label)

    # UniProt active/binding overlap
    uniprot_overlap: List[str] = []
    for rn in sorted(annotations.uniprot_binding_resnums):
        if rn in resnum_to_key:
            label = annotations.uniprot_binding_labels.get(rn, f"{resnum_to_resname.get(rn, 'RES')}{rn}")
            uniprot_overlap.append(label)

    # Co-crystal contact overlap (4 A direct + 6 A extended)
    cc_4a = sorted(res_set & annotations.cocrystal_contacts_4a)
    cc_6a = sorted(res_set & annotations.cocrystal_contacts_6a)

    # ASD2023 experimental allosteric site overlap
    best_asd_overlap: List[str] = []
    best_asd_source = ""
    best_asd_name = ""
    for site in annotations.allosteric_sites:
        site_resnums = {_parse_resnum(t): str(t) for t in site.get("residues", []) if _parse_resnum(t) is not None}
        hits = [label for rn, label in site_resnums.items() if rn in resnum_to_key]
        if len(hits) > len(best_asd_overlap):
            best_asd_overlap = hits
            best_asd_source = str(site.get("source", "ASD2023_experimental"))
            best_asd_name = str(site.get("site_name", "ASD2023 Allosteric Site"))

    # M-CSA catalytic amino acid propensity (mean across pocket residues)
    if resnames_for_propensity:
        prop_vals = [MCSA_CATALYTIC_PROPENSITY.get(r, 1.0) for r in resnames_for_propensity]
        propensity_mean = float(np.mean(prop_vals))
    else:
        propensity_mean = 1.0

    # CHED metal-coordination triad detection (Cys, His, Glu, Asp >= 3 residues)
    ched_count = sum(1 for r in resnames_for_propensity if r in CHED_METAL_RESNAMES)
    has_ched_triad = ched_count >= 3

    return {
        "mcsa_overlap": mcsa_overlap,
        "uniprot_overlap": uniprot_overlap,
        "co_crystal_overlap": cc_4a if cc_4a else cc_6a,
        "co_crystal_overlap_4a": cc_4a,
        "co_crystal_overlap_6a": cc_6a,
        "asd_overlap": best_asd_overlap,
        "asd_source": best_asd_source if len(best_asd_overlap) >= 3 else "",
        "asd_site_name": best_asd_name if len(best_asd_overlap) >= 3 else "",
        "catalytic_propensity_mean": round(propensity_mean, 3),
        "has_ched_triad": has_ched_triad,
        "ched_count": ched_count,
    }
