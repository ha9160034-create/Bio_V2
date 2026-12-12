"""
Pocket Detection Engines (P2Rank, fpocket, Consensus, and Pure-Python Alpha-Sphere).

Wiki References (Mandatory Traceability):
- wiki/binding-site-detection.md: Cavity detection paradigms, box volume guidelines, cofactor handling.
- wiki/fpocket-and-mdpocket.md: Voronoi/Delaunay alpha-sphere generation (3.0-6.0 A), APOL/POL typing
  (electronegativity < 2.8), 3-stage clustering (1.73 A -> 2.5 A -> 4.0 A, prune < 35 spheres),
  0.936 allosteric recall vs 0.983 orthosteric recall.
- wiki/leguilloux-2009-fpocket.md: Detailed Le Guilloux et al. (2009) alpha-sphere clustering,
  cofactor whitelist, and 5-descriptor PLS scoring framework.
- wiki/p2rank-pocket-detection.md: P2Rank CLI (`prank predict -f`), 10 A protrusion feature,
  6 A linear-decay w(d) = 1 - d/6 physicochemical projection, squared-score pocket ranking,
  and 100% orthosteric recall paired with fpocket allosteric coverage.
- wiki/allosteric-site-prediction.md: Guardrail against relying solely on 3D deep learning pocket
  finders for allosteric sites.
"""

from __future__ import annotations

import csv
import math
import os
import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import Delaunay, cKDTree


# ---------------------------------------------------------------------------
# Constants & Biophysical Tables
# ---------------------------------------------------------------------------

# Catalytic/prosthetic cofactors retained during pocket detection (fpocket convention).
# Organic small-molecule ligands (e.g. AQ4, STI, ATP analogs) and waters (HOH) are stripped.
WHITELISTED_COFACTORS: Set[str] = {
    "HEM", "HEC", "HEA", "FAD", "FMN", "PLP",
    "ZN", "MG", "MN", "FE", "FE2", "CA", "CU", "CO", "NI", "SF4", "FES",
}

WATER_RESNAMES: Set[str] = {"HOH", "WAT", "DOD", "SOL", "TIP", "TIP3"}

STANDARD_AA_3TO1: Dict[str, str] = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "HSD": "H",
    "HSE": "H", "HSP": "H", "HID": "H", "HIE": "H", "HIP": "H",
    "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "MSE": "M",
    "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
    "TYR": "Y", "VAL": "V",
}

AROMATIC_RESNAMES: Set[str] = {"PHE", "TYR", "TRP", "HIS", "HSD", "HSE", "HSP", "HID", "HIE", "HIP"}

# Pauling electronegativity for APOL (< 2.8, e.g. C/S) vs POL (>= 2.8, e.g. O/N)
PAULING_EN: Dict[str, float] = {
    "C": 2.55, "S": 2.58, "P": 2.19, "H": 2.20, "SE": 2.55,
    "N": 3.04, "O": 3.44, "F": 3.98, "CL": 3.16, "BR": 2.96, "I": 2.66,
    "ZN": 1.65, "MG": 1.31, "MN": 1.55, "FE": 1.83, "CA": 1.00, "CU": 1.90,
}

# Cache for external tool detection so repeated calls on Windows never re-spawn probes
_ENGINE_CACHE: Optional[Dict[str, object]] = None


# ---------------------------------------------------------------------------
# Internal Data Structures
# ---------------------------------------------------------------------------

@dataclass
class ProteinAtom:
    serial: int
    name: str
    resname: str
    chain: str
    resseq: int
    x: float
    y: float
    z: float
    element: str
    bfactor: float = 0.0
    is_hetatm: bool = False

    @property
    def residue_key(self) -> str:
        return f"{self.chain}:{self.resseq}"

    @property
    def residue_label(self) -> str:
        aa1 = STANDARD_AA_3TO1.get(self.resname, "X")
        return f"{self.chain}:{self.resname}{self.resseq}" if self.chain else f"{self.resname}{self.resseq}"

    @property
    def short_residue_code(self) -> str:
        aa1 = STANDARD_AA_3TO1.get(self.resname, "")
        return f"{aa1}{self.resseq}" if aa1 else f"{self.resname}{self.resseq}"


@dataclass
class RawPocket:
    pocket_id: str
    engine_used: str
    center: Tuple[float, float, float]
    sphere_coords: np.ndarray            # shape (K, 3)
    sphere_radii: np.ndarray             # shape (K,)
    sphere_is_apolar: np.ndarray         # shape (K,) bool
    atom_indices: np.ndarray             # indices into parsed heavy atoms
    residues: List[str]                  # e.g. ["A:721", "A:766", ...]
    residue_names: List[str]             # e.g. ["A:LYS721", "A:THR766", ...]
    protrusion_mean: float = 0.0
    ligandability_score: float = 0.0
    p2rank_score: Optional[float] = None
    p2rank_probability: Optional[float] = None
    fpocket_info: Dict[str, float] = field(default_factory=dict)
    warnings: List[str] = field(default_factory=list)


# ---------------------------------------------------------------------------
# PDB / PDBQT Parsing Utilities
# ---------------------------------------------------------------------------

def infer_element(atom_name: str, element_col: str) -> str:
    """Infer uppercase element symbol from PDB/PDBQT atom columns."""
    el = element_col.strip().upper()
    # Handle AutoDock PDBQT atom types (e.g. A -> C, NA -> N, OA -> O, SA -> S, HD -> H)
    pdbqt_map = {"A": "C", "NA": "N", "NS": "N", "OA": "O", "OS": "O", "SA": "S", "HD": "H", "HS": "H"}
    if el in pdbqt_map:
        return pdbqt_map[el]
    if el:
        el_alpha = re.sub(r"[^A-Z]", "", el)
        if el_alpha:
            return el_alpha[:2] if el_alpha in ("CL", "BR", "FE", "MG", "MN", "ZN", "CA", "CU", "SE") else el_alpha[0]
    cleaned = re.sub(r"^[0-9]+", "", atom_name.strip().upper())
    if not cleaned:
        return "C"
    if cleaned.startswith(("CL", "BR", "FE", "MG", "MN", "ZN", "CA", "CU", "SE")) and len(atom_name.strip()) <= 2:
        return cleaned[:2]
    return cleaned[0]


def is_hydrogen(atom_name: str, element: str) -> bool:
    """Return True if atom is hydrogen/deuterium."""
    el = element.upper()
    if el in ("H", "D", "HD", "HS"):
        return True
    name = atom_name.strip().upper()
    if name.startswith("H") or (len(name) >= 2 and name[0].isdigit() and name[1] == "H"):
        return True
    return False


def parse_protein_heavy_atoms(
    pdb_text: str,
    chain_id: Optional[str] = None,
    keep_cofactors: bool = True,
    first_model_only: bool = True,
) -> List[ProteinAtom]:
    """Parse protein heavy ATOM records (and optionally whitelisted catalytic cofactors).

    Strips waters (HOH/WAT), hydrogens, alternate conformations other than ''/'A',
    and non-cofactor HETATM ligands (such as AQ4, STI, etc.).
    """
    atoms: List[ProteinAtom] = []
    target_chain = chain_id.strip().upper() if chain_id and chain_id.strip() else None
    seen_model = False

    for line in pdb_text.splitlines():
        if first_model_only:
            if line.startswith("MODEL"):
                if seen_model:
                    break
                seen_model = True
                continue
            if line.startswith("ENDMDL") and seen_model:
                break

        rec = line[:6].strip()
        if rec not in ("ATOM", "HETATM"):
            continue
        if len(line) < 54:
            continue

        altloc = line[16].strip() if len(line) > 16 else ""
        if altloc not in ("", "A", "1"):
            continue

        resname = line[17:20].strip().upper()
        if resname in WATER_RESNAMES:
            continue

        is_het = rec == "HETATM"
        if is_het:
            if resname == "MSE":
                # Selenomethionine is a standard modified protein residue
                pass
            elif keep_cofactors and resname in WHITELISTED_COFACTORS:
                pass
            else:
                continue

        chain = line[21].strip().upper() if len(line) > 21 else "A"
        if not chain:
            chain = "A"
        if target_chain and chain != target_chain:
            continue

        atom_name = line[12:16].strip()
        element_col = line[76:78] if len(line) >= 78 else ""
        element = infer_element(atom_name, element_col)
        if is_hydrogen(atom_name, element):
            continue

        try:
            serial = int(line[6:11].strip() or len(atoms) + 1)
            resseq = int(line[22:26].strip())
            x = float(line[30:38].strip())
            y = float(line[38:46].strip())
            z = float(line[46:54].strip())
        except ValueError:
            continue

        try:
            bfactor = float(line[60:66].strip()) if len(line) >= 66 and line[60:66].strip() else 0.0
        except ValueError:
            bfactor = 0.0

        atoms.append(
            ProteinAtom(
                serial=serial,
                name=atom_name,
                resname=resname,
                chain=chain,
                resseq=resseq,
                x=x,
                y=y,
                z=z,
                element=element,
                bfactor=bfactor,
                is_hetatm=is_het,
            )
        )
    return atoms


def parse_ligand_heavy_coords(text: str, first_model_only: bool = True) -> np.ndarray:
    """Parse heavy-atom (x, y, z) coordinates from a PDB or AutoDock Vina PDBQT block."""
    coords: List[Tuple[float, float, float]] = []
    if not text or not text.strip():
        return np.empty((0, 3), dtype=np.float64)

    in_model = False
    has_model_tag = False
    for line in text.splitlines():
        if line.startswith("MODEL"):
            if first_model_only and has_model_tag:
                break
            has_model_tag = True
            in_model = True
            continue
        if line.startswith("ENDMDL"):
            if first_model_only and in_model:
                break
            in_model = False
            continue
        rec = line[:6].strip()
        if rec not in ("ATOM", "HETATM"):
            continue
        if len(line) < 54:
            continue
        resname = line[17:20].strip().upper()
        if resname in WATER_RESNAMES:
            continue
        atom_name = line[12:16].strip()
        # PDBQT stores atom type in columns 77-79; PDB stores element in 76-78
        element_col = line[76:79] if len(line) >= 78 else ""
        element = infer_element(atom_name, element_col)
        if is_hydrogen(atom_name, element):
            continue
        try:
            x = float(line[30:38].strip())
            y = float(line[38:46].strip())
            z = float(line[46:54].strip())
        except ValueError:
            continue
        coords.append((x, y, z))

    if not coords:
        return np.empty((0, 3), dtype=np.float64)
    return np.asarray(coords, dtype=np.float64)


def extract_pdb_hetatm_ligands(pdb_text: str) -> Dict[str, np.ndarray]:
    """Extract non-water, non-cofactor HETATM ligand coordinates grouped by (resname, chain, resseq)."""
    grouped: Dict[str, List[Tuple[float, float, float]]] = {}
    for line in pdb_text.splitlines():
        if not line.startswith("HETATM") or len(line) < 54:
            continue
        resname = line[17:20].strip().upper()
        if resname in WATER_RESNAMES or resname in WHITELISTED_COFACTORS or resname == "MSE":
            continue
        atom_name = line[12:16].strip()
        element_col = line[76:78] if len(line) >= 78 else ""
        element = infer_element(atom_name, element_col)
        if is_hydrogen(atom_name, element):
            continue
        chain = (line[21].strip().upper() if len(line) > 21 else "A") or "A"
        resseq = line[22:26].strip()
        try:
            x = float(line[30:38].strip())
            y = float(line[38:46].strip())
            z = float(line[46:54].strip())
        except ValueError:
            continue
        key = f"{resname}:{chain}:{resseq}"
        grouped.setdefault(key, []).append((x, y, z))

    return {
        k: np.asarray(v, dtype=np.float64)
        for k, v in grouped.items()
        if len(v) >= 5  # ignore stray buffer ions / single atoms
    }


# ---------------------------------------------------------------------------
# External Engine Auto-Detection (Windows-safe, cached)
# ---------------------------------------------------------------------------

def _probe_wsl_command(cmd: str, timeout: float = 1.5) -> bool:
    """Safely test whether a binary is installed inside WSL without hanging Windows."""
    if os.name != "nt":
        return False
    wsl = shutil.which("wsl")
    if not wsl:
        return False
    try:
        res = subprocess.run(
            [wsl, "which", cmd],
            capture_output=True,
            text=True,
            timeout=timeout,
            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0),
        )
        return res.returncode == 0 and bool(res.stdout.strip())
    except Exception:
        return False


def detect_available_engines(force_refresh: bool = False) -> Dict[str, bool]:
    """Auto-detect P2Rank (`prank` + Java), `fpocket` (native or WSL), and Pure-Python fallback."""
    global _ENGINE_CACHE
    if _ENGINE_CACHE is not None and not force_refresh:
        return dict(_ENGINE_CACHE["engines"])  # type: ignore[index]

    java_bin = shutil.which("java")
    prank_bin = shutil.which("prank") or shutil.which("p2rank")
    if not prank_bin:
        p2rank_home = os.environ.get("P2RANK_HOME", "").strip()
        if p2rank_home:
            for candidate in ("prank.bat", "prank", "prank.sh"):
                cand_path = Path(p2rank_home) / candidate
                if cand_path.exists():
                    prank_bin = str(cand_path)
                    break

    p2rank_ok = bool(prank_bin and java_bin)

    fpocket_bin = shutil.which("fpocket")
    fpocket_wsl = False
    if not fpocket_bin:
        fpocket_wsl = _probe_wsl_command("fpocket")
    fpocket_ok = bool(fpocket_bin or fpocket_wsl)

    engines = {
        "P2Rank": p2rank_ok,
        "fpocket": fpocket_ok,
        "PurePython-AlphaSphere": True,
    }
    _ENGINE_CACHE = {
        "engines": engines,
        "prank_bin": prank_bin,
        "fpocket_bin": fpocket_bin,
        "fpocket_wsl": fpocket_wsl,
    }
    return dict(engines)


# ---------------------------------------------------------------------------
# External Subprocess Wrappers (P2Rank & fpocket)
# ---------------------------------------------------------------------------

def _windows_to_wsl_path(path: Path) -> str:
    resolved = str(path.resolve())
    if len(resolved) >= 2 and resolved[1] == ":":
        drive = resolved[0].lower()
        rest = resolved[2:].replace("\\", "/")
        return f"/mnt/{drive}{rest}"
    return resolved.replace("\\", "/")


def run_p2rank_cli(
    pdb_path: Path,
    atoms: Sequence[ProteinAtom],
    timeout: float = 45.0,
) -> Tuple[List[RawPocket], List[str]]:
    """Run external P2Rank (`prank predict -f`) when installed and parse predictions CSV."""
    detect_available_engines()
    prank_bin = _ENGINE_CACHE.get("prank_bin") if _ENGINE_CACHE else None  # type: ignore[union-attr]
    if not prank_bin:
        return [], []

    warnings: List[str] = []
    coords = np.array([[a.x, a.y, a.z] for a in atoms], dtype=np.float64)
    tree = cKDTree(coords) if len(coords) else None

    with tempfile.TemporaryDirectory(prefix="biov2_p2rank_") as tmpdir:
        out_dir = Path(tmpdir)
        cmd = [str(prank_bin), "predict", "-f", str(pdb_path), "-o", str(out_dir)]
        try:
            proc = subprocess.run(
                cmd,
                capture_output=True,
                text=True,
                timeout=timeout,
                creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0) if os.name == "nt" else 0,
            )
            if proc.returncode != 0:
                warnings.append(f"P2Rank CLI returned exit code {proc.returncode}; falling back.")
                return [], warnings
        except Exception as exc:
            warnings.append(f"P2Rank CLI failed ({exc}); falling back.")
            return [], warnings

        pred_csv = out_dir / f"{pdb_path.name}_predictions.csv"
        if not pred_csv.exists():
            matches = list(out_dir.glob("*_predictions.csv"))
            if not matches:
                warnings.append("P2Rank produced no predictions CSV; falling back.")
                return [], warnings
            pred_csv = matches[0]

        pockets: List[RawPocket] = []
        with pred_csv.open("r", encoding="utf-8", errors="ignore") as fh:
            reader = csv.DictReader(fh)
            for idx, row in enumerate(reader, start=1):
                clean_row = {k.strip(): (v.strip() if isinstance(v, str) else "") for k, v in row.items() if k}
                try:
                    cx = float(clean_row.get("center_x", 0.0))
                    cy = float(clean_row.get("center_y", 0.0))
                    cz = float(clean_row.get("center_z", 0.0))
                    score = float(clean_row.get("score", 0.0))
                    prob = float(clean_row.get("probability", 0.0))
                except ValueError:
                    continue

                res_tokens = [tok for tok in clean_row.get("residue_ids", "").split() if tok]
                residues: List[str] = []
                res_set: Set[str] = set()
                for tok in res_tokens:
                    if "_" in tok:
                        ch, rnum = tok.split("_", 1)
                        key = f"{ch.upper()}:{rnum}"
                    else:
                        key = f"A:{tok}"
                    if key not in res_set:
                        res_set.add(key)
                        residues.append(key)

                atom_indices = np.array(
                    [i for i, a in enumerate(atoms) if a.residue_key in res_set],
                    dtype=np.int64,
                )
                if len(atom_indices) == 0 and tree is not None:
                    atom_indices = np.asarray(tree.query_ball_point([cx, cy, cz], 8.0), dtype=np.int64)
                    residues = sorted({atoms[i].residue_key for i in atom_indices})

                res_names = sorted({atoms[i].residue_label for i in atom_indices})
                # P2Rank emits SAS centers rather than alpha spheres; synthesize anchor sphere
                center_arr = np.array([[cx, cy, cz]], dtype=np.float64)
                pockets.append(
                    RawPocket(
                        pocket_id=f"P2R_{idx}",
                        engine_used="P2Rank",
                        center=(cx, cy, cz),
                        sphere_coords=center_arr,
                        sphere_radii=np.array([4.0], dtype=np.float64),
                        sphere_is_apolar=np.array([True], dtype=bool),
                        atom_indices=atom_indices,
                        residues=residues,
                        residue_names=res_names,
                        ligandability_score=score,
                        p2rank_score=score,
                        p2rank_probability=prob,
                    )
                )
        return pockets, warnings


def run_fpocket_cli(
    pdb_path: Path,
    atoms: Sequence[ProteinAtom],
    timeout: float = 45.0,
) -> Tuple[List[RawPocket], List[str]]:
    """Run external `fpocket -f` (native or via WSL) and parse info + alpha-sphere PQR/PDB."""
    detect_available_engines()
    fpocket_bin = _ENGINE_CACHE.get("fpocket_bin") if _ENGINE_CACHE else None  # type: ignore[union-attr]
    fpocket_wsl = bool(_ENGINE_CACHE.get("fpocket_wsl")) if _ENGINE_CACHE else False  # type: ignore[union-attr]
    if not fpocket_bin and not fpocket_wsl:
        return [], []

    warnings: List[str] = []
    coords = np.array([[a.x, a.y, a.z] for a in atoms], dtype=np.float64)
    tree = cKDTree(coords) if len(coords) else None

    with tempfile.TemporaryDirectory(prefix="biov2_fpocket_") as tmpdir:
        work_pdb = Path(tmpdir) / pdb_path.name
        shutil.copy2(pdb_path, work_pdb)
        if fpocket_bin:
            cmd = [str(fpocket_bin), "-f", str(work_pdb)]
        else:
            cmd = ["wsl", "fpocket", "-f", _windows_to_wsl_path(work_pdb)]

        try:
            proc = subprocess.run(
                cmd,
                capture_output=True,
                text=True,
                timeout=timeout,
                creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0) if os.name == "nt" else 0,
            )
            if proc.returncode != 0:
                warnings.append(f"fpocket CLI exited with code {proc.returncode}; falling back.")
                return [], warnings
        except Exception as exc:
            warnings.append(f"fpocket CLI failed ({exc}); falling back.")
            return [], warnings

        out_dir = Path(tmpdir) / f"{work_pdb.stem}_out"
        info_path = out_dir / f"{work_pdb.stem}_info.txt"
        pockets_dir = out_dir / "pockets"
        if not info_path.exists():
            warnings.append("fpocket produced no info.txt; falling back.")
            return [], warnings

        info_by_idx: Dict[int, Dict[str, float]] = {}
        cur_idx: Optional[int] = None
        for line in info_path.read_text(encoding="utf-8", errors="ignore").splitlines():
            m = re.match(r"^\s*Pocket\s+(\d+)\s*:", line)
            if m:
                cur_idx = int(m.group(1))
                info_by_idx[cur_idx] = {}
                continue
            if cur_idx is not None and ":" in line:
                k, v = line.split(":", 1)
                try:
                    info_by_idx[cur_idx][k.strip().lower()] = float(v.strip())
                except ValueError:
                    pass

        pockets: List[RawPocket] = []
        for idx in sorted(info_by_idx.keys()):
            vert_pqr = pockets_dir / f"pocket{idx}_vert.pqr"
            atm_pdb = pockets_dir / f"pocket{idx}_atm.pdb"
            s_coords: List[Tuple[float, float, float]] = []
            s_radii: List[float] = []
            s_apol: List[bool] = []
            if vert_pqr.exists():
                for line in vert_pqr.read_text(encoding="utf-8", errors="ignore").splitlines():
                    if not line.startswith("ATOM") or len(line) < 54:
                        continue
                    atom_name = line[12:16].strip().upper()
                    parts = line.split()
                    try:
                        x = float(line[30:38].strip())
                        y = float(line[38:46].strip())
                        z = float(line[46:54].strip())
                        rad = float(parts[-1]) if len(parts) >= 9 else 4.0
                    except ValueError:
                        continue
                    s_coords.append((x, y, z))
                    s_radii.append(rad)
                    s_apol.append("APOL" in atom_name)

            if not s_coords:
                continue
            s_coords_arr = np.asarray(s_coords, dtype=np.float64)
            s_radii_arr = np.asarray(s_radii, dtype=np.float64)
            s_apol_arr = np.asarray(s_apol, dtype=bool)
            center = tuple(float(v) for v in s_coords_arr.mean(axis=0))

            res_set: Set[str] = set()
            if atm_pdb.exists():
                for line in atm_pdb.read_text(encoding="utf-8", errors="ignore").splitlines():
                    if line.startswith(("ATOM", "HETATM")) and len(line) >= 26:
                        ch = (line[21].strip().upper() or "A")
                        rseq = line[22:26].strip()
                        if rseq:
                            res_set.add(f"{ch}:{rseq}")

            atom_indices = np.array(
                [i for i, a in enumerate(atoms) if a.residue_key in res_set],
                dtype=np.int64,
            )
            if len(atom_indices) == 0 and tree is not None:
                near = tree.query_ball_point(s_coords_arr, 5.0)
                idx_set = {int(i) for sub in near for i in sub}
                atom_indices = np.array(sorted(idx_set), dtype=np.int64)
                res_set = {atoms[i].residue_key for i in atom_indices}

            info = info_by_idx[idx]
            pockets.append(
                RawPocket(
                    pocket_id=f"FP_{idx}",
                    engine_used="fpocket",
                    center=center,
                    sphere_coords=s_coords_arr,
                    sphere_radii=s_radii_arr,
                    sphere_is_apolar=s_apol_arr,
                    atom_indices=atom_indices,
                    residues=sorted(res_set),
                    residue_names=sorted({atoms[i].residue_label for i in atom_indices}),
                    ligandability_score=float(info.get("score", 0.0)),
                    fpocket_info=info,
                )
            )
        return pockets, warnings


def merge_p2rank_fpocket_consensus(
    p2rank_pockets: List[RawPocket],
    fpocket_pockets: List[RawPocket],
) -> List[RawPocket]:
    """Merge P2Rank (high orthosteric precision) with fpocket (high allosteric recall & volumes)."""
    if not p2rank_pockets:
        return fpocket_pockets
    if not fpocket_pockets:
        return p2rank_pockets

    matched_fp: Set[int] = set()
    merged: List[RawPocket] = []

    for p2 in p2rank_pockets:
        p2_res = set(p2.residues)
        p2_c = np.asarray(p2.center, dtype=np.float64)
        best_j = -1
        best_metric = -1.0
        for j, fp in enumerate(fpocket_pockets):
            if j in matched_fp:
                continue
            dist = float(np.linalg.norm(p2_c - np.asarray(fp.center, dtype=np.float64)))
            fp_res = set(fp.residues)
            jaccard = len(p2_res & fp_res) / max(1, len(p2_res | fp_res))
            if dist <= 6.0 or jaccard >= 0.25:
                metric = jaccard + max(0.0, (6.0 - dist) / 6.0)
                if metric > best_metric:
                    best_metric = metric
                    best_j = j

        if best_j >= 0:
            matched_fp.add(best_j)
            fp = fpocket_pockets[best_j]
            combined_res = sorted(set(fp.residues) | p2_res)
            combined_names = sorted(set(fp.residue_names) | set(p2.residue_names))
            combined_atoms = np.unique(np.concatenate([fp.atom_indices, p2.atom_indices]))
            merged.append(
                RawPocket(
                    pocket_id=f"CONS_{len(merged) + 1}",
                    engine_used="P2Rank+fpocket",
                    center=fp.center,
                    sphere_coords=fp.sphere_coords,
                    sphere_radii=fp.sphere_radii,
                    sphere_is_apolar=fp.sphere_is_apolar,
                    atom_indices=combined_atoms,
                    residues=combined_res,
                    residue_names=combined_names,
                    protrusion_mean=fp.protrusion_mean,
                    ligandability_score=float(p2.ligandability_score + max(0.0, fp.ligandability_score)),
                    p2rank_score=p2.p2rank_score,
                    p2rank_probability=p2.p2rank_probability,
                    fpocket_info=fp.fpocket_info,
                )
            )
        else:
            p2.pocket_id = f"P2R_{len(merged) + 1}"
            merged.append(p2)

    # Preserve unmatched fpocket cavities so allosteric recall (0.936) is never lost
    for j, fp in enumerate(fpocket_pockets):
        if j not in matched_fp:
            fp.pocket_id = f"FP_{len(merged) + 1}"
            merged.append(fp)

    merged.sort(key=lambda p: (p.p2rank_score or 0.0) * 2.0 + p.ligandability_score, reverse=True)
    return merged


# ---------------------------------------------------------------------------
# Pure-Python Voronoi/Delaunay Alpha-Sphere + P2Rank Protrusion Engine
# ---------------------------------------------------------------------------

def compute_alpha_spheres(
    coords: np.ndarray,
    atom_en: np.ndarray,
    r_min: float = 3.0,
    r_max: float = 6.0,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute Voronoi/Delaunay circumspheres filtered strictly to r_min <= R <= r_max (3.0-6.0 A).

    Returns:
        centers: (K, 3) float64 alpha-sphere centers
        radii: (K,) float64 alpha-sphere radii
        is_apolar: (K,) bool (True if >= 3 contacting atoms have electronegativity < 2.8)
        simplices_kept: (K, 4) int64 atom indices of the 4 contacting heavy atoms
        neighbors_kept: (K, 4) int64 original Delaunay simplex neighbor indices
        kept_orig_idx: (K,) int64 original simplex indices in Delaunay triangulation
    """
    if len(coords) < 4:
        empty3 = np.empty((0, 3), dtype=np.float64)
        empty1 = np.empty((0,), dtype=np.float64)
        emptyb = np.empty((0,), dtype=bool)
        empty4 = np.empty((0, 4), dtype=np.int64)
        emptyi = np.empty((0,), dtype=np.int64)
        return empty3, empty1, emptyb, empty4, empty4, emptyi

    tri = Delaunay(coords)
    simplices = tri.simplices  # (M, 4)
    p0 = coords[simplices[:, 0]]
    d1 = coords[simplices[:, 1]] - p0
    d2 = coords[simplices[:, 2]] - p0
    d3 = coords[simplices[:, 3]] - p0

    # Assemble A (M, 3, 3) and rhs b (M, 3) for 2 * A @ u = [||d1||^2, ||d2||^2, ||d3||^2]
    A = np.stack([d1, d2, d3], axis=1)
    det = np.linalg.det(A)
    valid_det = np.abs(det) > 1e-5
    if not np.any(valid_det):
        empty3 = np.empty((0, 3), dtype=np.float64)
        empty1 = np.empty((0,), dtype=np.float64)
        emptyb = np.empty((0,), dtype=bool)
        empty4 = np.empty((0, 4), dtype=np.int64)
        emptyi = np.empty((0,), dtype=np.int64)
        return empty3, empty1, emptyb, empty4, empty4, emptyi

    valid_indices = np.nonzero(valid_det)[0]
    A_v = A[valid_indices]
    b_v = 0.5 * np.einsum("mij,mij->mi", A_v, A_v)
    u_v = np.linalg.solve(A_v, b_v[..., None])[..., 0]
    radii_v = np.linalg.norm(u_v, axis=1)

    r_mask = (radii_v >= r_min) & (radii_v <= r_max)
    kept_local = np.nonzero(r_mask)[0]
    if len(kept_local) == 0:
        empty3 = np.empty((0, 3), dtype=np.float64)
        empty1 = np.empty((0,), dtype=np.float64)
        emptyb = np.empty((0,), dtype=bool)
        empty4 = np.empty((0, 4), dtype=np.int64)
        emptyi = np.empty((0,), dtype=np.int64)
        return empty3, empty1, emptyb, empty4, empty4, emptyi

    kept_orig = valid_indices[kept_local]
    centers = p0[kept_orig] + u_v[kept_local]
    radii = radii_v[kept_local]
    simplices_kept = simplices[kept_orig].astype(np.int64)
    neighbors_kept = tri.neighbors[kept_orig].astype(np.int64)

    # Polarity typing per Le Guilloux et al. (2009):
    # APOL if >= 3 contacting atoms have electronegativity < 2.8 (C, S); POL if >= 2 O/N atoms.
    en_quad = atom_en[simplices_kept]  # (K, 4)
    apolar_atom_count = np.sum(en_quad < 2.8, axis=1)
    is_apolar = apolar_atom_count >= 3

    return centers, radii, is_apolar, simplices_kept, neighbors_kept, kept_orig


def _cluster_alpha_spheres_3stage(
    centers: np.ndarray,
    neighbors_kept: np.ndarray,
    kept_orig: np.ndarray,
    n_total_simplices: int,
    stage1_dist: float = 1.73,
    stage2_bary_dist: float = 2.5,
    stage3_ml_dist: float = 4.0,
    stage3_min_links: int = 3,
    min_spheres: int = 35,
) -> Tuple[List[np.ndarray], List[str]]:
    """Run fpocket's 3-stage clustering (1.73 A -> 2.5 A barycenter -> 4.0 A multiple-linkage) + pruning."""
    k = len(centers)
    warnings: List[str] = []
    if k == 0:
        return [], ["No alpha spheres found within the 3.0-6.0 A radius filter."]

    # --- Stage 1: Voronoi-connected vertices within 1.73 A ---
    orig_to_local = np.full(n_total_simplices, -1, dtype=np.int64)
    orig_to_local[kept_orig] = np.arange(k, dtype=np.int64)

    src_list: List[np.ndarray] = []
    dst_list: List[np.ndarray] = []
    for col in range(4):
        nbr_orig = neighbors_kept[:, col]
        valid = nbr_orig >= 0
        src = np.nonzero(valid)[0]
        dst = orig_to_local[nbr_orig[valid]]
        keep = (dst >= 0) & (src < dst)
        if np.any(keep):
            s_idx = src[keep]
            d_idx = dst[keep]
            dists = np.linalg.norm(centers[s_idx] - centers[d_idx], axis=1)
            close = dists <= stage1_dist
            if np.any(close):
                src_list.append(s_idx[close])
                dst_list.append(d_idx[close])

    if src_list:
        rows = np.concatenate(src_list)
        cols = np.concatenate(dst_list)
        graph1 = csr_matrix(
            (np.ones(len(rows), dtype=np.int8), (rows, cols)),
            shape=(k, k),
        )
        n_comp1, labels1 = connected_components(graph1, directed=False)
    else:
        n_comp1 = k
        labels1 = np.arange(k, dtype=np.int64)

    # Remove single-sphere clusters per Le Guilloux et al. (2009) Step 1
    counts1 = np.bincount(labels1, minlength=n_comp1)
    valid_c1 = np.nonzero(counts1 >= 2)[0]
    if len(valid_c1) == 0:
        # Fallback: keep all if every Voronoi pair > 1.73 A (rare sparse input)
        valid_c1 = np.arange(n_comp1)

    clusters1: List[np.ndarray] = []
    barycenters1 = np.zeros((len(valid_c1), 3), dtype=np.float64)
    # Group indices by label efficiently via argsort
    order1 = np.argsort(labels1, kind="mergesort")
    sorted_l1 = labels1[order1]
    splits1 = np.searchsorted(sorted_l1, np.arange(n_comp1 + 1))
    for new_id, old_id in enumerate(valid_c1):
        members = order1[splits1[old_id]:splits1[old_id + 1]]
        clusters1.append(members)
        barycenters1[new_id] = centers[members].mean(axis=0)

    # --- Stage 2: Merge clusters whose barycenters are within 2.5 A ---
    n1 = len(clusters1)
    if n1 > 1:
        bary_tree = cKDTree(barycenters1)
        bary_pairs = bary_tree.query_pairs(r=stage2_bary_dist, output_type="ndarray")
        if len(bary_pairs) > 0:
            graph2 = csr_matrix(
                (np.ones(len(bary_pairs), dtype=np.int8), (bary_pairs[:, 0], bary_pairs[:, 1])),
                shape=(n1, n1),
            )
            n_comp2, labels2 = connected_components(graph2, directed=False)
        else:
            n_comp2 = n1
            labels2 = np.arange(n1, dtype=np.int64)
    else:
        n_comp2 = n1
        labels2 = np.arange(n1, dtype=np.int64)

    clusters2: List[np.ndarray] = []
    sphere_to_c2 = np.full(k, -1, dtype=np.int64)
    for c2_id in range(n_comp2):
        part_ids = np.nonzero(labels2 == c2_id)[0]
        members = np.concatenate([clusters1[p] for p in part_ids])
        clusters2.append(members)
        sphere_to_c2[members] = c2_id

    # --- Stage 3: Multiple-linkage merging within 4.0 A ---
    # Require >= stage3_min_links DISTINCT spheres on EACH side within 4.0 A to prevent
    # single-sphere surface bridging into giant non-physical mega-clusters.
    n2 = len(clusters2)
    active_spheres = np.nonzero(sphere_to_c2 >= 0)[0]
    if n2 > 1 and len(active_spheres) > 1:
        active_coords = centers[active_spheres]
        active_cids = sphere_to_c2[active_spheres]
        stree = cKDTree(active_coords)
        pairs = stree.query_pairs(r=stage3_ml_dist, output_type="ndarray")
        if len(pairs) > 0:
            ca = active_cids[pairs[:, 0]]
            cb = active_cids[pairs[:, 1]]
            diff = ca != cb
            if np.any(diff):
                p0 = pairs[diff, 0]
                p1 = pairs[diff, 1]
                ca_d = ca[diff]
                cb_d = cb[diff]
                lo_c = np.minimum(ca_d, cb_d)
                hi_c = np.maximum(ca_d, cb_d)
                # Track distinct sphere indices participating from lo_c and hi_c
                s_lo = np.where(ca_d <= cb_d, p0, p1)
                s_hi = np.where(ca_d <= cb_d, p1, p0)
                pair_keys = lo_c.astype(np.int64) * n2 + hi_c.astype(np.int64)

                # Count distinct spheres per cluster pair on each side
                uniq_lo = np.unique(np.stack([pair_keys, s_lo], axis=1), axis=0)
                uniq_hi = np.unique(np.stack([pair_keys, s_hi], axis=1), axis=0)
                k_lo, cnt_lo = np.unique(uniq_lo[:, 0], return_counts=True)
                k_hi, cnt_hi = np.unique(uniq_hi[:, 0], return_counts=True)
                lo_map = dict(zip(k_lo.tolist(), cnt_lo.tolist()))
                hi_map = dict(zip(k_hi.tolist(), cnt_hi.tolist()))

                e_lo_list: List[int] = []
                e_hi_list: List[int] = []
                for pk, c_left in lo_map.items():
                    c_right = hi_map.get(pk, 0)
                    if c_left >= stage3_min_links and c_right >= stage3_min_links:
                        c_a = int(pk // n2)
                        c_b = int(pk % n2)
                        # Guard against chaining two already huge cavities (> 250 spheres combined)
                        # unless strongly mutually linked (>= 8 distinct spheres each side)
                        if (len(clusters2[c_a]) + len(clusters2[c_b]) <= 260) or (c_left >= 8 and c_right >= 8):
                            e_lo_list.append(c_a)
                            e_hi_list.append(c_b)

                if e_lo_list:
                    graph3 = csr_matrix(
                        (np.ones(len(e_lo_list), dtype=np.int8), (e_lo_list, e_hi_list)),
                        shape=(n2, n2),
                    )
                    n_comp3, labels3 = connected_components(graph3, directed=False)
                else:
                    n_comp3 = n2
                    labels3 = np.arange(n2, dtype=np.int64)
            else:
                n_comp3 = n2
                labels3 = np.arange(n2, dtype=np.int64)
        else:
            n_comp3 = n2
            labels3 = np.arange(n2, dtype=np.int64)
    else:
        n_comp3 = n2
        labels3 = np.arange(n2, dtype=np.int64)

    clusters3: List[np.ndarray] = []
    for c3_id in range(n_comp3):
        part_ids = np.nonzero(labels3 == c3_id)[0]
        members = np.concatenate([clusters2[p] for p in part_ids])
        clusters3.append(members)

    # --- Stage 4: Prune clusters with < 35 alpha spheres (graceful fallback if none survive) ---
    kept = [c for c in clusters3 if len(c) >= min_spheres]
    if not kept and clusters3:
        fallback_min = max(10, min(20, max(len(c) for c in clusters3)))
        kept = [c for c in clusters3 if len(c) >= fallback_min]
        if not kept:
            kept = sorted(clusters3, key=len, reverse=True)[:5]
        warnings.append(
            f"Zero clusters reached the canonical fpocket >= {min_spheres} alpha-sphere threshold; "
            f"applied graceful fallback threshold (>= {fallback_min} spheres) for small/shallow cavities."
        )

    return kept, warnings


def _compute_p2rank_sphere_scores(
    sphere_coords: np.ndarray,
    atom_coords: np.ndarray,
    atoms: Sequence[ProteinAtom],
) -> Tuple[np.ndarray, np.ndarray]:
    """Compute P2Rank-style 10 A protrusion and 6 A linear-decay w(d)=1-d/6 ligandability scores.

    Per wiki/p2rank-pocket-detection.md:
    - Protrusion: number of protein heavy atoms within a 10 A sphere around each point.
    - 6 A physicochemical projection: linear distance decay w(d) = 1 - d/6 over hydrophobic (C/S),
      aromatic (PHE/TYR/TRP/HIS), and H-bond donor/acceptor (N/O) atoms.
    """
    n_spheres = len(sphere_coords)
    if n_spheres == 0 or len(atom_coords) == 0:
        return np.zeros(n_spheres, dtype=np.float64), np.zeros(n_spheres, dtype=np.float64)

    atom_tree = cKDTree(atom_coords)
    # 10 A protrusion (fast C batch count)
    protrusion = np.asarray(
        atom_tree.query_ball_point(sphere_coords, r=10.0, return_length=True),
        dtype=np.float64,
    )

    # Per-atom chemical weights for 6 A linear-decay projection
    is_hydrophobic = np.array([a.element in ("C", "S") for a in atoms], dtype=np.float64)
    is_hbond = np.array([a.element in ("N", "O") for a in atoms], dtype=np.float64)
    is_aromatic = np.array([a.resname in AROMATIC_RESNAMES and a.element == "C" for a in atoms], dtype=np.float64)
    atom_chem_weight = 0.55 * is_hydrophobic + 0.35 * is_hbond + 0.45 * is_aromatic

    # Sparse distance matrix between spheres and atoms within 6.0 A (vectorized C KDTree)
    sphere_tree = cKDTree(sphere_coords)
    sdm = sphere_tree.sparse_distance_matrix(atom_tree, max_distance=6.0, output_type="coo_matrix")
    if sdm.nnz > 0:
        decay = np.maximum(0.0, 1.0 - sdm.data / 6.0)
        contrib = decay * atom_chem_weight[sdm.col]
        chem_6a = np.bincount(sdm.row, weights=contrib, minlength=n_spheres)
    else:
        chem_6a = np.zeros(n_spheres, dtype=np.float64)

    # Combine normalized protrusion (most predictive single feature in P2Rank) + 6 A chemical score
    # Typical buried ATP cleft has protrusion ~ 110-200 atoms within 10 A; exposed surface ~ 40-80.
    prot_norm = np.clip((protrusion - 55.0) / 110.0, 0.0, 1.5)
    chem_norm = np.clip(chem_6a / 18.0, 0.0, 1.5)
    point_score = 1.0 / (1.0 + np.exp(-(2.2 * prot_norm + 1.4 * chem_norm - 2.1)))
    return protrusion, point_score


def detect_pockets_pure_python(
    atoms: Sequence[ProteinAtom],
    r_min: float = 3.0,
    r_max: float = 6.0,
    min_spheres: int = 35,
    max_pockets: int = 25,
) -> Tuple[List[RawPocket], List[str]]:
    """Pure-Python Voronoi/Delaunay alpha-sphere + P2Rank protrusion pocket detector."""
    warnings: List[str] = []
    if len(atoms) < 10:
        return [], ["Too few heavy protein atoms (< 10) for pocket detection."]

    coords = np.array([[a.x, a.y, a.z] for a in atoms], dtype=np.float64)
    atom_en = np.array([PAULING_EN.get(a.element, 2.55) for a in atoms], dtype=np.float64)

    centers, radii, is_apolar, simplices_kept, neighbors_kept, kept_orig = compute_alpha_spheres(
        coords, atom_en, r_min=r_min, r_max=r_max
    )
    if len(centers) == 0:
        return [], ["Delaunay alpha-sphere filtering (3.0-6.0 A) yielded zero candidate spheres."]

    # Filter exposed exterior surface-crust spheres using 10 A protrusion (P2Rank buriedness)
    # before clustering so adjacent concave pockets are not merged via shallow outer shells.
    atom_tree = cKDTree(coords)
    raw_protrusion = np.asarray(
        atom_tree.query_ball_point(centers, r=10.0, return_length=True),
        dtype=np.float64,
    )
    min_buried_atoms = 92.0 if len(atoms) >= 500 else max(25.0, len(atoms) * 0.15)
    buried_mask = raw_protrusion >= min_buried_atoms
    if int(np.sum(buried_mask)) < min_spheres:
        buried_mask = raw_protrusion >= max(20.0, min_buried_atoms * 0.6)
    if np.any(buried_mask):
        centers = centers[buried_mask]
        radii = radii[buried_mask]
        is_apolar = is_apolar[buried_mask]
        simplices_kept = simplices_kept[buried_mask]
        neighbors_kept = neighbors_kept[buried_mask]
        kept_orig = kept_orig[buried_mask]

    # Total simplices upper bound needed for index map
    n_total_simplices = int(max(int(kept_orig.max()), int(neighbors_kept.max()))) + 1

    clusters, cluster_warnings = _cluster_alpha_spheres_3stage(
        centers=centers,
        neighbors_kept=neighbors_kept,
        kept_orig=kept_orig,
        n_total_simplices=n_total_simplices,
        min_spheres=min_spheres,
    )
    warnings.extend(cluster_warnings)
    if not clusters:
        return [], warnings

    # Compute P2Rank-style 10 A protrusion & 6 A linear-decay ligandability only on kept spheres
    kept_sphere_idx = np.unique(np.concatenate(clusters))
    sub_protrusion, sub_point_score = _compute_p2rank_sphere_scores(
        centers[kept_sphere_idx], coords, atoms
    )
    full_protrusion = np.zeros(len(centers), dtype=np.float64)
    full_point_score = np.zeros(len(centers), dtype=np.float64)
    full_protrusion[kept_sphere_idx] = sub_protrusion
    full_point_score[kept_sphere_idx] = sub_point_score

    raw_pockets: List[RawPocket] = []
    for idx, member_spheres in enumerate(clusters, start=1):
        s_coords = centers[member_spheres]
        s_radii = radii[member_spheres]
        s_apol = is_apolar[member_spheres]
        s_prot = full_protrusion[member_spheres]
        s_scores = full_point_score[member_spheres]

        # Contacting heavy atoms from the 4 vertices of each alpha sphere
        atom_idx = np.unique(simplices_kept[member_spheres].ravel())
        res_keys = sorted({atoms[i].residue_key for i in atom_idx})
        res_names = sorted({atoms[i].residue_label for i in atom_idx})

        # Exclude pure exterior artifacts with very low buriedness (protrusion < 45 atoms in 10 A)
        mean_prot = float(s_prot.mean())
        if mean_prot < 42.0 and len(clusters) > 3:
            continue

        # P2Rank cumulative sum of squared point scores, modulated by apolar balance
        sq_score = float(np.sum(s_scores ** 2))
        apol_ratio = float(np.mean(s_apol))
        ligandability = sq_score * (0.65 + 0.55 * apol_ratio)

        center = tuple(float(v) for v in s_coords.mean(axis=0))
        raw_pockets.append(
            RawPocket(
                pocket_id=f"P{idx}",
                engine_used="PurePython-AlphaSphere",
                center=center,
                sphere_coords=s_coords,
                sphere_radii=s_radii,
                sphere_is_apolar=s_apol,
                atom_indices=atom_idx,
                residues=res_keys,
                residue_names=res_names,
                protrusion_mean=mean_prot,
                ligandability_score=ligandability,
            )
        )

    if not raw_pockets and clusters:
        # Keep largest cluster if protrusion filter was overly strict on a small peptide
        member_spheres = max(clusters, key=len)
        s_coords = centers[member_spheres]
        atom_idx = np.unique(simplices_kept[member_spheres].ravel())
        raw_pockets.append(
            RawPocket(
                pocket_id="P1",
                engine_used="PurePython-AlphaSphere",
                center=tuple(float(v) for v in s_coords.mean(axis=0)),
                sphere_coords=s_coords,
                sphere_radii=radii[member_spheres],
                sphere_is_apolar=is_apolar[member_spheres],
                atom_indices=atom_idx,
                residues=sorted({atoms[i].residue_key for i in atom_idx}),
                residue_names=sorted({atoms[i].residue_label for i in atom_idx}),
                protrusion_mean=float(full_protrusion[member_spheres].mean()),
                ligandability_score=float(np.sum(full_point_score[member_spheres] ** 2)),
            )
        )

    raw_pockets.sort(key=lambda p: p.ligandability_score, reverse=True)
    raw_pockets = raw_pockets[:max_pockets]
    for rank_idx, p in enumerate(raw_pockets, start=1):
        p.pocket_id = f"P{rank_idx}"
    return raw_pockets, warnings


def detect_pockets(
    pdb_text: str,
    pdb_path: Optional[str] = None,
    chain_id: Optional[str] = None,
    prefer_external: bool = True,
) -> Tuple[List[RawPocket], List[ProteinAtom], str, Dict[str, bool], List[str]]:
    """Unified pocket detection entrypoint with external P2Rank/fpocket + Pure-Python fallback.

    Always pairs P2Rank (orthosteric precision) with fpocket (allosteric recall & volumes) when
    both are installed; falls back seamlessly to PurePython-AlphaSphere on Windows/offline builds.
    """
    available = detect_available_engines()
    atoms = parse_protein_heavy_atoms(pdb_text, chain_id=chain_id, keep_cofactors=True)
    warnings: List[str] = []

    if len(atoms) < 10:
        return [], atoms, "PurePython-AlphaSphere", available, [
            "Insufficient protein heavy atoms parsed from PDB input."
        ]

    # Optionally invoke external tools if installed and requested
    if prefer_external and (available.get("P2Rank") or available.get("fpocket")):
        temp_file: Optional[Path] = None
        try:
            if pdb_path and Path(pdb_path).exists() and not chain_id:
                run_path = Path(pdb_path)
            else:
                fd, tmp_name = tempfile.mkstemp(prefix="biov2_rec_", suffix=".pdb")
                os.close(fd)
                temp_file = Path(tmp_name)
                # Write filtered ATOM lines so chain_id and cofactor stripping are honored
                lines = []
                for a in atoms:
                    rec = "HETATM" if a.is_hetatm else "ATOM  "
                    lines.append(
                        f"{rec}{a.serial:5d} {a.name:<4s} {a.resname:>3s} {a.chain:1s}{a.resseq:4d}    "
                        f"{a.x:8.3f}{a.y:8.3f}{a.z:8.3f}  1.00{a.bfactor:6.2f}          {a.element:>2s}"
                    )
                temp_file.write_text("\n".join(lines) + "\nEND\n", encoding="utf-8")
                run_path = temp_file

            p2_pockets: List[RawPocket] = []
            fp_pockets: List[RawPocket] = []
            if available.get("P2Rank"):
                p2_pockets, w_p2 = run_p2rank_cli(run_path, atoms)
                warnings.extend(w_p2)
            if available.get("fpocket"):
                fp_pockets, w_fp = run_fpocket_cli(run_path, atoms)
                warnings.extend(w_fp)

            if p2_pockets and fp_pockets:
                merged = merge_p2rank_fpocket_consensus(p2_pockets, fp_pockets)
                return merged, atoms, "P2Rank+fpocket", available, warnings
            if fp_pockets:
                return fp_pockets, atoms, "fpocket", available, warnings
            if p2_pockets:
                # Pair P2Rank with Pure-Python alpha spheres for volumes & allosteric recall
                py_pockets, w_py = detect_pockets_pure_python(atoms)
                warnings.extend(w_py)
                merged = merge_p2rank_fpocket_consensus(p2_pockets, py_pockets)
                return merged, atoms, "P2Rank+PurePython-AlphaSphere", available, warnings
        finally:
            if temp_file and temp_file.exists():
                try:
                    temp_file.unlink()
                except OSError:
                    pass

    py_pockets, py_warnings = detect_pockets_pure_python(atoms)
    warnings.extend(py_warnings)
    return py_pockets, atoms, "PurePython-AlphaSphere", available, warnings
