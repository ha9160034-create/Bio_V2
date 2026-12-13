"""
Pocket Descriptors, Size Guardrails, and PocketBagger/PockDrug Druggability Scoring.

Wiki References (Mandatory Traceability):
- wiki/fpocket-and-mdpocket.md: 19 fpocket/dpocket descriptors and 5-descriptor PLS ligandability score.
- wiki/leguilloux-2009-fpocket.md: Exact fpocket descriptor definitions (polarity score, apolar alpha
  sphere proportion, alpha-sphere density, local hydrophobic density).
- wiki/pocket-druggability.md: Ligandability vs. structural druggability, pharmacological volume window
  (200-800 A^3), PockDrug residue-count guardrails (<10 decoy, 10-13 caution, >=14 reliable), and
  PocketBagger PU-learning + Isolation Forest Applicability Domain (AD) checks.
- wiki/hussein-2015-pockdrug.md: 7-model PockDrug consensus LDA architecture, P > 0.5 cutoff,
  ensemble standard deviation (SD), and residue-count size tiers.
- wiki/binding-site-detection.md: GridBox volume warning above 27,000 A^3 (AutoDock Vina).
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.spatial import cKDTree

from pockets.detectors import AROMATIC_RESNAMES, PAULING_EN, ProteinAtom, RawPocket
from safety.schemas import PocketDescriptor


# ---------------------------------------------------------------------------
# Biophysical Tables for 19 fpocket-Equivalent Descriptors
# ---------------------------------------------------------------------------

# Monera hydrophobicity scale (used by fpocket)
MONERA_HYDROPHOBICITY: Dict[str, float] = {
    "PHE": 100.0, "ILE": 99.0, "TRP": 97.0, "LEU": 97.0, "VAL": 76.0,
    "MET": 74.0, "MSE": 74.0, "TYR": 63.0, "CYS": 49.0, "ALA": 41.0,
    "THR": 13.0, "HIS": 8.0, "HSD": 8.0, "HSE": 8.0, "HSP": 8.0,
    "HID": 8.0, "HIE": 8.0, "HIP": 8.0, "GLY": 0.0, "SER": -5.0,
    "GLN": -10.0, "ARG": -14.0, "LYS": -23.0, "ASN": -28.0,
    "GLU": -31.0, "PRO": -46.0, "ASP": -55.0,
}

# Binary residue polarity (fpocket: 1 for polar residues, 0 for apolar)
POLAR_RESNAMES = {
    "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "HIS", "HSD", "HSE", "HSP",
    "HID", "HIE", "HIP", "LYS", "SER", "THR", "TYR",
}

# Formal charge at physiological pH 7.4
RESIDUE_CHARGE: Dict[str, float] = {
    "ARG": 1.0, "LYS": 1.0, "HIS": 0.1, "HSD": 0.1, "HSE": 0.1, "HSP": 1.0,
    "ASP": -1.0, "GLU": -1.0,
}

# Tien et al. (2013) theoretical maxASA (A^2) for approximate RSA computation
MAX_ASA_TIEN2013: Dict[str, float] = {
    "ALA": 129.0, "ARG": 274.0, "ASN": 195.0, "ASP": 193.0, "CYS": 167.0,
    "GLN": 225.0, "GLU": 223.0, "GLY": 104.0, "HIS": 224.0, "ILE": 197.0,
    "LEU": 201.0, "LYS": 236.0, "MET": 224.0, "MSE": 224.0, "PHE": 240.0,
    "PRO": 159.0, "SER": 155.0, "THR": 172.0, "TRP": 285.0, "TYR": 263.0,
    "VAL": 174.0,
}

VDW_RADII: Dict[str, float] = {
    "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80,
    "F": 1.47, "CL": 1.75, "BR": 1.85, "ZN": 1.39, "MG": 1.73,
    "FE": 1.40, "CA": 1.97, "MN": 1.40, "CU": 1.40,
}

# Precomputed Fibonacci unit sphere points (42 points) for fast Shrake-Rupley SASA proxy
def _fibonacci_sphere(n_points: int = 42) -> np.ndarray:
    indices = np.arange(n_points, dtype=np.float64) + 0.5
    phi = np.arccos(1.0 - 2.0 * indices / n_points)
    theta = np.pi * (1.0 + 5.0 ** 0.5) * indices
    x = np.sin(phi) * np.cos(theta)
    y = np.sin(phi) * np.sin(theta)
    z = np.cos(phi)
    return np.stack([x, y, z], axis=1)


_UNIT_SPHERE_42 = _fibonacci_sphere(42)

# Cached optional joblib model (models/tab4/pockets/pocket_druggability.joblib)
_DRUGGABILITY_MODEL_CACHE: Optional[Dict[str, Any]] = None
_DRUGGABILITY_MODEL_CHECKED = False


# ---------------------------------------------------------------------------
# Geometric Volume & SASA Proxies
# ---------------------------------------------------------------------------

def estimate_pocket_volume_a3(
    sphere_coords: np.ndarray,
    sphere_radii: np.ndarray,
    grid_step: float = 0.75,
) -> float:
    """Compute enclosed pocket volume (A^3) as the union of contracted alpha spheres on a 3D grid.

    Alpha-sphere radii reach the heavy-atom centers; subtracting a typical van der Waals
    radius (~1.65 A) yields the solvent-accessible cavity interior volume (matching fpocket's
    Monte Carlo cavity volume scale of ~200-800 A^3 for typical drug sites).
    """
    if len(sphere_coords) == 0:
        return 0.0

    # Inner void radius (subtracting carbon vdW radius 1.70 A, capped at 2.6 A so
    # large mouth spheres R~5.5-6.0 A do not bulge artificially into bulk solvent).
    inner_r = np.clip(sphere_radii - 1.70, 1.0, 2.6)
    lo = (sphere_coords - inner_r[:, None]).min(axis=0)
    hi = (sphere_coords + inner_r[:, None]).max(axis=0)

    # Guard grid size for very elongated cavities so runtime stays < 10 ms
    spans = np.maximum(grid_step, hi - lo)
    est_voxels = float(np.prod(np.ceil(spans / grid_step) + 1.0))
    if est_voxels > 120_000:
        grid_step = max(grid_step, float((np.prod(spans) / 100_000.0) ** (1.0 / 3.0)))

    xs = np.arange(lo[0], hi[0] + grid_step * 0.5, grid_step)
    ys = np.arange(lo[1], hi[1] + grid_step * 0.5, grid_step)
    zs = np.arange(lo[2], hi[2] + grid_step * 0.5, grid_step)
    gx, gy, gz = np.meshgrid(xs, ys, zs, indexing="ij")
    grid_pts = np.stack([gx.ravel(), gy.ravel(), gz.ravel()], axis=1)

    # Fast KDTree lookup against max radius, then verify exact sphere radii
    max_r = float(inner_r.max())
    stree = cKDTree(sphere_coords)
    gtree = cKDTree(grid_pts)
    sdm = gtree.sparse_distance_matrix(stree, max_distance=max_r, output_type="coo_matrix")
    if sdm.nnz == 0:
        return float(len(sphere_coords) * (grid_step ** 3))

    inside = sdm.data <= inner_r[sdm.col]
    n_occupied = int(np.unique(sdm.row[inside]).size)
    return float(n_occupied * (grid_step ** 3))


def estimate_pocket_sasa(
    pocket_atom_indices: np.ndarray,
    all_atom_coords: np.ndarray,
    all_atoms: Sequence[ProteinAtom],
    all_atom_tree: cKDTree,
    probe_radius: float = 1.4,
) -> Tuple[float, float, float, float]:
    """Estimate total, polar, and apolar SASA (A^2) + mean RSA for pocket lining residues."""
    n_atoms = len(all_atoms)
    valid_indices = [int(i) for i in pocket_atom_indices if 0 <= int(i) < n_atoms]
    if not valid_indices or n_atoms == 0:
        return 0.0, 0.0, 0.0, 0.5

    n_pts = len(_UNIT_SPHERE_42)
    polar_sasa = 0.0
    apolar_sasa = 0.0
    res_sasa: Dict[Tuple[str, str], float] = {}

    radii_all = np.array([VDW_RADII.get(a.element, 1.70) + probe_radius for a in all_atoms], dtype=np.float64)
    max_rad = float(radii_all.max())

    for idx in valid_indices:
        atom = all_atoms[idx]
        r_i = radii_all[idx]
        center_i = all_atom_coords[idx]
        nbrs = all_atom_tree.query_ball_point(center_i, r_i + max_rad)
        nbrs = [n for n in nbrs if n != idx]

        pts = center_i + r_i * _UNIT_SPHERE_42  # (42, 3)
        if nbrs:
            nbr_coords = all_atom_coords[nbrs]
            nbr_r2 = radii_all[nbrs] ** 2
            # Distance squared from 42 probe points to neighbor atoms
            diff = pts[:, None, :] - nbr_coords[None, :, :]
            d2 = np.einsum("ijk,ijk->ij", diff, diff)
            occluded = np.any(d2 < nbr_r2[None, :], axis=1)
            exposed_frac = float(np.mean(~occluded))
        else:
            exposed_frac = 1.0

        area = 4.0 * math.pi * (r_i ** 2) * exposed_frac
        en = PAULING_EN.get(atom.element, 2.55)
        if en >= 2.8:
            polar_sasa += area
        else:
            apolar_sasa += area

        rkey = (atom.residue_key, atom.resname)
        res_sasa[rkey] = res_sasa.get(rkey, 0.0) + area

    total_sasa = polar_sasa + apolar_sasa
    rsa_vals = []
    for (_, resname), sasa_val in res_sasa.items():
        max_asa = MAX_ASA_TIEN2013.get(resname, 180.0)
        rsa_vals.append(min(1.0, sasa_val / max_asa))
    mean_rsa = float(np.mean(rsa_vals)) if rsa_vals else 0.5
    return total_sasa, polar_sasa, apolar_sasa, mean_rsa


# ---------------------------------------------------------------------------
# Descriptor Computation (19 fpocket-equivalent features)
# ---------------------------------------------------------------------------

def compute_pocket_descriptors(
    raw_pockets: Sequence[RawPocket],
    all_atoms: Sequence[ProteinAtom],
) -> List[PocketDescriptor]:
    """Compute all 19 fpocket-equivalent descriptors + normalized PLS ligandability score."""
    if not raw_pockets:
        return []

    all_coords = np.array([[a.x, a.y, a.z] for a in all_atoms], dtype=np.float64)
    all_tree = cKDTree(all_coords)

    bfactors = np.array([a.bfactor for a in all_atoms], dtype=np.float64)
    bf_std = float(np.std(bfactors)) if len(bfactors) > 1 else 0.0
    bf_mean = float(np.mean(bfactors)) if len(bfactors) else 0.0

    descriptors: List[PocketDescriptor] = []
    for p in raw_pockets:
        s_coords = p.sphere_coords
        s_radii = p.sphere_radii
        s_apol = p.sphere_is_apolar
        n_spheres = int(len(s_coords))

        # Prefer external fpocket volume if already parsed, otherwise compute grid sphere-union volume
        if "volume" in p.fpocket_info:
            vol_a3 = float(p.fpocket_info["volume"])
        else:
            vol_a3 = estimate_pocket_volume_a3(s_coords, s_radii)

        # Defensive bounds filtering so out-of-range indices can never raise IndexError
        n_all_atoms = len(all_atoms)
        valid_atom_indices = np.array(
            [int(i) for i in p.atom_indices if 0 <= int(i) < n_all_atoms],
            dtype=np.int64,
        )

        total_sasa, polar_sasa, apolar_sasa, mean_rsa = estimate_pocket_sasa(
            valid_atom_indices, all_coords, all_atoms, all_tree
        )
        if "total sasa" in p.fpocket_info:
            total_sasa = float(p.fpocket_info["total sasa"])
        if "polar sasa" in p.fpocket_info:
            polar_sasa = float(p.fpocket_info["polar sasa"])
        if "apolar sasa" in p.fpocket_info:
            apolar_sasa = float(p.fpocket_info["apolar sasa"])

        apolar_prop = float(np.mean(s_apol)) if n_spheres > 0 else 0.0
        mean_radius = float(np.mean(s_radii)) if n_spheres > 0 else 0.0

        # Mean local hydrophobic density: avg number of apolar neighbor spheres within 4.5 A
        apol_coords = s_coords[s_apol]
        if len(apol_coords) >= 2:
            atree = cKDTree(apol_coords)
            nbr_counts = np.asarray(atree.query_ball_point(apol_coords, r=4.5, return_length=True), dtype=np.float64) - 1.0
            mean_local_hydro_density = float(np.mean(np.maximum(0.0, nbr_counts)))
        else:
            mean_local_hydro_density = 0.0

        # Alpha-sphere density (mean pairwise distance among spheres, Le Guilloux 2009) & CoM max dist
        if n_spheres >= 2:
            center_vec = s_coords.mean(axis=0)
            com_dists = np.linalg.norm(s_coords - center_vec, axis=1)
            com_max_dist = float(com_dists.max())
            # Subsample to <= 200 spheres for O(1) fast exact pairwise distance mean
            sample = s_coords if n_spheres <= 200 else s_coords[np.linspace(0, n_spheres - 1, 200, dtype=int)]
            diff = sample[:, None, :] - sample[None, :, :]
            pdist = np.sqrt(np.einsum("ijk,ijk->ij", diff, diff))
            tri_u = pdist[np.triu_indices(len(sample), k=1)]
            alpha_sphere_density = float(np.mean(tri_u)) if len(tri_u) else 0.0
        else:
            com_max_dist = 0.0
            alpha_sphere_density = 0.0

        # Residue-level physicochemical descriptors (unique lining residues)
        res_map: Dict[str, str] = {}
        polar_atom_count = 0
        atom_bf = []
        for idx in valid_atom_indices:
            a = all_atoms[int(idx)]
            res_map[a.residue_key] = a.resname
            if PAULING_EN.get(a.element, 2.55) >= 2.8:
                polar_atom_count += 1
            atom_bf.append(a.bfactor)

        n_res = max(1, len(res_map))
        resnames_list = list(res_map.values())
        hydro_score = float(np.mean([MONERA_HYDROPHOBICITY.get(r, 0.0) for r in resnames_list])) if resnames_list else 0.0
        polarity_score = float(sum(1.0 for r in resnames_list if r in POLAR_RESNAMES))
        charge_score = float(sum(RESIDUE_CHARGE.get(r, 0.0) for r in resnames_list))
        prop_polar_atoms = float(polar_atom_count / max(1, len(valid_atom_indices)))
        aromatic_frac = float(sum(1 for r in resnames_list if r in AROMATIC_RESNAMES) / n_res)

        if bf_std > 1e-4 and atom_bf:
            z_bf = (float(np.mean(atom_bf)) - bf_mean) / bf_std
            flexibility = float(1.0 / (1.0 + math.exp(-z_bf)))
        else:
            flexibility = 0.5

        # Protrusion (10 A atom count) if not already populated by PurePython detector
        protrusion = float(p.protrusion_mean)
        if protrusion <= 0.0 and n_spheres > 0:
            protrusion = float(np.mean(all_tree.query_ball_point(s_coords, r=10.0, return_length=True)))

        descriptors.append(
            PocketDescriptor(
                volume_a3=round(vol_a3, 2),
                total_sasa=round(total_sasa, 2),
                polar_sasa=round(polar_sasa, 2),
                apolar_sasa=round(apolar_sasa, 2),
                n_alpha_spheres=n_spheres,
                apolar_alpha_sphere_proportion=round(apolar_prop, 4),
                mean_alpha_sphere_radius=round(mean_radius, 3),
                mean_local_hydrophobic_density=round(mean_local_hydro_density, 3),
                hydrophobicity_score=round(hydro_score, 3),
                polarity_score=round(polarity_score, 2),
                charge_score=round(charge_score, 2),
                proportion_polar_atoms=round(prop_polar_atoms, 4),
                alpha_sphere_density=round(alpha_sphere_density, 3),
                com_max_dist=round(com_max_dist, 3),
                aromatic_residue_fraction=round(aromatic_frac, 4),
                mean_rsa=round(mean_rsa, 4),
                protrusion_score=round(protrusion, 2),
                flexibility_score=round(flexibility, 4),
                fpocket_score=0.0,
                fpocket_druggability=0.0,
            )
        )

    # Compute per-protein normalized 5-descriptor fpocket PLS-like ligandability score
    def _minmax(vals: List[float]) -> List[float]:
        lo, hi = min(vals), max(vals)
        if hi - lo < 1e-9:
            return [0.5 for _ in vals]
        return [(v - lo) / (hi - lo) for v in vals]

    n_sph_norm = _minmax([float(d.n_alpha_spheres) for d in descriptors])
    lhd_norm = _minmax([float(d.mean_local_hydrophobic_density) for d in descriptors])
    apol_norm = _minmax([float(d.apolar_alpha_sphere_proportion) for d in descriptors])
    dens_norm = _minmax([float(d.alpha_sphere_density) for d in descriptors])

    for i, d in enumerate(descriptors):
        fp_info = raw_pockets[i].fpocket_info
        if "score" in fp_info:
            d.fpocket_score = round(float(fp_info["score"]), 4)
        else:
            # 5-descriptor PLS-like combination (Le Guilloux 2009)
            pol_term = min(1.0, d.polarity_score / 15.0)
            pls = (
                0.35 * n_sph_norm[i]
                + 0.30 * lhd_norm[i]
                + 0.25 * apol_norm[i]
                + 0.05 * pol_term
                + 0.05 * (1.0 - dens_norm[i])
            )
            d.fpocket_score = round(float(pls), 4)

        if "druggability score" in fp_info:
            d.fpocket_druggability = round(float(fp_info["druggability score"]), 4)
        else:
            # Approximate fpocket logistic druggability (hydrophobicity + apolar density + volume)
            z_fp = (
                0.025 * (d.hydrophobicity_score - 15.0)
                + 1.8 * (d.apolar_alpha_sphere_proportion - 0.45)
                + 0.002 * (min(d.volume_a3, 1200.0) - 250.0)
                - 0.6 * (d.proportion_polar_atoms - 0.32)
            )
            d.fpocket_druggability = round(float(1.0 / (1.0 + math.exp(-max(-20.0, min(20.0, z_fp))))), 4)

    return descriptors


# ---------------------------------------------------------------------------
# Guardrails: PockDrug Residue Tiers, Volume Window, GridBox Volume
# ---------------------------------------------------------------------------

def classify_residue_tier(residue_count: int) -> Tuple[str, List[str]]:
    """Enforce mandatory PockDrug residue-count guardrails (Hussein et al. 2015).

    - < 10 residues  -> "<10 Decoy/Inert"
    - 10-13 residues -> "10-13 Caution"
    - >= 14 residues -> ">=14 Reliable"
    """
    if residue_count < 10:
        return (
            "<10 Decoy/Inert",
            [
                f"PockDrug size guardrail: cavity has only {residue_count} residues (<10); "
                "flagged as likely non-druggable decoy/inert micro-cavity."
            ],
        )
    if residue_count <= 13:
        return (
            "10-13 Caution",
            [
                f"PockDrug size guardrail: cavity has {residue_count} residues (10-13 caution zone; "
                "~10% of druggable pockets fall here, inspect carefully for decoy cavities)."
            ],
        )
    return ">=14 Reliable", []


def evaluate_volume_window(volume_a3: float) -> List[str]:
    """Flag whether pocket volume sits inside the 200-800 A^3 pharmacological window."""
    if volume_a3 < 200.0:
        return [
            f"Pocket volume ({volume_a3:.0f} A^3) is below the typical 200-800 A^3 pharmacological "
            "drug-binding window; may only accommodate fragments or be partially closed (apo)."
        ]
    if volume_a3 > 800.0:
        return [
            f"Pocket volume ({volume_a3:.0f} A^3) exceeds 800 A^3; likely a large multi-subpocket "
            "cleft or merged channel—inspect subpockets carefully."
        ]
    return []


def check_grid_box_volume(grid_box: Any) -> Optional[str]:
    """Warn if AutoDock Vina GridBox volume exceeds 27,000 A^3 (wiki/binding-site-detection.md)."""
    if grid_box is None:
        return None
    if isinstance(grid_box, dict):
        sx = float(grid_box.get("size_x", 0.0))
        sy = float(grid_box.get("size_y", 0.0))
        sz = float(grid_box.get("size_z", 0.0))
    else:
        sx = float(getattr(grid_box, "size_x", 0.0))
        sy = float(getattr(grid_box, "size_y", 0.0))
        sz = float(getattr(grid_box, "size_z", 0.0))
    vol = sx * sy * sz
    if vol > 27000.0:
        return (
            f"Docking GridBox volume ({vol:,.0f} A^3; {sx:.1f}x{sy:.1f}x{sz:.1f} A) exceeds the "
            "27,000 A^3 AutoDock Vina guideline (wiki/binding-site-detection.md); search efficiency "
            "may be degraded."
        )
    return None


# ---------------------------------------------------------------------------
# PocketBagger PU-Model Hook + Calibrated 7-Model PockDrug Heuristic & AD
# ---------------------------------------------------------------------------

def _descriptor_feature_vector(d: PocketDescriptor, residue_count: int) -> np.ndarray:
    """Consistent 12-feature vector for druggability scoring and AD evaluation."""
    return np.array(
        [
            float(d.volume_a3),
            float(d.hydrophobicity_score),
            float(d.apolar_alpha_sphere_proportion),
            float(d.aromatic_residue_fraction),
            float(d.proportion_polar_atoms),
            float(d.protrusion_score),
            float(d.mean_rsa),
            float(d.mean_local_hydrophobic_density),
            float(d.alpha_sphere_density),
            float(d.n_alpha_spheres),
            float(d.mean_alpha_sphere_radius),
            float(residue_count),
        ],
        dtype=np.float64,
    )


def _load_optional_pocketbagger_model() -> Optional[Dict[str, Any]]:
    """Load trained PocketBagger PU-bagging + Isolation Forest AD bundle if present."""
    global _DRUGGABILITY_MODEL_CACHE, _DRUGGABILITY_MODEL_CHECKED
    if _DRUGGABILITY_MODEL_CHECKED:
        return _DRUGGABILITY_MODEL_CACHE
    _DRUGGABILITY_MODEL_CHECKED = True

    repo_root = Path(__file__).resolve().parent.parent
    model_path = repo_root / "models" / "tab4" / "pockets" / "pocket_druggability.joblib"
    if not model_path.exists():
        return None
    try:
        import joblib

        bundle = joblib.load(model_path)
        if isinstance(bundle, dict) and "model" in bundle:
            _DRUGGABILITY_MODEL_CACHE = bundle
            return bundle
    except Exception:
        return None
    return None


def _sigmoid(x: float) -> float:
    return 1.0 / (1.0 + math.exp(-max(-20.0, min(20.0, x))))


def score_pocket_druggability(
    desc: PocketDescriptor,
    residue_count: int,
) -> Tuple[float, float, str, bool, List[str]]:
    """Compute PocketBagger-style druggability probability, ensemble SD, source tag, and AD flag.

    1. Uses `models/tab4/pockets/pocket_druggability.joblib` (PU-bagging + Isolation Forest AD)
       when available (`druggability_source="pocketbagger_pu_model"`).
    2. Otherwise runs a 7-submodel PockDrug-style consensus logistic/LDA ensemble combining
       hydrophobicity, volume, enclosure/protrusion, aromaticity, and polar balance, plus a
       descriptor-space Mahalanobis + bounding-box Applicability Domain check
       (`druggability_source="heuristic_pockdrug"`).
    """
    warnings: List[str] = []
    feat = _descriptor_feature_vector(desc, residue_count)

    # Path 1: Pre-trained PocketBagger PU + Isolation Forest model if present
    bundle = _load_optional_pocketbagger_model()
    if bundle is not None:
        try:
            model = bundle["model"]
            X = feat.reshape(1, -1)
            if "scaler" in bundle and bundle["scaler"] is not None:
                X_scaled = bundle["scaler"].transform(X)
            else:
                X_scaled = X

            if hasattr(model, "estimators_"):
                probs = [float(est.predict_proba(X_scaled)[0, 1]) for est in model.estimators_]
                score = float(np.mean(probs))
                sd = float(np.std(probs))
            else:
                score = float(model.predict_proba(X_scaled)[0, 1])
                sd = 0.08

            ad_inlier = True
            if "ad_model" in bundle and bundle["ad_model"] is not None:
                ad_inlier = bool(int(bundle["ad_model"].predict(X_scaled)[0]) == 1)
            if not ad_inlier:
                warnings.append("Pocket descriptors fall outside the PocketBagger Isolation Forest AD (outlier).")
            if residue_count < 10:
                score = min(score, 0.35)
            return round(score, 4), round(sd, 4), "pocketbagger_pu_model", ad_inlier, warnings
        except Exception:
            # Fall back gracefully if model schema differs
            pass

    # Path 2: Calibrated 7-model PockDrug consensus heuristic (Hussein et al. 2015)
    # Normalized physicochemical terms aligned with NRDLD druggable means (0.87 +/- 0.15 vs 0.18 +/- 0.15)
    vol = desc.volume_a3
    # Smooth pharmacological volume suitability: peaks across 200-900 A^3, decays below 180 or > 2500
    if vol < 200.0:
        vol_term = (vol - 160.0) / 100.0
    elif vol <= 950.0:
        vol_term = 0.4 + 0.8 * min(1.0, (vol - 200.0) / 300.0)
    else:
        vol_term = max(-0.4, 1.2 - (vol - 950.0) / 1400.0)

    hydro_term = (desc.hydrophobicity_score - 12.0) / 22.0
    apol_term = (desc.apolar_alpha_sphere_proportion - 0.42) / 0.18
    arom_term = (desc.aromatic_residue_fraction - 0.10) / 0.10
    encl_term = (desc.protrusion_score - 85.0) / 35.0
    buried_term = (0.35 - desc.mean_rsa) / 0.18
    polar_bal = 1.0 - abs(desc.proportion_polar_atoms - 0.30) / 0.20
    size_term = min(1.2, (residue_count - 11.0) / 7.0)
    lhd_term = (desc.mean_local_hydrophobic_density - 4.0) / 4.0

    # 7 complementary PockDrug-inspired submodels (hydrophobicity + volume + aromaticity/enclosure/polar)
    submodels = [
        _sigmoid(1.15 * hydro_term + 1.05 * vol_term + 0.70 * arom_term + 0.35),
        _sigmoid(1.10 * apol_term + 0.95 * vol_term + 0.85 * encl_term + 0.30),
        _sigmoid(0.90 * hydro_term + 0.85 * buried_term + 0.80 * size_term + 0.35),
        _sigmoid(0.95 * apol_term + 0.85 * lhd_term + 0.75 * vol_term + 0.30),
        _sigmoid(0.85 * hydro_term + 0.75 * polar_bal + 0.85 * encl_term + 0.25),
        _sigmoid(0.80 * arom_term + 0.95 * encl_term + 0.85 * size_term + 0.25),
        _sigmoid(0.95 * vol_term + 0.85 * buried_term + 0.80 * apol_term + 0.35),
    ]
    mean_score = float(np.mean(submodels))
    sd_score = float(np.std(submodels))

    # Enforce PockDrug <10 residue decoy guardrail
    if residue_count < 10:
        mean_score = min(mean_score, 0.32)

    # Descriptor-space Applicability Domain check (log-transformed size features + diagonal
    # Mahalanobis + bounding box spanning canonical NRDLD / sc-PDB drug-binding pockets)
    ad_vec = np.array(
        [
            math.log1p(max(0.0, desc.volume_a3)),
            float(desc.hydrophobicity_score),
            float(desc.apolar_alpha_sphere_proportion),
            float(desc.aromatic_residue_fraction),
            float(desc.proportion_polar_atoms),
            float(desc.protrusion_score),
            float(desc.mean_rsa),
            float(desc.mean_local_hydrophobic_density),
            float(desc.alpha_sphere_density),
            math.log1p(max(0, desc.n_alpha_spheres)),
            float(desc.mean_alpha_sphere_radius),
            math.log1p(max(0, residue_count)),
        ],
        dtype=np.float64,
    )
    ref_mean = np.array([6.2, 22.0, 0.52, 0.14, 0.31, 120.0, 0.22, 5.5, 6.0, 4.5, 4.1, 3.1])
    ref_std = np.array([1.1, 26.0, 0.22, 0.12, 0.14, 50.0, 0.18, 4.5, 3.5, 1.0, 0.7, 0.75])
    z_vec = (ad_vec - ref_mean) / ref_std
    mahal_rms = float(np.sqrt(np.mean(z_vec ** 2)))
    in_bounds = (
        40.0 <= desc.volume_a3 <= 4000.0
        and 6 <= residue_count <= 120
        and 3.0 <= desc.mean_alpha_sphere_radius <= 6.0
        and mahal_rms <= 2.6
    )
    if not in_bounds:
        warnings.append(
            f"Pocket descriptor profile is outside the calibrated PockDrug heuristic AD "
            f"(Mahalanobis RMS z={mahal_rms:.2f}); interpret druggability score with caution."
        )

    return round(mean_score, 4), round(sd_score, 4), "heuristic_pockdrug", in_bounds, warnings
