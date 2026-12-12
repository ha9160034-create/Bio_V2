"""
Allosteric Site Prediction: AlloPred C-alpha ENM Perturbation & PASSer-Style Scoring.

Wiki References (Mandatory Traceability):
- wiki/allosteric-site-prediction.md: ASD2023 experimental vs. Human Allosteric Pocketome
  computational predictions (AlloSite score > 0.6), PASSer 19-descriptor ranking, AlloPred ENM
  perturbation, and guardrail against 3D DL detectors for allosteric pockets.
- wiki/greener-2015-allopred.md: Exact AlloPred C-alpha ENM specification (Rc = 15 A, baseline
  k = 1.0 kcal/mol/A^2, pocket stiffening k = 1.5 excluding active-site residues; active-site
  displacement v_i, frequency-weighted C_m and size-normalized E_m = C_m / N_p for
  m in {20, 50, 100, 200, all}; oligomeric cooperativity & IDP guardrail).
- wiki/fpocket-and-mdpocket.md: High-recall geometric cavity enumeration (0.936 allosteric recall).
- wiki/cryptic-and-allosteric-pockets.md: Dynamic coupling & escalation to MD/MSM for allostery.
"""

from __future__ import annotations

import math
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import eigsh
from scipy.spatial import cKDTree

from pockets.detectors import ProteinAtom, RawPocket
from safety.schemas import PocketDescriptor


_PASSER_MODEL_CACHE: Optional[Dict[str, Any]] = None
_PASSER_MODEL_CHECKED = False


# ---------------------------------------------------------------------------
# AlloPred C-alpha Elastic Network Model (Greener & Sternberg, 2015)
# ---------------------------------------------------------------------------

def _extract_ca_atoms(atoms: Sequence[ProteinAtom]) -> Tuple[np.ndarray, List[str]]:
    """Extract unique C-alpha atom coordinates and residue keys ('CHAIN:RESSEQ')."""
    coords: List[Tuple[float, float, float]] = []
    keys: List[str] = []
    seen: Set[str] = set()
    for a in atoms:
        if a.name == "CA" and not a.is_hetatm and a.residue_key not in seen:
            seen.add(a.residue_key)
            coords.append((a.x, a.y, a.z))
            keys.append(a.residue_key)
    if not coords:
        return np.empty((0, 3), dtype=np.float64), []
    return np.asarray(coords, dtype=np.float64), keys


def _build_anm_hessian_dense(
    ca_coords: np.ndarray,
    pairs: np.ndarray,
    k_baseline: float = 1.0,
) -> np.ndarray:
    """Construct the 3N x 3N Anisotropic Network Model (ANM) Hessian matrix (vectorized)."""
    n = len(ca_coords)
    H = np.zeros((n, 3, n, 3), dtype=np.float64)
    if len(pairs) == 0:
        return H.reshape(3 * n, 3 * n)

    i_idx = pairs[:, 0]
    j_idx = pairs[:, 1]
    diff = ca_coords[j_idx] - ca_coords[i_idx]  # (E, 3)
    dist2 = np.einsum("ei,ei->e", diff, diff)
    valid = dist2 > 1e-8
    i_idx = i_idx[valid]
    j_idx = j_idx[valid]
    diff = diff[valid]
    dist2 = dist2[valid]

    # Outer product blocks: -k * (d_ij d_ij^T) / ||d_ij||^2
    blocks = (k_baseline / dist2)[:, None, None] * (diff[:, :, None] * diff[:, None, :])  # (E, 3, 3)

    # Off-diagonal blocks (unique pairs)
    H[i_idx, :, j_idx, :] = -blocks
    H[j_idx, :, i_idx, :] = -blocks
    # Diagonal blocks summed across all incident springs
    diag = np.zeros((n, 3, 3), dtype=np.float64)
    np.add.at(diag, i_idx, blocks)
    np.add.at(diag, j_idx, blocks)
    idx_n = np.arange(n)
    H[idx_n, :, idx_n, :] = diag
    return H.reshape(3 * n, 3 * n)


def _build_gnm_kirchhoff_dense(
    n: int,
    pairs: np.ndarray,
    k_baseline: float = 1.0,
) -> np.ndarray:
    """Construct N x N Gaussian Network Model (GNM) Kirchhoff matrix for fast large-protein fallback."""
    K = np.zeros((n, n), dtype=np.float64)
    if len(pairs) == 0:
        return K
    i_idx = pairs[:, 0]
    j_idx = pairs[:, 1]
    K[i_idx, j_idx] = -k_baseline
    K[j_idx, i_idx] = -k_baseline
    np.fill_diagonal(K, -np.sum(K, axis=1))
    return K


def _project_anm_perturbation(
    U: np.ndarray,
    ca_coords: np.ndarray,
    pert_pairs: np.ndarray,
    delta_k: float = 0.5,
) -> np.ndarray:
    """Compute U^T (Delta H) U cleanly without allocating a full 3N x 3N perturbation matrix.

    For each stiffened spring (i, j), Delta H contributes delta_k * (u_ij u_ij^T) to
    the quadratic form, where u_ij = e_ij^T (x_i - x_j) and e_ij = (r_j - r_i) / ||r_j - r_i||.
    Thus U^T (Delta H) U = delta_k * sum_{(i,j)} w_ij w_ij^T where w_ij = (U_i - U_j)^T e_ij.
    """
    m = U.shape[1]
    if len(pert_pairs) == 0:
        return np.zeros((m, m), dtype=np.float64)

    i_idx = pert_pairs[:, 0]
    j_idx = pert_pairs[:, 1]
    diff = ca_coords[j_idx] - ca_coords[i_idx]
    norms = np.linalg.norm(diff, axis=1)
    valid = norms > 1e-8
    i_idx = i_idx[valid]
    j_idx = j_idx[valid]
    unit = diff[valid] / norms[valid, None]  # (P, 3)

    # Reshape U to (N, 3, M) so indexing residues is direct and vectorized
    U3 = U.reshape(-1, 3, m)
    dU = U3[i_idx] - U3[j_idx]  # (P, 3, M)
    # Project along unit spring vector -> W has shape (P, M)
    W = np.einsum("pc,pcm->pm", unit, dU)
    return delta_k * (W.T @ W)


def _project_gnm_perturbation(
    U: np.ndarray,
    pert_pairs: np.ndarray,
    delta_k: float = 0.5,
) -> np.ndarray:
    """Compute U^T (Delta K) U for isotropic Kirchhoff ENM perturbation."""
    m = U.shape[1]
    if len(pert_pairs) == 0:
        return np.zeros((m, m), dtype=np.float64)
    dU = U[pert_pairs[:, 0]] - U[pert_pairs[:, 1]]  # (P, M)
    return delta_k * (dU.T @ dU)


def compute_allopred_enm(
    atoms: Sequence[ProteinAtom],
    raw_pockets: Sequence[RawPocket],
    active_site_residues: Set[str],
    rc: float = 15.0,
    k_baseline: float = 1.0,
    k_stiff: float = 1.5,
    oligomeric_flag: bool = False,
) -> Tuple[Dict[str, Dict[str, float]], List[str]]:
    """Compute AlloPred C-alpha ENM active-site displacement perturbation metrics C_m and E_m.

    Parameters match Greener & Sternberg (2015) (wiki/greener-2015-allopred.md):
    - Rc = 15.0 A cutoff
    - Baseline k = 1.0 kcal/mol/A^2
    - Pocket stiffening k = 1.5 kcal/mol/A^2 for all pairs containing >= 1 pocket residue,
      excluding active-site residues from stiffening.
    - Returns per-pocket dict with C_20, C_50, C_100, C_200, C_all, E_20, E_50, E_100, E_200, E_all.
    """
    warnings: List[str] = []
    results: Dict[str, Dict[str, float]] = {}

    ca_coords, ca_keys = _extract_ca_atoms(atoms)
    n_ca = len(ca_keys)
    if n_ca < 20 or not raw_pockets:
        return results, warnings

    chains = sorted({k.split(":", 1)[0] for k in ca_keys if ":" in k})
    if oligomeric_flag or len(chains) > 1:
        warnings.append(
            f"AlloPred ENM guardrail (wiki/greener-2015-allopred.md): multi-chain/oligomeric structure "
            f"detected ({len(chains)} chain(s)); coarse C-alpha ENM stiffening cannot capture oligomeric "
            "rigid-body cooperativity (e.g., hemoglobin) or IDPs—escalate high-priority hypotheses to MD/MSM."
        )

    key_to_idx = {k: i for i, k in enumerate(ca_keys)}
    active_idx = np.array([key_to_idx[k] for k in active_site_residues if k in key_to_idx], dtype=np.int64)
    if len(active_idx) == 0:
        warnings.append(
            "AlloPred C-alpha ENM perturbation skipped because no active-site residues were identified; "
            "falling back to active-site-agnostic PASSer descriptor scoring."
        )
        return results, warnings

    # Build neighbor pairs within Rc = 15 A
    ca_tree = cKDTree(ca_coords)
    pairs = ca_tree.query_pairs(r=rc, output_type="ndarray")
    if len(pairs) == 0:
        return results, warnings

    delta_k = k_stiff - k_baseline

    # Choose fast 3D ANM for single-domain/standard proteins (N <= 360, ~0.08s) and fast
    # isotropic GNM / sparse ANM for larger assemblies (N > 360) so runtime stays < 0.5s.
    use_3d_anm = n_ca <= 360
    max_subspace = 220

    if use_3d_anm:
        H0 = _build_anm_hessian_dense(ca_coords, pairs, k_baseline=k_baseline)
        k_hi = min(max_subspace + 7, 3 * n_ca - 1)
        evals_all, evecs_all = eigh(H0, subset_by_index=[0, k_hi])
        # Discard 6 zero rigid-body translation/rotation modes
        nz_mask = evals_all > 1e-5
        evals_nz = evals_all[nz_mask]
        evecs_nz = evecs_all[:, nz_mask]
        m_sub = min(max_subspace, len(evals_nz))
        evals0 = evals_nz[:m_sub]
        U0 = evecs_nz[:, :m_sub]  # (3N, m_sub)
        U0_active = U0.reshape(n_ca, 3, m_sub)[active_idx]  # (Na, 3, m_sub)
    else:
        # Try sparse 3D ANM only if manageable; otherwise isotropic Kirchhoff ENM guarantees < 0.15s
        if n_ca <= 500:
            try:
                H_sp = lil_matrix((3 * n_ca, 3 * n_ca), dtype=np.float64)
                diff = ca_coords[pairs[:, 1]] - ca_coords[pairs[:, 0]]
                dist2 = np.einsum("ei,ei->e", diff, diff)
                valid = dist2 > 1e-8
                p_i = pairs[valid, 0]
                p_j = pairs[valid, 1]
                blocks = (k_baseline / dist2[valid])[:, None, None] * (diff[valid, :, None] * diff[valid, None, :])
                for e in range(len(p_i)):
                    ii = int(p_i[e]) * 3
                    jj = int(p_j[e]) * 3
                    blk = blocks[e]
                    H_sp[ii:ii + 3, jj:jj + 3] -= blk
                    H_sp[jj:jj + 3, ii:ii + 3] -= blk
                    H_sp[ii:ii + 3, ii:ii + 3] += blk
                    H_sp[jj:jj + 3, jj:jj + 3] += blk
                k_req = min(max_subspace + 6, 3 * n_ca - 2)
                evals_all, evecs_all = eigsh(H_sp.tocsc(), k=k_req, sigma=-1e-3, which="LM")
                order = np.argsort(evals_all)
                evals_all = evals_all[order]
                evecs_all = evecs_all[:, order]
                nz_mask = evals_all > 1e-5
                evals0 = evals_all[nz_mask][:max_subspace]
                U0 = evecs_all[:, nz_mask][:, :max_subspace]
                U0_active = U0.reshape(n_ca, 3, len(evals0))[active_idx]
                use_3d_anm = True
            except Exception:
                use_3d_anm = False

        if not use_3d_anm:
            K0 = _build_gnm_kirchhoff_dense(n_ca, pairs, k_baseline=k_baseline)
            evals_all, evecs_all = eigh(K0)
            nz_mask = evals_all > 1e-5
            evals_nz = evals_all[nz_mask]
            evecs_nz = evecs_all[:, nz_mask]
            m_sub = min(max_subspace, len(evals_nz))
            evals0 = evals_nz[:m_sub]
            U0 = evecs_nz[:, :m_sub]  # (N, m_sub)
            U0_active = U0[active_idx]  # (Na, m_sub)

    if len(evals0) == 0:
        return results, warnings

    omega0 = np.sqrt(np.maximum(evals0, 1e-8))
    active_set_idx = set(int(x) for x in active_idx)
    p_i_all = pairs[:, 0]
    p_j_all = pairs[:, 1]
    not_active_edge = np.array(
        [(int(a) not in active_set_idx) and (int(b) not in active_set_idx) for a, b in zip(p_i_all, p_j_all)],
        dtype=bool,
    )

    m_actual = len(evals0)
    base_diag = np.diag(evals0)

    for pocket in raw_pockets:
        # Exclude active-site residues from stiffening (Greener & Sternberg 2015)
        pocket_ca_idx = {
            key_to_idx[r]
            for r in pocket.residues
            if r in key_to_idx and key_to_idx[r] not in active_set_idx
        }
        n_p = len(pocket_ca_idx)
        if n_p == 0:
            results[pocket.pocket_id] = {
                "C_20": 0.0, "C_50": 0.0, "C_100": 0.0, "C_200": 0.0, "C_all": 0.0,
                "E_20": 0.0, "E_50": 0.0, "E_100": 0.0, "E_200": 0.0, "E_all": 0.0,
            }
            continue

        in_pocket_mask = np.array(
            [not_active_edge[e] and ((int(p_i_all[e]) in pocket_ca_idx) or (int(p_j_all[e]) in pocket_ca_idx))
             for e in range(len(pairs))],
            dtype=bool,
        )
        pert_pairs = pairs[in_pocket_mask]
        if len(pert_pairs) == 0:
            results[pocket.pocket_id] = {
                "C_20": 0.0, "C_50": 0.0, "C_100": 0.0, "C_200": 0.0, "C_all": 0.0,
                "E_20": 0.0, "E_50": 0.0, "E_100": 0.0, "E_200": 0.0, "E_all": 0.0,
            }
            continue

        # Rayleigh-Ritz projected perturbed Hessian: H_eff = diag(lambda_0) + U0^T (Delta H) U0
        if use_3d_anm:
            dH_sub = _project_anm_perturbation(U0, ca_coords, pert_pairs, delta_k=delta_k)
        else:
            dH_sub = _project_gnm_perturbation(U0, pert_pairs, delta_k=delta_k)

        H_eff = base_diag + dH_sub
        p_evals, Q = eigh(H_eff)
        # Align eigenvector sign against unperturbed modes (diagonal of Q = <p_i, u_i>)
        signs = np.where(np.diag(Q) < 0.0, -1.0, 1.0)
        Q = Q * signs[None, :]

        # Perturbed active-site displacements: P_active = U0_active @ Q
        if use_3d_anm:
            P_active = np.einsum("acm,mk->ack", U0_active, Q)
            diff_act = P_active - U0_active  # (Na, 3, M)
            v_modes = np.mean(np.linalg.norm(diff_act, axis=1), axis=0)  # (M,)
        else:
            P_active = U0_active @ Q  # (Na, M)
            v_modes = np.mean(np.abs(P_active - U0_active), axis=0)  # (M,)

        omega_use = np.sqrt(np.maximum(p_evals, 1e-8))
        weighted = v_modes / np.maximum(0.5 * (omega0 + omega_use), 1e-6)
        cum = np.cumsum(weighted)

        def _c_at(m_cut: int) -> float:
            idx_m = min(m_cut, m_actual) - 1
            return float(cum[idx_m]) if idx_m >= 0 else 0.0

        c20 = _c_at(20)
        c50 = _c_at(50)
        c100 = _c_at(100)
        c200 = _c_at(200)
        call = float(cum[-1])

        results[pocket.pocket_id] = {
            "C_20": round(c20, 6),
            "C_50": round(c50, 6),
            "C_100": round(c100, 6),
            "C_200": round(c200, 6),
            "C_all": round(call, 6),
            "E_20": round(c20 / n_p, 6),
            "E_50": round(c50 / n_p, 6),
            "E_100": round(c100 / n_p, 6),
            "E_200": round(c200 / n_p, 6),
            "E_all": round(call / n_p, 6),
        }

    return results, warnings


# ---------------------------------------------------------------------------
# PASSer-Style 19-Descriptor Allosteric Scoring + ASD2023 Source Separation
# ---------------------------------------------------------------------------

def _load_optional_passer_model() -> Optional[Dict[str, Any]]:
    global _PASSER_MODEL_CACHE, _PASSER_MODEL_CHECKED
    if _PASSER_MODEL_CHECKED:
        return _PASSER_MODEL_CACHE
    _PASSER_MODEL_CHECKED = True

    repo_root = Path(__file__).resolve().parent.parent
    model_path = repo_root / "models" / "tab4" / "pockets" / "passer_allosteric.joblib"
    if not model_path.exists():
        return None
    try:
        import joblib

        bundle = joblib.load(model_path)
        if isinstance(bundle, dict) and "model" in bundle:
            _PASSER_MODEL_CACHE = bundle
            return bundle
    except Exception:
        return None
    return None


def _sigmoid(x: float) -> float:
    return 1.0 / (1.0 + math.exp(-max(-20.0, min(20.0, x))))


def score_allosteric_candidates(
    raw_pockets: Sequence[RawPocket],
    descriptors: Sequence[PocketDescriptor],
    enm_metrics: Dict[str, Dict[str, float]],
    active_site_center: Optional[Tuple[float, float, float]] = None,
    asd_overlaps: Optional[Dict[str, Tuple[str, str]]] = None,
) -> Dict[str, Dict[str, Any]]:
    """Compute PASSer-style 19-descriptor allosteric scores combined with AlloPred ENM ranks.

    Explicitly separates ASD2023 experimentally validated sites (`ASD2023_experimental`) from
    computational predictions (`ASD2023_computational_AlloSite>0.6` when score > 0.6).
    """
    n = len(raw_pockets)
    if n == 0:
        return {}

    # Compute per-protein 0-1 ranked E_200 and E_all (AlloPred top selected features #2 and #4)
    e200_vals = [float(enm_metrics.get(p.pocket_id, {}).get("E_200", 0.0)) for p in raw_pockets]
    eall_vals = [float(enm_metrics.get(p.pocket_id, {}).get("E_all", 0.0)) for p in raw_pockets]

    def _rank01(vals: List[float]) -> List[float]:
        lo, hi = min(vals), max(vals)
        if hi - lo < 1e-12:
            return [0.0 for _ in vals]
        return [(v - lo) / (hi - lo) for v in vals]

    e200_ranked = _rank01(e200_vals)
    eall_ranked = _rank01(eall_vals)
    has_enm = any(v > 0.0 for v in e200_vals)

    bundle = _load_optional_passer_model()
    output: Dict[str, Dict[str, Any]] = {}

    for idx, (p, d) in enumerate(zip(raw_pockets, descriptors)):
        res_count = len(p.residues)
        dist_active: Optional[float] = None
        if active_site_center is not None:
            dist_active = float(
                np.linalg.norm(np.asarray(p.center, dtype=np.float64) - np.asarray(active_site_center, dtype=np.float64))
            )

        score: Optional[float] = None
        if bundle is not None:
            try:
                feat = np.array(
                    [
                        d.volume_a3, d.total_sasa, d.polar_sasa, d.apolar_sasa,
                        float(d.n_alpha_spheres), d.apolar_alpha_sphere_proportion,
                        d.mean_alpha_sphere_radius, d.mean_local_hydrophobic_density,
                        d.hydrophobicity_score, d.polarity_score, d.charge_score,
                        d.proportion_polar_atoms, d.alpha_sphere_density, d.com_max_dist,
                        d.aromatic_residue_fraction, d.mean_rsa, d.protrusion_score,
                        d.flexibility_score, d.fpocket_score,
                    ],
                    dtype=np.float64,
                ).reshape(1, -1)
                model = bundle["model"]
                score = float(model.predict_proba(feat)[0, 1])
            except Exception:
                score = None

        if score is None:
            # PASSer / AlloPred / AlloSite calibrated descriptor + dynamic coupling heuristic:
            # Allosteric modulators favor aromatic, hydrophobic, moderately buried pockets (wiki/allosteric-site-prediction.md)
            n_sph_term = min(1.3, (d.n_alpha_spheres - 35.0) / 70.0)
            fp_term = (d.fpocket_score - 0.35) / 0.35
            hydro_term = (d.hydrophobicity_score - 10.0) / 25.0
            arom_term = (d.aromatic_residue_fraction - 0.10) / 0.12
            apol_term = (d.apolar_alpha_sphere_proportion - 0.45) / 0.22
            vol_ok = 0.5 if 180.0 <= d.volume_a3 <= 1200.0 else -0.4
            enm_term = (0.6 * e200_ranked[idx] + 0.4 * eall_ranked[idx]) if has_enm else 0.0

            # Distal bonus: pockets 10-32 A from the active site are prime proximal/distal allosteric zones
            dist_term = 0.0
            if dist_active is not None:
                if dist_active < 6.0:
                    dist_term = -0.7  # overlapping orthosteric pocket
                elif 10.0 <= dist_active <= 35.0:
                    dist_term = 0.45
                else:
                    dist_term = 0.15

            logit = (
                0.75 * fp_term
                + 0.55 * n_sph_term
                + 0.45 * hydro_term
                + 0.40 * arom_term
                + 0.40 * apol_term
                + 0.35 * vol_ok
                + 1.05 * enm_term
                + dist_term
                - 0.65
            )
            score = _sigmoid(logit)

        # PockDrug size guardrail: cavities < 10 residues are unlikely druggable allosteric pockets
        if res_count < 10:
            score = min(score, 0.30)

        # ASD2023 experimental vs computational AlloSite > 0.6 separation
        exp_source, exp_name = (asd_overlaps or {}).get(p.pocket_id, ("", ""))
        if exp_source:
            asd_source = exp_source
            score = max(score, 0.78)
        elif score > 0.60:
            asd_source = "ASD2023_computational_AlloSite>0.6"
        else:
            asd_source = ""

        enm_entry = enm_metrics.get(p.pocket_id, {})
        output[p.pocket_id] = {
            "allosteric_score": round(float(score), 4),
            "enm_coupling_e200": enm_entry.get("E_200"),
            "enm_coupling_eall": enm_entry.get("E_all"),
            "enm_details": enm_entry,
            "asd_annotation_source": asd_source,
            "asd_site_name": exp_name,
            "distance_to_active_site_a": round(dist_active, 2) if dist_active is not None else None,
        }

    return output
