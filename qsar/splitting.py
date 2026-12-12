"""Out-of-distribution molecular dataset splitters and Y-scrambling checks for Bio_V2.

Implements Bemis-Murcko scaffold splitting with deterministic acyclic descriptor-space
cell partitioning (<= 50 molecules/cell), the exact Zheng et al. (2026) label-free
70/10/20 structural-frontier split, chronological temporal splitting, and OECD
Principle 4 Y-scrambling randomization validation.

Wiki Traceability:
- wiki/applicability-domain-and-splitting.md
- wiki/scaffold-splits-admet-failures-2026.md
- wiki/qsar-modeling-and-oecd-principles.md
"""

from __future__ import annotations

from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors
from rdkit.Chem.Scaffolds import MurckoScaffold
from scipy.spatial.distance import cdist
from scipy.stats import rankdata
from sklearn.preprocessing import RobustScaler


def bemis_murcko_scaffold(smiles: str) -> str:
    """Compute the generic-chirality-free Bemis-Murcko scaffold SMILES.

    Returns ``""`` for acyclic compounds or unparseable SMILES strings.
    """
    if not isinstance(smiles, str) or not smiles.strip():
        return ""
    mol = Chem.MolFromSmiles(smiles.strip())
    if mol is None:
        return ""
    try:
        return MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False) or ""
    except Exception:
        return ""


def _validate_frac(frac: Tuple[float, float, float]) -> Tuple[float, float, float]:
    if len(frac) != 3:
        raise ValueError(f"frac must be a 3-tuple (train, val, test), got {frac!r}")
    f_tr, f_va, f_te = float(frac[0]), float(frac[1]), float(frac[2])
    if f_tr < 0 or f_va < 0 or f_te < 0:
        raise ValueError(f"frac entries must be non-negative, got {frac!r}")
    total = f_tr + f_va + f_te
    if abs(total - 1.0) > 1e-3:
        raise ValueError(f"frac must sum to 1.0, got {total:.4f} from {frac!r}")
    return f_tr / total, f_va / total, f_te / total


def _impute_and_robust_scale(desc_matrix: np.ndarray) -> np.ndarray:
    """Median-impute non-finite values and apply RobustScaler safely."""
    X = np.asarray(desc_matrix, dtype=np.float64).copy()
    if X.ndim == 1:
        X = X.reshape(-1, 1)
    n_samples, n_features = X.shape
    if n_samples == 0 or n_features == 0:
        return np.zeros((n_samples, max(n_features, 1)), dtype=np.float64)

    for j in range(n_features):
        col = X[:, j]
        finite = np.isfinite(col)
        if not finite.any():
            X[:, j] = 0.0
        elif not finite.all():
            X[~finite, j] = float(np.median(col[finite]))

    stds = np.std(X, axis=0)
    active = stds > 1e-12
    if not active.any():
        return np.zeros((n_samples, 1), dtype=np.float64)

    X_active = X[:, active]
    scaler = RobustScaler()
    X_scaled = scaler.fit_transform(X_active)
    X_scaled = np.where(np.isfinite(X_scaled), X_scaled, 0.0)
    return np.clip(X_scaled, -1e4, 1e4)


def _basic_physchem_matrix(smiles_list: Sequence[str], indices: Sequence[int]) -> np.ndarray:
    """Compute lightweight 6D RDKit physchem descriptors for acyclic cell partitioning."""
    rows = np.zeros((len(indices), 6), dtype=np.float64)
    for k, idx in enumerate(indices):
        smi = smiles_list[idx]
        mol = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
        if mol is None:
            continue
        rows[k, 0] = Descriptors.MolWt(mol)
        rows[k, 1] = Descriptors.MolLogP(mol)
        rows[k, 2] = Descriptors.TPSA(mol)
        rows[k, 3] = float(Descriptors.NumHDonors(mol))
        rows[k, 4] = float(Descriptors.NumHAcceptors(mol))
        rows[k, 5] = float(Descriptors.NumRotatableBonds(mol))
    return _impute_and_robust_scale(rows)


def _recursive_kd_cells(
    indices: List[int],
    coords: np.ndarray,
    max_cell_size: int,
) -> List[List[int]]:
    """Deterministically partition indices into descriptor-space cells <= max_cell_size."""
    if len(indices) <= max_cell_size:
        return [indices]

    sub_coords = coords[indices]
    variances = np.var(sub_coords, axis=0)
    split_axis = int(np.argmax(variances))
    axis_vals = sub_coords[:, split_axis]

    # Stable deterministic sort by (coordinate, original_index) and exact median bisection
    order = sorted(range(len(indices)), key=lambda i: (float(axis_vals[i]), indices[i]))
    mid = len(order) // 2
    left = [indices[i] for i in order[:mid]]
    right = [indices[i] for i in order[mid:]]
    return _recursive_kd_cells(left, coords, max_cell_size) + _recursive_kd_cells(
        right, coords, max_cell_size
    )


def _build_scaffold_groups(
    smiles_list: Sequence[str],
    scaled_desc: Optional[np.ndarray] = None,
    max_acyclic_cell: int = 50,
) -> Dict[str, List[int]]:
    """Group molecule indices by Bemis-Murcko scaffold with acyclic cell partitioning.

    Per Zheng et al. (2026) (wiki/scaffold-splits-admet-failures-2026.md), empty-scaffold
    (acyclic) molecules are partitioned into deterministic descriptor-space cells of
    at most ``max_acyclic_cell`` molecules (default 50) rather than lumped into one
    heterogeneous bucket.
    """
    max_cell = max(1, int(max_acyclic_cell))
    groups: Dict[str, List[int]] = {}
    acyclic_indices: List[int] = []

    for idx, smi in enumerate(smiles_list):
        scaf = bemis_murcko_scaffold(smi)
        if not scaf:
            acyclic_indices.append(idx)
        else:
            groups.setdefault(scaf, []).append(idx)

    if acyclic_indices:
        if len(acyclic_indices) <= max_cell:
            groups["__acyclic_cell_0"] = acyclic_indices
        else:
            if scaled_desc is not None and len(scaled_desc) == len(smiles_list):
                coords = scaled_desc
                local_indices = acyclic_indices
                cells = _recursive_kd_cells(local_indices, coords, max_cell)
            else:
                local_coords = _basic_physchem_matrix(smiles_list, acyclic_indices)
                local_positions = list(range(len(acyclic_indices)))
                local_cells = _recursive_kd_cells(local_positions, local_coords, max_cell)
                cells = [[acyclic_indices[p] for p in cell] for cell in local_cells]

            for cell_id, cell_members in enumerate(cells):
                groups[f"__acyclic_cell_{cell_id}"] = cell_members

    return groups


def _assign_groups_by_target_counts(
    ordered_groups: List[List[int]],
    n_total: int,
    frac: Tuple[float, float, float],
    fill_order: Tuple[str, str, str] = ("train", "val", "test"),
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Assign disjoint scaffold groups into (train, val, test) matching target fractions."""
    targets = {
        "train": int(round(frac[0] * n_total)),
        "val": int(round(frac[1] * n_total)),
        "test": n_total - int(round(frac[0] * n_total)) - int(round(frac[1] * n_total)),
    }
    buckets: Dict[str, List[int]] = {"train": [], "val": [], "test": []}

    b0, b1, b2 = fill_order
    t0 = targets[b0]
    t1 = targets[b1]
    n_groups = len(ordered_groups)

    # Reserve at least 1 group for subsequent non-zero buckets when enough groups exist
    reserve_after_0 = (1 if (frac[1 if b1 == "val" else 2] > 0) else 0) + (
        1 if (frac[2 if b2 == "test" else 0] > 0) else 0
    )
    reserve_after_1 = 1 if (
        (b2 == "test" and frac[2] > 0)
        or (b2 == "train" and frac[0] > 0)
        or (b2 == "val" and frac[1] > 0)
    ) else 0

    for g_idx, grp in enumerate(ordered_groups):
        remaining_after_this = n_groups - g_idx - 1
        if (
            len(buckets[b0]) < t0
            and remaining_after_this >= reserve_after_0
        ):
            buckets[b0].extend(grp)
        elif (
            len(buckets[b1]) < t1
            and remaining_after_this >= reserve_after_1
        ):
            buckets[b1].extend(grp)
        else:
            buckets[b2].extend(grp)

    return (
        np.asarray(buckets["train"], dtype=int),
        np.asarray(buckets["val"], dtype=int),
        np.asarray(buckets["test"], dtype=int),
    )


def scaffold_split(
    smiles_list: Sequence[str],
    desc_matrix: Optional[np.ndarray] = None,
    frac: Tuple[float, float, float] = (0.7, 0.1, 0.2),
    max_acyclic_cell: int = 50,
    seed: int = 42,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Bemis-Murcko scaffold split with deterministic acyclic cell partitioning.

    Matches the ratio- and group-matched 70/10/20 scaffold control protocol in
    Zheng et al. (2026) (wiki/scaffold-splits-admet-failures-2026.md): acyclic
    compounds are partitioned into descriptor-space cells of ``<= max_acyclic_cell``
    molecules before group assignment.

    Args:
        smiles_list: Sequence of curated SMILES strings.
        desc_matrix: Optional 2D descriptor matrix for acyclic cell partitioning.
        frac: Target ``(train, val, test)`` fractions summing to 1.0.
        max_acyclic_cell: Maximum number of acyclic molecules per cell (default 50).
        seed: Random seed for reproducible scaffold-group ordering.

    Returns:
        Disjoint integer index arrays ``(train_idx, val_idx, test_idx)``.
    """
    frac_norm = _validate_frac(frac)
    n_total = len(smiles_list)
    if n_total == 0:
        empty = np.empty(0, dtype=int)
        return empty, empty.copy(), empty.copy()

    scaled_desc = _impute_and_robust_scale(desc_matrix) if desc_matrix is not None else None
    groups = _build_scaffold_groups(
        smiles_list,
        scaled_desc=scaled_desc,
        max_acyclic_cell=max_acyclic_cell,
    )

    # Sort deterministically by canonical scaffold key, then shuffle with seed
    keys = sorted(groups.keys())
    rng = np.random.default_rng(seed)
    perm = rng.permutation(len(keys))
    ordered_groups = [groups[keys[i]] for i in perm]

    return _assign_groups_by_target_counts(
        ordered_groups,
        n_total=n_total,
        frac=frac_norm,
        fill_order=("train", "val", "test"),
    )


def structural_frontier_split(
    smiles_list: Sequence[str],
    desc_matrix: np.ndarray,
    frac: Tuple[float, float, float] = (0.7, 0.1, 0.2),
    k_neighbors: int = 10,
    max_acyclic_cell: int = 50,
    seed: int = 42,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Label-free Zheng et al. (2026) Structural-Frontier 70/10/20 split.

    Implements the exact algorithm from wiki/scaffold-splits-admet-failures-2026.md:
    1. Robustly scale ``desc_matrix`` (median-imputed ``RobustScaler``).
    2. Group molecules by Bemis-Murcko scaffold with deterministic acyclic cell
       partitioning (``<= max_acyclic_cell`` molecules/cell).
    3. Compute each scaffold group's median center ``c_s``.
    4. Compute global remoteness ``r_s = ||c_s - median(c)||_2`` and local sparsity
       ``d_s`` (mean Euclidean distance to the ``k_neighbors=10`` nearest scaffold
       centers, excluding self).
    5. Compute frontier score ``q_s = 0.5 * rank_01(r_s) + 0.5 * rank_01(d_s)``.
    6. Assign the highest-``q_s`` ``frac[2]`` (20%) groups to **test**, the next
       ``frac[1]`` (10%) to **val**, and the inner ``frac[0]`` (70%) to **train**.

    Args:
        smiles_list: Sequence of curated SMILES strings.
        desc_matrix: 2D physicochemical descriptor matrix ``(n_samples, n_desc)``.
        frac: Target ``(train, val, test)`` fractions summing to 1.0 (default 70/10/20).
        k_neighbors: Number of nearest scaffold centers for local sparsity (default 10).
        max_acyclic_cell: Maximum acyclic molecules per descriptor-space cell (default 50).
        seed: Accepted for API symmetry with ``scaffold_split`` (algorithm is deterministic).

    Returns:
        Disjoint integer index arrays ``(train_idx, val_idx, test_idx)``.
    """
    _ = seed  # Algorithm is strictly deterministic and label-free
    frac_norm = _validate_frac(frac)
    n_total = len(smiles_list)
    if n_total == 0:
        empty = np.empty(0, dtype=int)
        return empty, empty.copy(), empty.copy()

    if desc_matrix is None or len(desc_matrix) != n_total:
        raise ValueError(
            "desc_matrix must be provided with length matching smiles_list "
            f"(got {0 if desc_matrix is None else len(desc_matrix)} vs {n_total})."
        )

    scaled_desc = _impute_and_robust_scale(desc_matrix)
    groups = _build_scaffold_groups(
        smiles_list,
        scaled_desc=scaled_desc,
        max_acyclic_cell=max_acyclic_cell,
    )

    keys = sorted(groups.keys())
    n_scaffolds = len(keys)
    centers = np.vstack([np.median(scaled_desc[groups[k]], axis=0) for k in keys])

    # Global remoteness r_s from global median scaffold center
    global_center = np.median(centers, axis=0)
    r_s = np.linalg.norm(centers - global_center[None, :], axis=1)

    # Local sparsity d_s: mean distance to k_neighbors nearest other scaffold centers
    if n_scaffolds <= 1:
        d_s = np.zeros(n_scaffolds, dtype=np.float64)
        q_s = np.zeros(n_scaffolds, dtype=np.float64)
    else:
        dist_mat = cdist(centers, centers, metric="euclidean")
        np.fill_diagonal(dist_mat, np.inf)
        k_eff = min(max(1, int(k_neighbors)), n_scaffolds - 1)
        nearest_k = np.partition(dist_mat, kth=k_eff - 1, axis=1)[:, :k_eff]
        d_s = np.mean(nearest_k, axis=1)

        # Rank-normalize onto [0, 1]
        denom = float(n_scaffolds - 1)
        rank_r = (rankdata(r_s, method="average") - 1.0) / denom
        rank_d = (rankdata(d_s, method="average") - 1.0) / denom
        q_s = 0.5 * rank_r + 0.5 * rank_d

    # Sort scaffold groups by descending frontier score q_s (deterministic tie-break by key)
    order = sorted(range(n_scaffolds), key=lambda i: (-float(q_s[i]), keys[i]))
    ordered_groups = [groups[keys[i]] for i in order]

    # Assign highest-q_s -> test, next -> val, inner lowest-q_s -> train
    return _assign_groups_by_target_counts(
        ordered_groups,
        n_total=n_total,
        frac=frac_norm,
        fill_order=("test", "val", "train"),
    )


def temporal_split(
    years: Sequence[Any],
    frac: Tuple[float, float, float] = (0.7, 0.1, 0.2),
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Chronological prospective temporal split (oldest -> train, middle -> val, newest -> test).

    Supports ChEMBL ``DOCS.YEAR`` / ``CHEMBL_RELEASE_ID`` time-split evaluation
    (wiki/applicability-domain-and-splitting.md; wiki/chembl-bioactivity-curation.md).

    Args:
        years: Sequence of publication years or numeric timestamps.
        frac: Target ``(train, val, test)`` fractions summing to 1.0.

    Returns:
        Disjoint integer index arrays ``(train_idx, val_idx, test_idx)``.
    """
    frac_norm = _validate_frac(frac)
    n_total = len(years)
    if n_total == 0:
        empty = np.empty(0, dtype=int)
        return empty, empty.copy(), empty.copy()

    yr_arr = np.asarray(years, dtype=np.float64)
    # Place missing/NaN years at the beginning (earliest) deterministically
    sort_keys = np.where(np.isfinite(yr_arr), yr_arr, -np.inf)
    order = np.argsort(sort_keys, kind="mergesort")

    n_train = int(round(frac_norm[0] * n_total))
    n_val = int(round(frac_norm[1] * n_total))
    n_train = min(n_train, n_total)
    n_val = min(n_val, n_total - n_train)

    train_idx = order[:n_train].astype(int)
    val_idx = order[n_train : n_train + n_val].astype(int)
    test_idx = order[n_train + n_val :].astype(int)
    return train_idx, val_idx, test_idx


def y_scrambling_check(
    fit_score_fn: Callable[[np.ndarray, np.ndarray, np.ndarray, np.ndarray], float],
    X_train: np.ndarray,
    y_train: np.ndarray,
    X_val: np.ndarray,
    y_val: np.ndarray,
    task_type: str = "classification",
    n_iter: int = 5,
    seed: int = 42,
) -> Dict[str, Any]:
    """OECD Principle 4 Y-scrambling (target randomization) validation check.

    Repeatedly permutes ``y_train`` and re-evaluates ``fit_score_fn`` to rule out
    chance correlations (wiki/qsar-modeling-and-oecd-principles.md).

    Args:
        fit_score_fn: Callable ``(X_train, y_train, X_val, y_val) -> float`` returning
            a scalar validation metric (e.g. AUROC/PRC-AUC for classification;
            R^2/Spearman/MAE for regression).
        X_train: Training feature matrix.
        y_train: Training labels/targets.
        X_val: Validation feature matrix.
        y_val: Validation labels/targets.
        task_type: ``"classification"`` or ``"regression"``.
        n_iter: Number of random label permutations (default 5).
        seed: Random seed for reproducible permutations.

    Returns:
        Dictionary with ``original_score``, ``scrambled_scores``, ``scrambled_mean``,
        ``scrambled_std``, ``score_delta``, ``n_iter``, ``task_type``, and ``passed``.
    """
    task = str(task_type).strip().lower()
    if task not in {"classification", "regression"}:
        raise ValueError(
            f"Unsupported task_type '{task_type}'. Expected 'classification' or 'regression'."
        )

    y_tr_arr = np.asarray(y_train)
    original_score = float(fit_score_fn(X_train, y_tr_arr, X_val, y_val))

    rng = np.random.default_rng(seed)
    scrambled_scores: List[float] = []
    for _ in range(max(1, int(n_iter))):
        y_perm = rng.permutation(y_tr_arr)
        scrambled_scores.append(float(fit_score_fn(X_train, y_perm, X_val, y_val)))

    scrambled_mean = float(np.mean(scrambled_scores))
    scrambled_std = float(np.std(scrambled_scores))
    score_delta = float(original_score - scrambled_mean)

    if task == "classification":
        # Genuine classifier should significantly outperform randomized chance baseline
        passed = bool(
            np.isfinite(original_score)
            and np.isfinite(scrambled_mean)
            and (original_score > scrambled_mean + max(0.05, scrambled_std))
        )
    else:
        # Works for both higher-is-better (R^2/Spearman) and lower-is-better (MAE/RMSE)
        passed = bool(
            np.isfinite(original_score)
            and np.isfinite(scrambled_mean)
            and (abs(score_delta) > max(1e-6, scrambled_std))
        )

    return {
        "original_score": original_score,
        "scrambled_scores": scrambled_scores,
        "scrambled_mean": scrambled_mean,
        "scrambled_std": scrambled_std,
        "score_delta": score_delta,
        "n_iter": int(max(1, int(n_iter))),
        "task_type": task,
        "passed": passed,
    }
