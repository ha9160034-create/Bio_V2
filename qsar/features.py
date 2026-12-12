"""Molecular featurization and OECD descriptor guardrails for Bio-Impact Analyzer (Bio_V2).

Computes circular Morgan (ECFP4) fingerprints via RDKit's modern
``rdFingerprintGenerator.GetMorganGenerator`` (zero deprecation warnings) and
deterministic curated 2D RDKit physicochemical descriptors, alongside Dearden's
collinearity pruning (r^2 > 0.8) and Topliss-Costello sample-to-feature ratio
checks (>= 5:1).

Wiki Traceability:
- wiki/qsar-modeling-and-oecd-principles.md
- wiki/applicability-domain-and-splitting.md
- wiki/scaffold-splits-admet-failures-2026.md
- wiki/chemical-structure-curation-rdkit.md
"""

from __future__ import annotations

import functools
import math
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
from rdkit import Chem
from rdkit.Chem import Descriptors, rdFingerprintGenerator

# Exclude `Ipc` because its graph-information sum overflows float32/float64 on
# larger drug/macrocycle scaffolds. Preserve deterministic RDKit descriptor order.
_EXCLUDED_DESCRIPTORS = frozenset({"Ipc"})

_DESCRIPTOR_FUNCS: Dict[str, Callable[[Chem.Mol], float]] = {
    name: fn
    for name, fn in Descriptors._descList
    if name not in _EXCLUDED_DESCRIPTORS
}

DESCRIPTOR_NAMES: List[str] = list(_DESCRIPTOR_FUNCS.keys())

_DESCRIPTOR_CLIP_BOUND: float = 1e6


def _ensure_mol(mol_or_smiles: Union[Chem.Mol, str]) -> Chem.Mol:
    """Convert a SMILES string or RDKit Mol into a valid RDKit Mol."""
    if isinstance(mol_or_smiles, Chem.Mol):
        return mol_or_smiles
    if isinstance(mol_or_smiles, str) and mol_or_smiles.strip():
        mol = Chem.MolFromSmiles(mol_or_smiles.strip())
        if mol is not None:
            return mol
    raise ValueError(f"Invalid RDKit Mol or SMILES input: {mol_or_smiles!r}")


@functools.lru_cache(maxsize=32)
def _get_morgan_generator(radius: int, nbits: int):
    """Return a cached RDKit MorganGenerator (zero deprecation warnings)."""
    return rdFingerprintGenerator.GetMorganGenerator(
        radius=int(radius),
        fpSize=int(nbits),
    )


def compute_morgan_bitvect(
    mol: Union[Chem.Mol, str],
    radius: int = 2,
    nbits: int = 2048,
):
    """Compute an RDKit ExplicitBitVect Morgan fingerprint via GetMorganGenerator.

    Args:
        mol: RDKit Mol or valid SMILES string.
        radius: Morgan circular fingerprint radius (default 2 = ECFP4).
        nbits: Bit vector length (default 2048).

    Returns:
        RDKit ExplicitBitVect.
    """
    rd_mol = _ensure_mol(mol)
    gen = _get_morgan_generator(int(radius), int(nbits))
    return gen.GetFingerprint(rd_mol)


def compute_morgan_fp(
    mol: Union[Chem.Mol, str],
    radius: int = 2,
    nbits: int = 2048,
) -> np.ndarray:
    """Compute a uint8 binary (0/1) Morgan fingerprint via GetMorganGenerator.

    Args:
        mol: RDKit Mol or valid SMILES string.
        radius: Morgan circular fingerprint radius (default 2 = ECFP4).
        nbits: Bit vector length (default 2048).

    Returns:
        1D ``np.ndarray`` of shape ``(nbits,)`` and dtype ``np.uint8``.
    """
    rd_mol = _ensure_mol(mol)
    gen = _get_morgan_generator(int(radius), int(nbits))
    arr = gen.GetFingerprintAsNumPy(rd_mol)
    return np.asarray(arr, dtype=np.uint8)


def compute_rdkit_2d_descriptors(
    mol: Union[Chem.Mol, str],
    descriptor_names: Optional[List[str]] = None,
) -> np.ndarray:
    """Compute curated RDKit 2D descriptors as float32 with NaN/Inf handling.

    Non-finite values (NaN, +/-Inf) or failed calculations are emitted as
    ``np.nan`` for downstream median imputation; extreme finite values are
    safely clipped to ``[-1e6, 1e6]``.

    Args:
        mol: RDKit Mol or valid SMILES string.
        descriptor_names: Optional subset/order of RDKit descriptor names.
            Defaults to ``DESCRIPTOR_NAMES``.

    Returns:
        1D ``np.ndarray`` of shape ``(len(names),)`` and dtype ``np.float32``.
    """
    rd_mol = _ensure_mol(mol)
    names = DESCRIPTOR_NAMES if descriptor_names is None else list(descriptor_names)
    out = np.full(len(names), np.nan, dtype=np.float32)

    for idx, name in enumerate(names):
        fn = _DESCRIPTOR_FUNCS.get(name)
        if fn is None:
            fn = getattr(Descriptors, name, None)
        if fn is None:
            continue
        try:
            val = float(fn(rd_mol))
            if not math.isfinite(val):
                out[idx] = np.nan
            else:
                if val > _DESCRIPTOR_CLIP_BOUND:
                    val = _DESCRIPTOR_CLIP_BOUND
                elif val < -_DESCRIPTOR_CLIP_BOUND:
                    val = -_DESCRIPTOR_CLIP_BOUND
                out[idx] = np.float32(val)
        except Exception:
            out[idx] = np.nan

    return out


def _apply_descriptor_preprocessing(
    physchem_raw: np.ndarray,
    desc_scaler: Any = None,
    desc_medians: Optional[np.ndarray] = None,
    selected_descriptor_indices: Optional[Sequence[int]] = None,
) -> np.ndarray:
    """Impute, optionally subset, and optionally scale a 2D descriptor matrix (N, D)."""
    X_desc = np.asarray(physchem_raw, dtype=np.float64).copy()
    is_1d = X_desc.ndim == 1
    if is_1d:
        X_desc = X_desc.reshape(1, -1)

    n_full = X_desc.shape[1]
    medians_arr = (
        None if desc_medians is None else np.asarray(desc_medians, dtype=np.float64).ravel()
    )
    idx_arr = (
        None
        if selected_descriptor_indices is None
        else np.asarray(selected_descriptor_indices, dtype=int).ravel()
    )

    # Support medians fitted either before or after column selection
    if medians_arr is not None and len(medians_arr) == n_full:
        bad = ~np.isfinite(X_desc)
        if bad.any():
            safe_med = np.where(np.isfinite(medians_arr), medians_arr, 0.0)
            X_desc = np.where(bad, safe_med[None, :], X_desc)
        if idx_arr is not None:
            X_desc = X_desc[:, idx_arr]
    else:
        if idx_arr is not None:
            X_desc = X_desc[:, idx_arr]
        if medians_arr is not None and len(medians_arr) == X_desc.shape[1]:
            bad = ~np.isfinite(X_desc)
            if bad.any():
                safe_med = np.where(np.isfinite(medians_arr), medians_arr, 0.0)
                X_desc = np.where(bad, safe_med[None, :], X_desc)

    # Guard any remaining NaN / Inf values before scaling
    X_desc = np.where(np.isfinite(X_desc), X_desc, 0.0)

    if desc_scaler is not None and X_desc.shape[1] > 0:
        X_desc = np.asarray(desc_scaler.transform(X_desc), dtype=np.float64)
        X_desc = np.where(np.isfinite(X_desc), X_desc, 0.0)

    X_desc = np.clip(X_desc, -_DESCRIPTOR_CLIP_BOUND, _DESCRIPTOR_CLIP_BOUND).astype(
        np.float32
    )
    return X_desc[0] if is_1d else X_desc


def featurize_molecule(
    mol: Union[Chem.Mol, str],
    radius: int = 2,
    nbits: int = 2048,
    descriptor_names: Optional[List[str]] = None,
    desc_scaler: Any = None,
    desc_medians: Optional[np.ndarray] = None,
    selected_descriptor_indices: Optional[Sequence[int]] = None,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Featurize a single molecule into combined ML features, Morgan bits, and raw 2D descriptors.

    Args:
        mol: RDKit Mol or SMILES string.
        radius: Morgan fingerprint radius (default 2 = ECFP4).
        nbits: Morgan fingerprint bit length (default 2048).
        descriptor_names: Optional ordered list of RDKit 2D descriptor names.
        desc_scaler: Optional fitted scikit-learn scaler (e.g. ``RobustScaler``).
        desc_medians: Optional training-fold descriptor medians for NaN imputation.
        selected_descriptor_indices: Optional collinearity-pruned descriptor indices.

    Returns:
        Tuple ``(combined_X_float32, morgan_bits_uint8, physchem_raw_float32)``.
    """
    rd_mol = _ensure_mol(mol)
    morgan_bits = compute_morgan_fp(rd_mol, radius=radius, nbits=nbits)
    physchem_raw = compute_rdkit_2d_descriptors(rd_mol, descriptor_names=descriptor_names)
    desc_proc = _apply_descriptor_preprocessing(
        physchem_raw,
        desc_scaler=desc_scaler,
        desc_medians=desc_medians,
        selected_descriptor_indices=selected_descriptor_indices,
    )
    combined_X = np.concatenate(
        [morgan_bits.astype(np.float32), desc_proc.astype(np.float32)]
    ).astype(np.float32)
    return combined_X, morgan_bits, physchem_raw


def featurize_smiles_list(
    smiles_list: Sequence[Union[str, Chem.Mol]],
    radius: int = 2,
    nbits: int = 2048,
    descriptor_names: Optional[List[str]] = None,
    desc_scaler: Any = None,
    desc_medians: Optional[np.ndarray] = None,
    selected_descriptor_indices: Optional[Sequence[int]] = None,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Batch-featurize a sequence of SMILES strings (or RDKit Mols).

    Returns:
        Tuple ``(combined_X_2d_float32, morgan_bits_2d_uint8, physchem_raw_2d_float32)``.
    """
    names = DESCRIPTOR_NAMES if descriptor_names is None else list(descriptor_names)
    n_samples = len(smiles_list)
    n_desc_raw = len(names)
    n_desc_sel = (
        len(selected_descriptor_indices)
        if selected_descriptor_indices is not None
        else n_desc_raw
    )

    if n_samples == 0:
        return (
            np.empty((0, int(nbits) + n_desc_sel), dtype=np.float32),
            np.empty((0, int(nbits)), dtype=np.uint8),
            np.empty((0, n_desc_raw), dtype=np.float32),
        )

    morgan_mat = np.zeros((n_samples, int(nbits)), dtype=np.uint8)
    raw_desc_mat = np.full((n_samples, n_desc_raw), np.nan, dtype=np.float32)

    for i, item in enumerate(smiles_list):
        rd_mol = _ensure_mol(item)
        morgan_mat[i] = compute_morgan_fp(rd_mol, radius=radius, nbits=nbits)
        raw_desc_mat[i] = compute_rdkit_2d_descriptors(rd_mol, descriptor_names=names)

    proc_desc_mat = _apply_descriptor_preprocessing(
        raw_desc_mat,
        desc_scaler=desc_scaler,
        desc_medians=desc_medians,
        selected_descriptor_indices=selected_descriptor_indices,
    )
    combined_mat = np.hstack(
        [morgan_mat.astype(np.float32), proc_desc_mat.astype(np.float32)]
    ).astype(np.float32)
    return combined_mat, morgan_mat, raw_desc_mat


def prune_collinear_descriptors(
    X_desc: np.ndarray,
    threshold_r2: float = 0.8,
) -> List[int]:
    """Prune constant and highly collinear descriptors (r^2 > threshold_r2).

    Enforces Dearden's OECD statistical guardrail
    (wiki/qsar-modeling-and-oecd-principles.md): removes zero-variance features
    and greedily retains columns whose squared Pearson correlation with all
    previously kept columns does not exceed ``threshold_r2`` (default 0.8).

    Args:
        X_desc: 2D descriptor array of shape ``(n_samples, n_descriptors)``.
        threshold_r2: Maximum allowed squared Pearson correlation (default 0.8).

    Returns:
        Sorted list of retained original descriptor column indices.
    """
    X = np.asarray(X_desc, dtype=np.float64)
    if X.ndim != 2 or X.shape[1] == 0:
        return []
    n_samples, n_features = X.shape
    if n_samples < 2:
        return list(range(n_features))

    # Median-impute NaN/Inf per column
    X_imp = X.copy()
    for j in range(n_features):
        col = X_imp[:, j]
        finite_mask = np.isfinite(col)
        if not finite_mask.any():
            X_imp[:, j] = 0.0
        elif not finite_mask.all():
            med = float(np.median(col[finite_mask]))
            X_imp[~finite_mask, j] = med

    # Drop zero-variance / constant columns
    stds = np.std(X_imp, axis=0)
    active_cols = np.where(stds > 1e-12)[0]
    if len(active_cols) == 0:
        return []
    if len(active_cols) == 1:
        return [int(active_cols[0])]

    X_active = X_imp[:, active_cols]
    # Standardize to compute exact Pearson correlation via matrix product
    X_centered = X_active - np.mean(X_active, axis=0, keepdims=True)
    norms = np.linalg.norm(X_centered, axis=0, keepdims=True)
    norms = np.where(norms > 1e-12, norms, 1.0)
    X_unit = X_centered / norms
    corr = np.clip(X_unit.T @ X_unit, -1.0, 1.0)
    r2_mat = corr * corr

    kept_local: List[int] = []
    for local_idx in range(len(active_cols)):
        if not kept_local:
            kept_local.append(local_idx)
            continue
        if np.all(r2_mat[local_idx, kept_local] <= threshold_r2):
            kept_local.append(local_idx)

    return [int(active_cols[i]) for i in kept_local]


def check_topliss_costello(
    n_samples: int,
    n_features: int,
    min_ratio: float = 5.0,
) -> Tuple[bool, float]:
    """Verify Topliss-Costello / Dearden sample-to-descriptor ratio guardrail.

    Per wiki/qsar-modeling-and-oecd-principles.md, linear QSAR models should
    maintain at least a 5:1 sample-to-descriptor ratio to prevent chance
    correlations.

    Args:
        n_samples: Number of training molecules.
        n_features: Number of model features/descriptors.
        min_ratio: Minimum acceptable ratio (default 5.0).

    Returns:
        Tuple ``(passed: bool, ratio: float)``.
    """
    if n_features <= 0:
        if n_samples > 0:
            return True, float("inf")
        return False, 0.0
    ratio = float(n_samples) / float(n_features)
    return bool(ratio >= float(min_ratio)), ratio
