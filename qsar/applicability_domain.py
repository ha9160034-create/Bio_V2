"""Dual-Axis Applicability Domain (OECD Principle 3) for Bio-Impact Analyzer (Bio_V2).

Combines fast vectorized Morgan/ECFP4 Tanimoto similarity (Axis 1: structural support)
with robust-scaled RDKit 2D physicochemical distance, k-NN local sparsity, and
Isolation Forest density outlier detection (Axis 2: physicochemical support).
Directly mitigates the Zheng et al. (2026) finding that ECFP and physicochemical
novelty correlate at only rho = 0.198.

Wiki Traceability:
- wiki/applicability-domain-and-splitting.md
- wiki/scaffold-splits-admet-failures-2026.md
- wiki/qsar-modeling-and-oecd-principles.md
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional, Sequence

import numpy as np
from sklearn.ensemble import IsolationForest
from sklearn.preprocessing import RobustScaler

from safety.schemas import DualAxisADResult

# Use native NumPy 2.x bitwise_count (CPU POPCNT) when available, with LUT fallback.
_HAS_BITWISE_COUNT: bool = hasattr(np, "bitwise_count")
_POPCOUNT_LUT: np.ndarray = (
    np.unpackbits(np.arange(256, dtype=np.uint8)[:, None], axis=1)
    .sum(axis=1)
    .astype(np.uint16)
)


def _packed_row_popcount(packed: np.ndarray) -> np.ndarray:
    """Return per-row bit popcount of a 1D or 2D packed uint8 array."""
    if _HAS_BITWISE_COUNT:
        return np.bitwise_count(packed).sum(axis=-1, dtype=np.int32)
    return _POPCOUNT_LUT[packed].sum(axis=-1, dtype=np.int32)


class DualAxisAD:
    """Dual-Axis Applicability Domain combining ECFP4 Tanimoto + physchem density.

    Axis 1 (Structural): Exact packed-bit Tanimoto similarity against training
        Morgan/ECFP4 fingerprints (`max_tanimoto`, `mean_top5_tanimoto`).
    Axis 2 (Physicochemical): Median-imputed ``RobustScaler`` Euclidean distance to
        training median center (`p95`/`p99`), ``k_neighbors``-NN local sparsity
        (`p95`/`p99`), and ``IsolationForest(contamination=0.05)`` outlier score (`p01`).
    """

    def __init__(self) -> None:
        self.is_fitted_: bool = False
        self.tanimoto_in_domain: float = 0.40
        self.tanimoto_borderline: float = 0.30
        self.k_neighbors: int = 10
        self.random_state: int = 42
        self.n_train_: int = 0
        self.fp_nbits_: int = 0
        self.n_desc_raw_: int = 0

        # Structural axis state (packed uint8 bits for fast vectorized Tanimoto)
        self._packed_fp: Optional[np.ndarray] = None
        self._train_popcounts: Optional[np.ndarray] = None
        self._inchikeys: Optional[List[str]] = None
        self._smiles: Optional[List[str]] = None

        # Physicochemical axis state
        self._desc_medians: Optional[np.ndarray] = None
        self._active_desc_mask: Optional[np.ndarray] = None
        self._scaler: Optional[RobustScaler] = None
        self._train_scaled_desc: Optional[np.ndarray] = None
        self._train_desc_sq_norms: Optional[np.ndarray] = None
        self._center: Optional[np.ndarray] = None
        self._p95_dist: float = 0.0
        self._p99_dist: float = 0.0
        self._knn_p95: float = 0.0
        self._knn_p99: float = 0.0
        self._iso_forest: Optional[IsolationForest] = None
        self._iso_p01: float = 0.0

    def fit(
        self,
        morgan_bits: np.ndarray,
        physchem_desc: np.ndarray,
        inchikeys: Optional[Sequence[str]] = None,
        smiles: Optional[Sequence[str]] = None,
        tanimoto_in_domain: float = 0.40,
        tanimoto_borderline: float = 0.30,
        k_neighbors: int = 10,
        random_state: int = 42,
    ) -> "DualAxisAD":
        """Fit structural and physicochemical Applicability Domain boundaries.

        Args:
            morgan_bits: 2D array ``(N, nbits)`` of binary 0/1 Morgan fingerprint bits.
            physchem_desc: 2D array ``(N, D)`` of raw RDKit 2D physicochemical descriptors.
            inchikeys: Optional sequence of length ``N`` for nearest-neighbor provenance.
            smiles: Optional sequence of length ``N`` for nearest-neighbor provenance.
            tanimoto_in_domain: Structural In-Domain threshold (default 0.40).
            tanimoto_borderline: Structural Out-of-Domain threshold (default 0.30).
            k_neighbors: Number of nearest neighbors for physchem local sparsity (default 10).
            random_state: Random seed for IsolationForest (default 42).

        Returns:
            Fitted ``DualAxisAD`` instance.
        """
        bits = np.asarray(morgan_bits, dtype=np.uint8)
        desc = np.asarray(physchem_desc, dtype=np.float64)
        if bits.ndim != 2 or desc.ndim != 2:
            raise ValueError("morgan_bits and physchem_desc must both be 2D arrays.")
        if bits.shape[0] != desc.shape[0]:
            raise ValueError(
                f"Sample count mismatch: morgan_bits has {bits.shape[0]}, "
                f"physchem_desc has {desc.shape[0]}."
            )
        if bits.shape[0] == 0:
            raise ValueError("Cannot fit DualAxisAD on an empty training set.")

        n_samples, nbits = bits.shape
        n_desc = desc.shape[1]

        self.n_train_ = int(n_samples)
        self.fp_nbits_ = int(nbits)
        self.n_desc_raw_ = int(n_desc)
        self.tanimoto_in_domain = float(tanimoto_in_domain)
        self.tanimoto_borderline = float(tanimoto_borderline)
        self.k_neighbors = max(1, int(k_neighbors))
        self.random_state = int(random_state)

        # Axis 1: Pack binary fingerprints into compact uint8 bytes + popcounts
        bits_bin = (bits > 0).astype(np.uint8)
        self._packed_fp = np.packbits(bits_bin, axis=1)
        self._train_popcounts = _packed_row_popcount(self._packed_fp)
        self._inchikeys = (
            [str(x) for x in inchikeys] if inchikeys is not None else None
        )
        self._smiles = [str(x) for x in smiles] if smiles is not None else None

        # Axis 2: Median imputation + RobustScaler + k-NN sparsity + IsolationForest
        medians = np.zeros(n_desc, dtype=np.float64)
        desc_imp = desc.copy()
        for j in range(n_desc):
            col = desc_imp[:, j]
            finite = np.isfinite(col)
            if finite.any():
                med = float(np.median(col[finite]))
                medians[j] = med
                if not finite.all():
                    desc_imp[~finite, j] = med
            else:
                medians[j] = 0.0
                desc_imp[:, j] = 0.0

        self._desc_medians = medians
        stds = np.std(desc_imp, axis=0)
        active_mask = stds > 1e-12
        if not active_mask.any():
            active_mask = np.ones(n_desc, dtype=bool)
        self._active_desc_mask = active_mask

        scaler = RobustScaler()
        X_scaled = scaler.fit_transform(desc_imp[:, active_mask])
        X_scaled = np.where(np.isfinite(X_scaled), X_scaled, 0.0)
        X_scaled = np.clip(X_scaled, -1e4, 1e4).astype(np.float32)

        self._scaler = scaler
        self._train_scaled_desc = X_scaled
        self._train_desc_sq_norms = np.einsum("ij,ij->i", X_scaled, X_scaled).astype(
            np.float64
        )
        self._center = np.median(X_scaled, axis=0).astype(np.float32)

        # Distance from training median center (95th & 99th percentiles)
        d_center = np.linalg.norm(
            X_scaled - self._center[None, :], axis=1
        ).astype(np.float64)
        self._p95_dist = float(np.percentile(d_center, 95))
        self._p99_dist = float(np.percentile(d_center, 99))

        # Local k-NN sparsity in scaled physchem space (excluding self)
        if n_samples <= 1:
            self._knn_p95 = 0.0
            self._knn_p99 = 0.0
        else:
            k_eff = min(self.k_neighbors, n_samples - 1)
            knn_means = self._compute_train_knn_sparsity(X_scaled, k_eff)
            self._knn_p95 = float(np.percentile(knn_means, 95))
            self._knn_p99 = float(np.percentile(knn_means, 99))

        # IsolationForest density outlier detector
        iso = IsolationForest(
            n_estimators=100,
            contamination=0.05,
            random_state=self.random_state,
            n_jobs=1,
        )
        iso.fit(X_scaled)
        iso_scores = iso.decision_function(X_scaled)
        self._iso_forest = iso
        self._iso_p01 = float(np.percentile(iso_scores, 1))

        self.is_fitted_ = True
        return self

    @staticmethod
    def _compute_train_knn_sparsity(X_scaled: np.ndarray, k_eff: int) -> np.ndarray:
        """Compute leave-one-out k-NN mean Euclidean distances in memory-safe batches."""
        n = X_scaled.shape[0]
        X64 = X_scaled.astype(np.float64)
        sq_norms = np.sum(X64 * X64, axis=1)
        out = np.zeros(n, dtype=np.float64)
        batch_size = 512

        for start in range(0, n, batch_size):
            end = min(start + batch_size, n)
            block = X64[start:end]
            # ||a - b||^2 = ||a||^2 + ||b||^2 - 2 a.b
            d2 = (
                sq_norms[start:end, None]
                + sq_norms[None, :]
                - 2.0 * (block @ X64.T)
            )
            np.maximum(d2, 0.0, out=d2)
            # Exclude self distance along the diagonal
            for r in range(end - start):
                d2[r, start + r] = np.inf
            nearest_k_d2 = np.partition(d2, kth=k_eff - 1, axis=1)[:, :k_eff]
            out[start:end] = np.mean(np.sqrt(nearest_k_d2), axis=1)

        return out

    def _transform_physchem_1d(self, physchem_1d: np.ndarray) -> np.ndarray:
        """Impute and RobustScale a single raw physicochemical descriptor vector."""
        vec = np.asarray(physchem_1d, dtype=np.float64).ravel().copy()
        if vec.shape[0] != self.n_desc_raw_:
            raise ValueError(
                f"Expected {self.n_desc_raw_} physicochemical descriptors, got {vec.shape[0]}."
            )
        assert self._desc_medians is not None
        assert self._active_desc_mask is not None
        assert self._scaler is not None

        bad = ~np.isfinite(vec)
        if bad.any():
            vec[bad] = self._desc_medians[bad]
        scaled = self._scaler.transform(vec[self._active_desc_mask].reshape(1, -1)).ravel()
        scaled = np.where(np.isfinite(scaled), scaled, 0.0)
        return np.clip(scaled, -1e4, 1e4).astype(np.float32)

    def assess(
        self,
        morgan_bits_1d: np.ndarray,
        physchem_1d: np.ndarray,
        top_k: int = 5,
    ) -> DualAxisADResult:
        """Assess a query molecule on both structural and physicochemical AD axes.

        Args:
            morgan_bits_1d: 1D binary Morgan fingerprint array of shape ``(nbits,)``.
            physchem_1d: 1D raw RDKit 2D physicochemical descriptor array.
            top_k: Number of nearest training neighbors to report (default 5).

        Returns:
            ``safety.schemas.DualAxisADResult`` instance with explicit status,
            confidence tier, axis metrics, nearest neighbors, and warnings.
        """
        if not self.is_fitted_:
            raise RuntimeError("DualAxisAD must be fitted before calling assess().")
        assert self._packed_fp is not None
        assert self._train_popcounts is not None
        assert self._train_scaled_desc is not None
        assert self._center is not None
        assert self._iso_forest is not None

        q_bits = np.asarray(morgan_bits_1d, dtype=np.uint8).ravel()
        if q_bits.shape[0] != self.fp_nbits_:
            raise ValueError(
                f"Expected {self.fp_nbits_}-bit Morgan fingerprint, got {q_bits.shape[0]}."
            )

        # Axis 1: Exact vectorized Tanimoto via packed uint8 bits + POPCNT
        q_packed = np.packbits((q_bits > 0).astype(np.uint8))
        q_pop = int(_packed_row_popcount(q_packed))
        inter = _packed_row_popcount(np.bitwise_and(self._packed_fp, q_packed))
        union = self._train_popcounts + q_pop - inter
        tanimotos = np.where(union > 0, inter / np.maximum(union, 1), 0.0).astype(
            np.float64
        )

        # Top-k nearest structural neighbors
        k_report = min(max(1, int(top_k)), self.n_train_)
        k_top5 = min(5, self.n_train_)
        k_need = max(k_report, k_top5)
        if k_need < self.n_train_:
            cand_idx = np.argpartition(tanimotos, -k_need)[-k_need:]
            top_idx = cand_idx[np.argsort(tanimotos[cand_idx])[::-1]]
        else:
            top_idx = np.argsort(tanimotos)[::-1]

        max_tanimoto = float(tanimotos[top_idx[0]])
        mean_top5_tanimoto = float(np.mean(tanimotos[top_idx[:k_top5]]))

        nearest_neighbors: List[Dict[str, Any]] = []
        for rank_idx, tr_idx in enumerate(top_idx[:k_report], start=1):
            nn_entry: Dict[str, Any] = {
                "rank": rank_idx,
                "train_index": int(tr_idx),
                "tanimoto": round(float(tanimotos[tr_idx]), 4),
            }
            if self._inchikeys is not None and tr_idx < len(self._inchikeys):
                nn_entry["inchikey"] = self._inchikeys[tr_idx]
            if self._smiles is not None and tr_idx < len(self._smiles):
                nn_entry["smiles"] = self._smiles[tr_idx]
            nearest_neighbors.append(nn_entry)

        # Axis 2: Scaled physicochemical distance, k-NN sparsity & IsolationForest
        q_scaled = self._transform_physchem_1d(physchem_1d)
        physchem_distance = float(np.linalg.norm(q_scaled - self._center))

        if self._train_desc_sq_norms is not None:
            q_sq = float(np.dot(q_scaled, q_scaled))
            d2 = (
                self._train_desc_sq_norms
                + q_sq
                - 2.0 * (self._train_scaled_desc @ q_scaled).astype(np.float64)
            )
            np.maximum(d2, 0.0, out=d2)
            k_eff = min(self.k_neighbors, self.n_train_)
            if k_eff < self.n_train_:
                knn_d2 = np.partition(d2, kth=k_eff - 1)[:k_eff]
            else:
                knn_d2 = d2
            physchem_knn_sparsity = float(np.mean(np.sqrt(knn_d2)))
        else:
            diffs = self._train_scaled_desc - q_scaled[None, :]
            dists_to_train = np.linalg.norm(diffs, axis=1).astype(np.float64)
            k_eff = min(self.k_neighbors, self.n_train_)
            if k_eff < self.n_train_:
                knn_dists = np.partition(dists_to_train, kth=k_eff - 1)[:k_eff]
            else:
                knn_dists = dists_to_train
            physchem_knn_sparsity = float(np.mean(knn_dists))

        # Single decision_function pass (in sklearn, predict == -1 iff decision_function < 0)
        q_2d = q_scaled.reshape(1, -1)
        iso_score = float(self._iso_forest.decision_function(q_2d)[0])
        iso_outlier = iso_score < 0.0
        iso_extreme_outlier = bool(iso_outlier and (iso_score < self._iso_p01))

        # Dual-Axis Decision Rule (exact OECD / Zheng et al. 2026 guardrails)
        ood_reasons: List[str] = []
        borderline_reasons: List[str] = []

        if max_tanimoto < self.tanimoto_borderline:
            ood_reasons.append(
                f"Structural OOD: max ECFP4 Tanimoto {max_tanimoto:.3f} < "
                f"{self.tanimoto_borderline:.2f}"
            )
        elif max_tanimoto < self.tanimoto_in_domain:
            borderline_reasons.append(
                f"Structural borderline: max ECFP4 Tanimoto {max_tanimoto:.3f} < "
                f"{self.tanimoto_in_domain:.2f}"
            )

        if physchem_distance > self._p99_dist:
            ood_reasons.append(
                f"Physicochemical OOD: scaled center distance {physchem_distance:.2f} > "
                f"p99 ({self._p99_dist:.2f})"
            )
        elif physchem_distance > self._p95_dist:
            borderline_reasons.append(
                f"Physicochemical borderline: scaled center distance {physchem_distance:.2f} > "
                f"p95 ({self._p95_dist:.2f})"
            )

        if physchem_knn_sparsity > self._knn_p99:
            ood_reasons.append(
                f"Local sparsity OOD: {k_eff}-NN distance {physchem_knn_sparsity:.2f} > "
                f"p99 ({self._knn_p99:.2f})"
            )
        elif physchem_knn_sparsity > self._knn_p95:
            borderline_reasons.append(
                f"Local sparsity borderline: {k_eff}-NN distance {physchem_knn_sparsity:.2f} > "
                f"p95 ({self._knn_p95:.2f})"
            )

        if iso_extreme_outlier:
            ood_reasons.append(
                f"Density OOD: IsolationForest outlier score {iso_score:.3f} < "
                f"p01 ({self._iso_p01:.3f})"
            )
        elif iso_outlier:
            borderline_reasons.append(
                f"Density borderline: IsolationForest flagged physicochemical outlier "
                f"(score {iso_score:.3f})"
            )

        structural_in_domain = bool(max_tanimoto >= self.tanimoto_in_domain)
        physchem_in_domain = bool(
            (physchem_distance <= self._p95_dist)
            and (physchem_knn_sparsity <= self._knn_p95)
            and (not iso_outlier)
        )

        all_warnings = ood_reasons + borderline_reasons
        if ood_reasons:
            ad_status = "Out-of-Domain"
            in_domain = False
            confidence_tier = "Low"
            warning_str = "Out-of-Domain (Low Confidence): " + "; ".join(all_warnings)
        elif borderline_reasons:
            ad_status = "Borderline"
            in_domain = False
            confidence_tier = "Medium"
            warning_str = "Borderline Applicability Domain (Medium Confidence): " + "; ".join(
                all_warnings
            )
        else:
            ad_status = "In-Domain"
            in_domain = True
            confidence_tier = "High"
            warning_str = ""

        return DualAxisADResult(
            in_domain=in_domain,
            ad_status=ad_status,
            confidence_tier=confidence_tier,
            max_tanimoto=round(max_tanimoto, 4),
            mean_top5_tanimoto=round(mean_top5_tanimoto, 4),
            tanimoto_threshold=float(self.tanimoto_in_domain),
            structural_in_domain=structural_in_domain,
            physchem_distance=round(physchem_distance, 4),
            physchem_knn_sparsity=round(physchem_knn_sparsity, 4),
            physchem_distance_threshold=round(float(self._p95_dist), 4),
            physchem_in_domain=physchem_in_domain,
            nearest_neighbors=nearest_neighbors,
            warning=warning_str,
            warnings=all_warnings,
        )
