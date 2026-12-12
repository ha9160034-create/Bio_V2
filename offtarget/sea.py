"""Multi-fingerprint Similarity Ensemble Approach (SEA) and Morgan2 maxTC
off-target screening engine over the Safety44 panel for Bio-Impact Analyzer (Bio_V2).

Implements:
- Modern RDKit ``rdFingerprintGenerator`` (zero deprecation warnings) for the top-3
  SEA fingerprints ranked by Wang et al. (2016): Atom Pair (2048b), Topological
  Torsion (2048b), and Morgan2/ECFP4 (radius=2, 2048b).
- Fast exact packed-uint8 Tanimoto similarity via ``np.bitwise_count``.
- Numerically stable Gumbel Extreme Value Distribution (EVD) P-value with the
  Keiser (2007) / Wang (2016) 3rd-order Taylor expansion for ``z > 28``.
- Offline EVD background fitter (``fit_sea_evd_background``) optimizing threshold
  ``t_s`` and size-scaling parameters ``(mu, phi, eta)`` via chi-squared goodness-of-fit.
- Safety44 reverse screening (``screen_safety44``) combining multi-FP SEA voting
  with Morgan2 ``maxTC`` confidence tiering (mandatory ``maxTC < 0.33`` low-confidence
  guardrail) and Bowes/SwissTargetPrediction scientific disclaimers.

Wiki Traceability:
- wiki/off-target-prediction-sea-and-safety44.md (multi-FP SEA + Morgan2 maxTC
  architecture, Safety44 anchoring, maxTC < 0.33 boundary, agonism/antagonism guardrail)
- wiki/wang-2016-improving-sea-target-prediction.md (SEA rawscore, Z-score
  normalization F_mean=mu*s / F_sd=phi*s^eta, EVD P-value & z>28 3rd-order Taylor
  expansion, Atom Pair ~ Topological Torsion > Morgan ranking, 10 uM pChEMBL>=5 cutoff)
- wiki/bowes-2012-safety44-profiling.md (Safety44 panel, Promiscuity Index,
  ~1.5% genome coverage limitation, agonism vs antagonism & active metabolite caveats)
- wiki/daina-2019-swisstargetprediction.md (SwissTargetPrediction semantic guardrail:
  target score assumes bioactivity, temporal ChEMBL drift caveat)
- wiki/target-prediction-similarity-ml-2020.md (Morgan2 maxTC applicability tiers:
  High >0.66, Medium 0.33-0.66, Low <0.33 collapsing to 5-13% success)
- wiki/chemical-structure-curation-rdkit.md (mandatory parent SMILES curation)
"""

from __future__ import annotations

import logging
import math
from functools import lru_cache
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import joblib
import numpy as np
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator

from offtarget.safety44 import (
    SAFETY44_EXPECTED_COUNT,
    classify_max_tc_tier,
    classify_promiscuity_tier,
    get_safety44_by_gene,
    load_safety44_targets,
)
from qsar.curation import curate_smiles
from safety.schemas import CuratedMolecule, OffTargetHit

logger = logging.getLogger(__name__)

MolInput = Union[CuratedMolecule, Chem.Mol, str]

DEFAULT_OFFTARGET_MODELS_DIR: Path = (
    Path(__file__).resolve().parent.parent / "models" / "tab4" / "offtarget"
)
SAFETY44_REFERENCE_FILENAME: str = "safety44_reference.joblib"

SEA_FP_SIZE: int = 2048
SEA_FP_NAMES: Tuple[str, ...] = (
    "atom_pair",
    "topological_torsion",
    "morgan2",
)
SEA_FP_CONFIG: Dict[str, Dict[str, Any]] = {
    "atom_pair": {"generator": "GetAtomPairGenerator", "fpSize": SEA_FP_SIZE},
    "topological_torsion": {
        "generator": "GetTopologicalTorsionGenerator",
        "fpSize": SEA_FP_SIZE,
    },
    "morgan2": {
        "generator": "GetMorganGenerator",
        "radius": 2,
        "fpSize": SEA_FP_SIZE,
    },
}

_EULER_MASCHERONI: float = 0.577215665
_PI_OVER_SQRT6: float = math.pi / math.sqrt(6.0)

# Mandatory scientific disclaimers (wiki/bowes-2012-safety44-profiling.md,
# wiki/off-target-prediction-sea-and-safety44.md, wiki/daina-2019-swisstargetprediction.md)
MANDATORY_OFFTARGET_DISCLAIMERS: Tuple[str, ...] = (
    (
        "Functional-mode limitation: 2D ligand-based SEA and Tanimoto similarity "
        "cannot distinguish agonism from antagonism or partial efficacy (critical for "
        "HTR2B valvulopathy, OPRM1 respiratory depression, and ADRA1A hypotension); "
        "experimental human concentration-response confirmation (and active metabolite "
        "profiling) is required."
    ),
    (
        "Genome coverage limitation: The Bowes et al. (2012) Safety44 panel covers "
        "only ~1.5% of the >20,000-gene human genome; voltage-gated ion channels, "
        "kinases beyond sentinel LCK, and epigenetic targets are under-represented."
    ),
    (
        "Bioactivity assumption (SwissTargetPrediction guardrail): Reverse-screening "
        "scores estimate target association assuming the query is already bioactive "
        "rather than proving de novo bioactivity, and remain subject to 2D activity "
        "cliffs and ChEMBL temporal drift."
    ),
)


# ---------------------------------------------------------------------------
# Modern RDKit Fingerprint Generators (Zero Deprecation Warnings)
# ---------------------------------------------------------------------------


@lru_cache(maxsize=8)
def _get_fp_generator(fp_name: str):
    """Return a cached modern RDKit rdFingerprintGenerator instance."""
    if fp_name == "atom_pair":
        return rdFingerprintGenerator.GetAtomPairGenerator(fpSize=SEA_FP_SIZE)
    if fp_name == "topological_torsion":
        return rdFingerprintGenerator.GetTopologicalTorsionGenerator(fpSize=SEA_FP_SIZE)
    if fp_name == "morgan2":
        return rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=SEA_FP_SIZE)
    raise ValueError(
        f"Unsupported SEA fingerprint '{fp_name}'. Expected one of {SEA_FP_NAMES}."
    )


def _resolve_mol_input(
    mol_input: MolInput,
) -> Tuple[Optional[CuratedMolecule], Optional[Chem.Mol], List[str]]:
    """Resolve CuratedMolecule, RDKit Mol, or SMILES string into (curated, mol, warnings)."""
    warnings_list: List[str] = []
    if isinstance(mol_input, Chem.Mol):
        return None, mol_input, warnings_list

    if isinstance(mol_input, CuratedMolecule):
        warnings_list.extend(mol_input.warnings)
        if not mol_input.is_valid:
            return mol_input, None, warnings_list
        smi = mol_input.standardized_smiles or mol_input.raw_smiles
        mol = Chem.MolFromSmiles(smi) if smi else None
        if mol is None:
            warnings_list.append("Could not reconstruct RDKit Mol from CuratedMolecule.")
        return mol_input, mol, warnings_list

    if isinstance(mol_input, str):
        curated = curate_smiles(mol_input)
        warnings_list.extend(curated.warnings)
        if not curated.is_valid:
            return curated, None, warnings_list
        mol = Chem.MolFromSmiles(curated.standardized_smiles)
        if mol is None:
            warnings_list.append(
                f"Failed to parse curated SMILES '{curated.standardized_smiles}'."
            )
        return curated, mol, warnings_list

    warnings_list.append(f"Unsupported molecule input type: {type(mol_input).__name__}")
    return None, None, warnings_list


def _pack_fp_bits(bits: np.ndarray) -> Tuple[np.ndarray, int]:
    """Pack a 2048-bit 0/1 uint8 array into a (256,) uint8 array and exact popcount."""
    bits_u8 = np.asarray(bits, dtype=np.uint8)
    packed = np.packbits(bits_u8, bitorder="big")
    popcount = int(bits_u8.sum())
    return packed, popcount


def compute_morgan2_packed(mol: MolInput) -> Tuple[np.ndarray, int]:
    """Compute packed uint8 (256,) Morgan2 (radius=2, 2048b) FP and popcount.

    Args:
        mol: RDKit Mol, CuratedMolecule, or SMILES string.

    Returns:
        Tuple ``(packed_uint8_256, popcount_int)``.
    """
    if isinstance(mol, Chem.Mol):
        rd_mol = mol
    elif isinstance(mol, CuratedMolecule):
        rd_mol = Chem.MolFromSmiles(mol.standardized_smiles or mol.raw_smiles)
    elif isinstance(mol, str):
        rd_mol = Chem.MolFromSmiles(mol.strip())
    else:
        rd_mol = None

    if rd_mol is None:
        raise ValueError(f"Unable to parse molecule for Morgan2 fingerprint: {mol!r}")

    gen = _get_fp_generator("morgan2")
    bits = gen.GetFingerprintAsNumPy(rd_mol)
    return _pack_fp_bits(bits)


def compute_sea_fingerprints(mol: MolInput) -> Dict[str, Tuple[np.ndarray, int]]:
    """Compute packed uint8 (256,) fingerprints and popcounts for all 3 SEA FPs.

    Computes Atom Pair (2048b), Topological Torsion (2048b), and Morgan2 (radius=2,
    2048b) using modern RDKit ``rdFingerprintGenerator`` (zero deprecation warnings).

    Args:
        mol: RDKit ``Chem.Mol``, ``CuratedMolecule``, or SMILES string.

    Returns:
        Dict mapping each fingerprint name in ``("atom_pair", "topological_torsion",
        "morgan2")`` to ``(packed_uint8_array_shape_256, popcount_int)``.
    """
    if isinstance(mol, Chem.Mol):
        rd_mol = mol
    elif isinstance(mol, CuratedMolecule):
        rd_mol = Chem.MolFromSmiles(mol.standardized_smiles or mol.raw_smiles)
    elif isinstance(mol, str):
        rd_mol = Chem.MolFromSmiles(mol.strip())
    else:
        rd_mol = None

    if rd_mol is None:
        raise ValueError(f"Unable to parse molecule for SEA fingerprints: {mol!r}")

    result: Dict[str, Tuple[np.ndarray, int]] = {}
    for fp_name in SEA_FP_NAMES:
        gen = _get_fp_generator(fp_name)
        bits = gen.GetFingerprintAsNumPy(rd_mol)
        result[fp_name] = _pack_fp_bits(bits)
    return result


# ---------------------------------------------------------------------------
# Fast Exact Packed-Bit Tanimoto Similarity (np.bitwise_count)
# ---------------------------------------------------------------------------


def packed_tanimoto(
    query_packed: np.ndarray,
    query_pop: int,
    ref_packed_2d: np.ndarray,
    ref_pops_1d: np.ndarray,
) -> np.ndarray:
    """Compute exact pairwise Tanimoto similarities against packed uint8 reference FPs.

    Uses NumPy 2.x ``np.bitwise_count`` over bit-packed uint8 fingerprints for
    sub-millisecond screening that matches RDKit ``DataStructs.TanimotoSimilarity``
    to full IEEE 754 float64 precision.

    Args:
        query_packed: 1D uint8 array of shape ``(256,)``.
        query_pop: Non-negative integer popcount (number of set bits) of query.
        ref_packed_2d: 2D uint8 array of shape ``(N, 256)``.
        ref_pops_1d: 1D integer array of shape ``(N,)`` holding reference popcounts.

    Returns:
        1D ``np.float64`` array of shape ``(N,)`` with Tanimoto values in ``[0.0, 1.0]``.
    """
    ref_arr = np.asarray(ref_packed_2d, dtype=np.uint8)
    if ref_arr.ndim == 1:
        ref_arr = ref_arr.reshape(1, -1)
    if ref_arr.shape[0] == 0:
        return np.empty(0, dtype=np.float64)

    q_arr = np.asarray(query_packed, dtype=np.uint8).reshape(1, -1)
    ref_pops = np.asarray(ref_pops_1d, dtype=np.int64).reshape(-1)
    q_pop = int(query_pop)

    inter = np.bitwise_count(np.bitwise_and(ref_arr, q_arr)).sum(
        axis=1, dtype=np.int64
    )
    union = ref_pops + q_pop - inter
    tanimoto = np.zeros(ref_arr.shape[0], dtype=np.float64)
    nonzero = union > 0
    if np.any(nonzero):
        tanimoto[nonzero] = inter[nonzero] / union[nonzero]
    return tanimoto


# ---------------------------------------------------------------------------
# SEA EVD P-value & Background Fitter (Keiser 2007; Wang 2016)
# ---------------------------------------------------------------------------


def sea_evd_pvalue(z: float) -> float:
    """Compute the SEA Gumbel Extreme Value Distribution (EVD) upper-tail P-value.

    Implements the exact formula from ``wiki/wang-2016-improving-sea-target-prediction.md``
    and ``wiki/off-target-prediction-sea-and-safety44.md``:
    - ``x(z) = -exp(-z * pi / sqrt(6) - 0.577215665)``
    - For ``z <= -100``: returns ``1.0`` (prevents ``exp`` overflow).
    - For ``z <= 28``: computes ``1 - exp(x(z))`` via ``-math.expm1(x)`` for full
      precision and exact continuity right up to the ``z = 28`` boundary.
    - For ``z > 28``: computes the 3rd-order Taylor expansion
      ``-x - (x**2)/2 - (x**3)/6`` (equivalently ``u - u**2/2 + u**3/6`` with
      ``u = -x > 0``), eliminating float64 cancellation at high Z-scores.

    Args:
        z: Normalized SEA Z-score.

    Returns:
        Finite EVD upper-tail P-value in ``[0.0, 1.0]``.
    """
    z_val = float(z)
    if math.isnan(z_val):
        return 1.0
    if z_val <= -100.0:
        return 1.0
    if math.isinf(z_val):
        return 0.0 if z_val > 0.0 else 1.0

    exponent = -z_val * _PI_OVER_SQRT6 - _EULER_MASCHERONI
    if z_val <= 28.0:
        # Guard against exp overflow for moderate negative z (e.g. z = -90 -> exp ~ 1e50)
        if exponent > 700.0:
            return 1.0
        x = -math.exp(exponent)
        # -expm1(x) == 1 - exp(x) mathematically, without float64 cancellation near z=28
        p = -math.expm1(x)
        return float(min(1.0, max(0.0, p)))

    # z > 28: 3rd-order Taylor expansion: -x - x^2/2 - x^3/6 = u - u^2/2 + u^3/6
    # Underflow guard: for exponent < -745, exp(exponent) underflows to 0.0 in float64.
    if exponent < -745.0:
        return 0.0
    u = math.exp(exponent)
    x = -u
    p = -x - (x * x) / 2.0 - (x * x * x) / 6.0
    return float(min(1.0, max(0.0, p)))


def _gumbel_cdf(z: np.ndarray) -> np.ndarray:
    """Standard Gumbel EVD CDF F(z) = exp(-exp(-z * pi / sqrt(6) - gamma))."""
    exponent = np.clip(-z * _PI_OVER_SQRT6 - _EULER_MASCHERONI, -700.0, 700.0)
    return np.exp(-np.exp(exponent))


def fit_sea_evd_background(
    fp_packed_pool: np.ndarray,
    fp_pops_pool: np.ndarray,
    fp_name: str = "morgan2",
    seed: int = 42,
) -> Dict[str, float]:
    """Fit SEA EVD background parameters ``(t_s, mu, phi, eta, chi2)`` from a ligand pool.

    Scans candidate similarity thresholds ``t_s`` across ``[0.15, 0.85]`` (step 0.02,
    explicitly including ``0.62`` per Wang et al. 2016 Morgan2 10 uM optimum),
    samples single-query vs. target-set pairs (``|A| = 1``, ``|B| in [10..500]``),
    fits ``F_mean(s) = mu * s`` and ``F_sd(s) = phi * s**eta``, and selects the
    threshold ``t_s`` minimizing chi-squared goodness-of-fit of normalized Z-scores
    against the standard Gumbel EVD.

    Args:
        fp_packed_pool: 2D uint8 array of shape ``(N, 256)`` of curated unique molecules.
        fp_pops_pool: 1D integer array of shape ``(N,)`` of bit popcounts.
        fp_name: Fingerprint identifier (e.g. ``"atom_pair"``, ``"topological_torsion"``,
            ``"morgan2"``).
        seed: Deterministic RNG seed (default 42).

    Returns:
        Dictionary with float keys ``t_s``, ``mu``, ``phi``, ``eta``, ``chi2``.
    """
    packed_pool = np.asarray(fp_packed_pool, dtype=np.uint8)
    pops_pool = np.asarray(fp_pops_pool, dtype=np.int64).reshape(-1)
    if packed_pool.ndim != 2 or packed_pool.shape[0] < 15:
        raise ValueError(
            "fit_sea_evd_background requires at least 15 unique molecules in fp_packed_pool."
        )

    rng = np.random.default_rng(int(seed))
    n_pool = int(packed_pool.shape[0])

    # Build a representative pairwise Tanimoto sample matrix (n_queries x n_ref)
    n_queries = min(n_pool, 250)
    n_ref = min(n_pool, 1500)
    query_idx = rng.choice(n_pool, size=n_queries, replace=False)
    ref_idx = rng.choice(n_pool, size=n_ref, replace=False)

    ref_packed = packed_pool[ref_idx]
    ref_pops = pops_pool[ref_idx]

    sim_matrix = np.empty((n_queries, n_ref), dtype=np.float32)
    for row_i, q_i in enumerate(query_idx):
        tcs = packed_tanimoto(
            packed_pool[q_i], int(pops_pool[q_i]), ref_packed, ref_pops
        )
        # Zero out exact self-matches so a molecule never compares to itself
        self_mask = ref_idx == q_i
        if np.any(self_mask):
            tcs[self_mask] = -1.0
        sim_matrix[row_i] = tcs.astype(np.float32)

    # Set sizes |B| in [10..500] matching single-query (|A|=1) vs target-set screening
    base_sizes = [10, 20, 35, 50, 75, 100, 150, 200, 300, 400, 500]
    max_valid_s = max(10, n_ref - 1)
    set_sizes = [s for s in base_sizes if s <= max_valid_s]
    if len(set_sizes) < 4:
        set_sizes = sorted(
            set(
                np.unique(
                    np.linspace(max(5, min(10, max_valid_s)), max_valid_s, num=6)
                    .astype(int)
                    .tolist()
                )
            )
        )

    n_replicates = 250
    # Pre-draw deterministic random (query_row, target_col_indices) per set size
    # so every candidate threshold t_s is evaluated on the exact same background samples.
    sampled_blocks: List[Tuple[int, np.ndarray]] = []
    for s in set_sizes:
        q_rows = rng.integers(0, n_queries, size=n_replicates)
        # Draw s columns per replicate; replace any self-match (-1.0) with 0.0
        col_indices = rng.integers(0, n_ref, size=(n_replicates, s))
        vals = sim_matrix[q_rows[:, None], col_indices]
        vals = np.where(vals < 0.0, 0.0, vals)
        sampled_blocks.append((s, vals))

    # Candidate t_s grid across [0.15, 0.85] step 0.02, explicitly including 0.62
    candidates_set = {round(float(v), 4) for v in np.arange(0.15, 0.851, 0.02)}
    candidates_set.add(0.62)
    candidates = sorted(candidates_set)

    # Equal-probability Gumbel EVD bin edges for chi-squared goodness-of-fit
    n_bins = 20
    quantiles = np.linspace(0.02, 0.98, n_bins + 1)
    # Invert F(z) = exp(-exp(-z*a - g)) => z = (-ln(-ln(q)) - g) / a
    gumbel_edges = (-np.log(-np.log(quantiles)) - _EULER_MASCHERONI) / _PI_OVER_SQRT6
    bin_edges = np.concatenate(([-np.inf], gumbel_edges[1:-1], [np.inf]))
    expected_probs = np.diff(_gumbel_cdf(np.concatenate(([-1e6], gumbel_edges[1:-1], [1e6]))))
    expected_probs = np.clip(expected_probs, 1e-6, 1.0)
    expected_probs = expected_probs / expected_probs.sum()

    valid_flat = sim_matrix[sim_matrix >= 0.0]
    best_tail_result: Optional[Dict[str, float]] = None
    best_result: Optional[Dict[str, float]] = None
    fallback_result: Optional[Dict[str, float]] = None

    for ts in candidates:
        pair_hit_rate = float(np.mean(valid_flat >= ts)) if valid_flat.size > 0 else 0.0
        if pair_hit_rate <= 0.0:
            continue

        valid_s: List[float] = []
        means_s: List[float] = []
        sds_s: List[float] = []
        block_scores: List[Tuple[int, np.ndarray]] = []
        nonzero_frac_max_s = 0.0

        for s, vals in sampled_blocks:
            rs = np.where(vals >= ts, vals, 0.0).sum(axis=1, dtype=np.float64)
            block_scores.append((s, rs))
            m_val = float(rs.mean())
            sd_val = float(rs.std(ddof=1))
            if s == set_sizes[-1]:
                nonzero_frac_max_s = float(np.mean(rs > 0.0))
            if m_val > 0.0 and sd_val > 1e-9:
                valid_s.append(float(s))
                means_s.append(m_val)
                sds_s.append(sd_val)

        if len(valid_s) < 3:
            continue

        s_arr = np.asarray(valid_s, dtype=np.float64)
        mean_arr = np.asarray(means_s, dtype=np.float64)
        sd_arr = np.asarray(sds_s, dtype=np.float64)

        # OLS through origin: F_mean(s) = mu * s
        mu = float(np.dot(s_arr, mean_arr) / np.dot(s_arr, s_arr))
        if mu <= 0.0 or not math.isfinite(mu):
            continue

        # Power-law fit: log(sd) = log(phi) + eta * log(s)
        log_s = np.log(s_arr)
        log_sd = np.log(sd_arr)
        slope, intercept = np.polyfit(log_s, log_sd, 1)
        eta = float(slope)
        phi = float(math.exp(intercept))
        if not (math.isfinite(eta) and math.isfinite(phi) and phi > 0.0):
            continue

        # Compute normalized Z-scores across all sampled blocks
        z_chunks: List[np.ndarray] = []
        for s, rs in block_scores:
            sd_fit = max(phi * (float(s) ** eta), 1e-12)
            z_chunks.append((rs - mu * float(s)) / sd_fit)
        z_all = np.concatenate(z_chunks)

        # Chi-squared goodness-of-fit to standard Gumbel EVD
        obs, _ = np.histogram(z_all, bins=bin_edges)
        exp_counts = expected_probs * float(z_all.size)
        valid_bins = exp_counts >= 5.0
        chi2 = float(
            np.sum(((obs[valid_bins] - exp_counts[valid_bins]) ** 2) / exp_counts[valid_bins])
        )
        if not math.isfinite(chi2):
            continue

        entry = {
            "t_s": float(ts),
            "mu": float(mu),
            "phi": float(phi),
            "eta": float(eta),
            "chi2": float(chi2),
        }

        if fallback_result is None or chi2 < fallback_result["chi2"]:
            fallback_result = entry

        # True SEA EVD regime: sparse extreme-value tail (background hit rate <= 1%)
        # with non-degenerate variance scaling so low-similarity bulk noise is excluded
        # (Keiser et al. 2007; Wang et al. 2016).
        if (
            pair_hit_rate <= 0.01
            and nonzero_frac_max_s >= 0.05
            and 0.30 <= eta <= 0.90
        ):
            if best_tail_result is None or chi2 < best_tail_result["chi2"]:
                best_tail_result = entry

        if nonzero_frac_max_s >= 0.15 and 0.25 <= eta <= 1.15:
            if best_result is None or chi2 < best_result["chi2"]:
                best_result = entry

    if best_tail_result is not None:
        return best_tail_result
    if best_result is not None:
        return best_result
    if fallback_result is not None:
        return fallback_result

    # Ultimate deterministic fallback for degenerate synthetic pools
    default_ts = 0.62 if fp_name == "morgan2" else 0.45
    return {
        "t_s": float(default_ts),
        "mu": 1e-4,
        "phi": 1e-2,
        "eta": 0.5,
        "chi2": float("inf"),
    }


# ---------------------------------------------------------------------------
# Lazy .joblib Reference Library Loader & Cache Control
# ---------------------------------------------------------------------------


def _resolve_reference_path(models_dir: Optional[Union[str, Path]]) -> Path:
    """Resolve the path to ``safety44_reference.joblib``."""
    if models_dir is None:
        return (DEFAULT_OFFTARGET_MODELS_DIR / SAFETY44_REFERENCE_FILENAME).resolve()

    base = Path(models_dir)
    if base.is_file():
        return base.resolve()
    direct = base / SAFETY44_REFERENCE_FILENAME
    if direct.is_file():
        return direct.resolve()
    nested = base / "offtarget" / SAFETY44_REFERENCE_FILENAME
    if nested.is_file():
        return nested.resolve()
    return direct.resolve()


@lru_cache(maxsize=8)
def _load_safety44_reference_cached(path_str: str) -> Dict[str, Any]:
    """Load and cache the serialized Safety44 reference library (.joblib)."""
    bundle = joblib.load(path_str)
    if not isinstance(bundle, dict):
        raise ValueError(
            f"Expected dict bundle in {path_str}; got {type(bundle).__name__}."
        )
    return bundle


def load_safety44_reference(
    models_dir: Optional[Union[str, Path]] = None,
) -> Optional[Dict[str, Any]]:
    """Load ``models/tab4/offtarget/safety44_reference.joblib`` if present."""
    ref_path = _resolve_reference_path(models_dir)
    if not ref_path.is_file():
        return None
    try:
        return _load_safety44_reference_cached(str(ref_path))
    except Exception as exc:
        logger.warning("Failed to load Safety44 reference %s: %s", ref_path, exc)
        return None


def clear_model_cache() -> None:
    """Clear the in-memory LRU cache of loaded Safety44 reference bundles."""
    _load_safety44_reference_cached.cache_clear()


# ---------------------------------------------------------------------------
# Multi-Fingerprint SEA + Morgan2 maxTC Safety44 Screening
# ---------------------------------------------------------------------------


def screen_safety44(
    curated_or_smiles: MolInput,
    models_dir: Optional[Union[str, Path]] = None,
    p_threshold: float = 0.05,
    safety44_path: Optional[Union[str, Path]] = None,
) -> Tuple[List[OffTargetHit], Dict[str, Any]]:
    """Screen a molecule against all 44 Bowes et al. (2012) Safety44 human targets.

    Combines multi-fingerprint SEA (Atom Pair, Topological Torsion, Morgan2) with
    Morgan2 ``maxTC`` similarity tiering (Mathai & Kirchmair, 2020) and Bowes
    Promiscuity Index classification. Gracefully degrades if
    ``safety44_reference.joblib`` is absent.

    Args:
        curated_or_smiles: ``CuratedMolecule``, RDKit ``Chem.Mol``, or SMILES string.
        models_dir: Optional directory containing ``safety44_reference.joblib``.
        p_threshold: SEA EVD P-value cutoff for casting a fingerprint vote
            (default ``0.05`` per Wang et al. 2016).
        safety44_path: Optional custom path to ``safety44_targets.json``.

    Returns:
        Tuple ``(hits, metadata)`` where ``hits`` is a ranked list of
        ``OffTargetHit`` records and ``metadata`` contains promiscuity index,
        overall ``max_tc``, low-similarity warning flag, disclaimers, and warnings.
    """
    curated, mol, warnings_list = _resolve_mol_input(curated_or_smiles)
    disclaimers = list(MANDATORY_OFFTARGET_DISCLAIMERS)

    base_meta: Dict[str, Any] = {
        "available": False,
        "evaluated_targets": 0,
        "total_panel_targets": SAFETY44_EXPECTED_COUNT,
        "n_flagged_targets": 0,
        "promiscuity_index_pct": 0.0,
        "promiscuity_tier": classify_promiscuity_tier(0.0),
        "max_tc_overall": 0.0,
        "low_similarity_warning": False,
        "p_threshold": float(p_threshold),
        "standardized_smiles": (
            curated.standardized_smiles if curated is not None else ""
        ),
        "inchikey": curated.inchikey if curated is not None else "",
        "disclaimers": disclaimers,
        "warnings": list(warnings_list),
    }

    if mol is None:
        base_meta["warnings"].append(
            "Invalid or excluded molecule: unable to run Safety44 off-target SEA screen."
        )
        return [], base_meta

    registry = get_safety44_by_gene(path=safety44_path)
    ordered_targets = load_safety44_targets(path=safety44_path)

    ref_path = _resolve_reference_path(models_dir)
    bundle = load_safety44_reference(models_dir=models_dir)
    if bundle is None:
        base_meta["warnings"].append(
            f"Offline Safety44 reference library not found at {ref_path}; "
            "run 'python scripts/train_tab4_models.py --endpoints offtarget' to "
            "build curated ChEMBL Safety44 reference fingerprints and EVD parameters."
        )
        base_meta["warnings"].extend(disclaimers)
        return [], base_meta

    targets_data: Dict[str, Any] = bundle.get("targets") or {}
    evd_params: Dict[str, Dict[str, float]] = bundle.get("evd_params") or {}

    query_fps = compute_sea_fingerprints(mol)
    active_fp_names = [fp for fp in SEA_FP_NAMES if fp in evd_params]
    if not active_fp_names:
        active_fp_names = list(SEA_FP_NAMES)

    all_hits: List[OffTargetHit] = []
    flagged_hits: List[OffTargetHit] = []
    promiscuity_flagged_count = 0
    evaluated_count = 0
    max_tc_overall = 0.0

    for target_meta in ordered_targets:
        gene = target_meta["gene_symbol"]
        tdata = targets_data.get(gene)
        if not isinstance(tdata, dict):
            continue

        n_actives = int(tdata.get("n_actives", 0))
        fps_packed_map = tdata.get("fps_packed") or {}
        fp_pops_map = tdata.get("fp_popcounts") or {}
        if n_actives <= 0 or not fps_packed_map:
            continue

        evaluated_count += 1
        smiles_list: Sequence[str] = tdata.get("smiles") or []
        pchembl_list: Sequence[Any] = tdata.get("pchembl") or []

        votes = 0
        total_fps_evaluated = 0
        best_p: Optional[float] = None
        best_z: Optional[float] = None
        max_tc_morgan2 = 0.0
        nearest_smiles = ""
        nearest_pchembl: Optional[float] = None

        for fp_name in active_fp_names:
            ref_packed = fps_packed_map.get(fp_name)
            ref_pops = fp_pops_map.get(fp_name)
            if ref_packed is None or ref_pops is None or len(ref_pops) == 0:
                continue

            q_packed, q_pop = query_fps[fp_name]
            tcs = packed_tanimoto(q_packed, q_pop, ref_packed, ref_pops)
            if tcs.size == 0:
                continue

            if fp_name == "morgan2":
                best_idx = int(np.argmax(tcs))
                max_tc_morgan2 = float(tcs[best_idx])
                if best_idx < len(smiles_list):
                    nearest_smiles = str(smiles_list[best_idx])
                if best_idx < len(pchembl_list) and pchembl_list[best_idx] is not None:
                    try:
                        val = float(pchembl_list[best_idx])
                        if math.isfinite(val):
                            nearest_pchembl = round(val, 3)
                    except (TypeError, ValueError):
                        nearest_pchembl = None

            params = evd_params.get(fp_name)
            if params is None:
                continue

            t_s = float(params["t_s"])
            mu = float(params["mu"])
            phi = float(params["phi"])
            eta = float(params["eta"])

            raw_score = float(tcs[tcs >= t_s].sum())
            s_val = float(len(ref_pops))
            mean_bg = mu * s_val
            sd_bg = max(phi * (s_val ** eta), 1e-12)
            z_score = (raw_score - mean_bg) / sd_bg
            p_val = sea_evd_pvalue(z_score)

            total_fps_evaluated += 1
            if raw_score > 0.0 and p_val <= float(p_threshold):
                votes += 1

            if best_p is None or p_val < best_p or (
                p_val == best_p and (best_z is None or z_score > best_z)
            ):
                best_p = p_val
                best_z = z_score

        if max_tc_morgan2 > max_tc_overall:
            max_tc_overall = max_tc_morgan2

        conf_tier, low_conf_flag = classify_max_tc_tier(max_tc_morgan2)

        hit = OffTargetHit(
            target_name=str(target_meta["display_name"]),
            gene_symbol=gene,
            uniprot_id=str(target_meta["uniprot_id"]),
            chembl_target_id=str(target_meta["chembl_target_id"]),
            target_class=str(target_meta["target_class"]),
            is_safety44=True,
            sea_z_score=round(float(best_z), 4) if best_z is not None else None,
            sea_p_value=float(best_p) if best_p is not None else None,
            sea_votes=int(votes),
            sea_total_fps=int(total_fps_evaluated),
            max_tc_morgan2=round(max_tc_morgan2, 4),
            confidence_tier=conf_tier,
            low_confidence_flag=low_conf_flag,
            nearest_active_smiles=nearest_smiles,
            nearest_active_pchembl=nearest_pchembl,
            safety_implication=str(target_meta["safety_implication"]),
            linked_aop_ids=list(target_meta.get("linked_aop_ids") or []),
        )
        all_hits.append(hit)

        # Bowes Promiscuity Index counts predicted active hits (SEA vote or High maxTC)
        if votes >= 1 or max_tc_morgan2 > 0.66:
            promiscuity_flagged_count += 1
        if votes >= 1 or max_tc_morgan2 >= 0.33:
            flagged_hits.append(hit)

    # Sort deterministically: highest SEA votes -> smallest EVD P-value -> highest maxTC
    def _sort_key(h: OffTargetHit) -> Tuple[int, float, float, str]:
        p_sort = h.sea_p_value if h.sea_p_value is not None else 1.0
        return (-int(h.sea_votes), float(p_sort), -float(h.max_tc_morgan2), h.gene_symbol)

    all_hits.sort(key=_sort_key)
    flagged_hits.sort(key=_sort_key)

    denom = float(evaluated_count) if evaluated_count > 0 else float(SAFETY44_EXPECTED_COUNT)
    promiscuity_pct = round(100.0 * (float(promiscuity_flagged_count) / denom), 2)
    promiscuity_tier = classify_promiscuity_tier(promiscuity_pct)
    low_similarity_warning = bool(max_tc_overall < 0.33)

    # If zero targets met SEA/Medium-TC thresholds (e.g. novel/distant scaffold),
    # surface the top-5 closest Safety44 entries explicitly flagged Low-Confidence
    # (low_confidence_flag=True, confidence_tier="Low") so callers always see maxTC context.
    returned_hits = flagged_hits if flagged_hits else all_hits[:5]

    warnings_out = list(warnings_list)
    if low_similarity_warning:
        warnings_out.append(
            f"Low structural similarity to Safety44 reference actives "
            f"(overall Morgan2 maxTC = {max_tc_overall:.3f} < 0.33): ligand-based "
            "off-target predictions collapse to 5-13% accuracy in this regime and "
            "must be treated as unreliable / out-of-domain "
            "(Mathai & Kirchmair 2020; wiki/target-prediction-similarity-ml-2020.md)."
        )
    warnings_out.extend(disclaimers)

    metadata: Dict[str, Any] = {
        "available": True,
        "evaluated_targets": evaluated_count,
        "total_panel_targets": len(registry),
        "n_flagged_targets": promiscuity_flagged_count,
        "promiscuity_index_pct": promiscuity_pct,
        "promiscuity_tier": promiscuity_tier,
        "max_tc_overall": round(max_tc_overall, 4),
        "low_similarity_warning": low_similarity_warning,
        "p_threshold": float(p_threshold),
        "standardized_smiles": (
            curated.standardized_smiles if curated is not None else ""
        ),
        "inchikey": curated.inchikey if curated is not None else "",
        "schema_version": bundle.get("schema_version"),
        "disclaimers": disclaimers,
        "warnings": warnings_out,
    }
    return returned_hits, metadata
