"""Safety44 secondary pharmacology target registry and Bowes / Mathai-Kirchmair guardrails
for Bio-Impact Analyzer (Bio_V2) Tab 4.

Loads and validates the exact 44 human off-target safety profiling panel defined by
Bowes et al. (2012) across AstraZeneca, GSK, Novartis, and Pfizer (24 GPCRs,
8 Ion channels, 7 Enzymes & Kinase including sentinel kinase LCK, 3 Neurotransmitter
transporters, and 2 Nuclear receptors), and provides canonical classification helpers
for the Bowes Promiscuity Index and Mathai & Kirchmair (2020) Morgan2 maxTC
confidence tiers.

Wiki Traceability:
- wiki/bowes-2012-safety44-profiling.md (44 human targets, 5 target classes, 19
  all-four-pharma consensus targets, Promiscuity Index tiers 0-5% / 5-20% / >20%,
  ~1.5% human genome coverage guardrail)
- wiki/off-target-prediction-sea-and-safety44.md (Safety44 secondary pharmacology
  anchoring, maxTC < 0.33 low-confidence boundary)
- wiki/target-prediction-similarity-ml-2020.md (Morgan2/ECFP4 maxTC applicability
  tiers: High > 0.66, Medium 0.33-0.66, Low < 0.33 unreliable 5-13% success)
"""

from __future__ import annotations

import copy
import json
import re
from functools import lru_cache
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple, Union

DEFAULT_SAFETY44_PATH: Path = (
    Path(__file__).resolve().parent.parent / "data" / "tab4" / "safety44_targets.json"
)

SAFETY44_EXPECTED_COUNT: int = 44
SAFETY44_ALL_FOUR_PHARMA_COUNT: int = 19

# Exact Bowes et al. (2012) 5-class breakdown (wiki/bowes-2012-safety44-profiling.md)
SAFETY44_EXPECTED_CLASS_COUNTS: Dict[str, int] = {
    "GPCR": 24,
    "Ion Channel": 8,
    "Enzyme / Kinase": 7,
    "Neurotransmitter Transporter": 3,
    "Nuclear Receptor": 2,
}

# Morgan2 / ECFP4 maxTC applicability boundaries (Mathai & Kirchmair, 2020)
MAX_TC_HIGH_THRESHOLD: float = 0.66
MAX_TC_MEDIUM_THRESHOLD: float = 0.33

# Bowes et al. (2012) Promiscuity Index cutoffs (%)
PROMISCUITY_SELECTIVE_MAX_PCT: float = 5.0
PROMISCUITY_MEDIUM_MAX_PCT: float = 20.0

_CHEMBL_ID_RE = re.compile(r"^CHEMBL\d+$")
_REQUIRED_TARGET_FIELDS: Tuple[str, ...] = (
    "gene_symbol",
    "display_name",
    "target_class",
    "uniprot_id",
    "chembl_target_id",
    "all_four_pharma",
    "safety_implication",
    "linked_sider_socs",
    "linked_aop_ids",
    "pd_ddi_risk",
)


@lru_cache(maxsize=8)
def _load_validated_targets_cached(resolved_path_str: str) -> Tuple[Dict[str, Any], ...]:
    """Load, validate, and cache the Safety44 target registry from JSON."""
    path = Path(resolved_path_str)
    if not path.is_file():
        raise FileNotFoundError(
            f"Safety44 target registry JSON not found at: {path}"
        )

    with path.open("r", encoding="utf-8") as fh:
        payload = json.load(fh)

    if isinstance(payload, dict) and "targets" in payload:
        raw_targets = payload["targets"]
    elif isinstance(payload, list):
        raw_targets = payload
    else:
        raise ValueError(
            f"Invalid Safety44 JSON structure in {path}: expected list or dict with 'targets'."
        )

    if not isinstance(raw_targets, list):
        raise ValueError(f"Safety44 'targets' field in {path} must be a list.")

    if len(raw_targets) != SAFETY44_EXPECTED_COUNT:
        raise ValueError(
            f"Safety44 registry must contain exactly {SAFETY44_EXPECTED_COUNT} targets, "
            f"found {len(raw_targets)} in {path}."
        )

    class_counts: Dict[str, int] = {}
    seen_genes: set[str] = set()
    validated: List[Dict[str, Any]] = []

    for idx, entry in enumerate(raw_targets):
        if not isinstance(entry, dict):
            raise ValueError(f"Safety44 target at index {idx} must be a JSON object.")

        missing = [k for k in _REQUIRED_TARGET_FIELDS if k not in entry]
        if missing:
            raise ValueError(
                f"Safety44 target at index {idx} ({entry.get('gene_symbol', '?')}) "
                f"missing required fields: {missing}"
            )

        gene = str(entry["gene_symbol"]).strip().upper()
        if not gene:
            raise ValueError(f"Safety44 target at index {idx} has empty gene_symbol.")
        if gene in seen_genes:
            raise ValueError(f"Duplicate gene_symbol '{gene}' in Safety44 registry.")
        seen_genes.add(gene)

        tclass = str(entry["target_class"]).strip()
        class_counts[tclass] = class_counts.get(tclass, 0) + 1

        uniprot_id = str(entry["uniprot_id"]).strip()
        if not uniprot_id:
            raise ValueError(f"Safety44 target '{gene}' has empty uniprot_id.")

        chembl_id = str(entry["chembl_target_id"]).strip().upper()
        if not _CHEMBL_ID_RE.match(chembl_id):
            raise ValueError(
                f"Safety44 target '{gene}' has invalid chembl_target_id '{chembl_id}' "
                "(expected ^CHEMBL\\d+$)."
            )

        if not str(entry["safety_implication"]).strip():
            raise ValueError(f"Safety44 target '{gene}' has empty safety_implication.")

        normalized = dict(entry)
        normalized["gene_symbol"] = gene
        normalized["uniprot_id"] = uniprot_id
        normalized["chembl_target_id"] = chembl_id
        normalized["all_four_pharma"] = bool(entry["all_four_pharma"])
        normalized["linked_sider_socs"] = list(entry["linked_sider_socs"] or [])
        normalized["linked_aop_ids"] = list(entry["linked_aop_ids"] or [])
        validated.append(normalized)

    if class_counts != SAFETY44_EXPECTED_CLASS_COUNTS:
        raise ValueError(
            "Safety44 5-class breakdown mismatch: "
            f"expected {SAFETY44_EXPECTED_CLASS_COUNTS}, got {class_counts}."
        )

    return tuple(validated)


def clear_safety44_cache() -> None:
    """Clear the cached Safety44 JSON registry loader."""
    _load_validated_targets_cached.cache_clear()


def load_safety44_targets(
    path: Optional[Union[str, Path]] = None,
) -> List[Dict[str, Any]]:
    """Load and validate all 44 Bowes et al. (2012) Safety44 human targets.

    Validates exact target count (44), unique gene symbols, valid ChEMBL IDs,
    non-empty UniProt accessions and clinical ADR implications, and exact
    5-class breakdown (24 GPCR, 8 Ion Channel, 7 Enzyme / Kinase,
    3 Neurotransmitter Transporter, 2 Nuclear Receptor).

    Args:
        path: Optional path to ``safety44_targets.json``. Defaults to
            ``data/tab4/safety44_targets.json``.

    Returns:
        List of 44 target metadata dictionaries.
    """
    resolved = Path(path).resolve() if path is not None else DEFAULT_SAFETY44_PATH.resolve()
    cached = _load_validated_targets_cached(str(resolved))
    return [copy.deepcopy(item) for item in cached]


def get_safety44_by_gene(
    path: Optional[Union[str, Path]] = None,
) -> Dict[str, Dict[str, Any]]:
    """Return the validated Safety44 target registry indexed by uppercase gene symbol.

    Args:
        path: Optional path to ``safety44_targets.json``.

    Returns:
        Dictionary mapping uppercase ``gene_symbol`` (e.g. ``"KCNH2"``) to its
        target metadata dictionary.
    """
    return {t["gene_symbol"]: t for t in load_safety44_targets(path=path)}


def classify_promiscuity_tier(pct: float) -> str:
    """Classify the Bowes et al. (2012) pharmacological Promiscuity Index (%).

    Per ``wiki/bowes-2012-safety44-profiling.md``:
    - ``<= 5.0%``  -> ``"Selective"`` (66% of marketed drugs)
    - ``<= 20.0%`` -> ``"Medium"``
    - ``> 20.0%``  -> ``"Promiscuous"`` (only 5% of marketed drugs vs. 22% withdrawn)

    Args:
        pct: Percentage of profiled targets hit (0.0 to 100.0).

    Returns:
        One of ``"Selective"``, ``"Medium"``, or ``"Promiscuous"``.
    """
    value = float(pct)
    if value <= PROMISCUITY_SELECTIVE_MAX_PCT:
        return "Selective"
    if value <= PROMISCUITY_MEDIUM_MAX_PCT:
        return "Medium"
    return "Promiscuous"


def classify_max_tc_tier(max_tc: float) -> Tuple[str, bool]:
    """Classify Morgan2/ECFP4 ``maxTC`` similarity confidence and low-confidence flag.

    Enforces the mandatory Mathai & Kirchmair (2020) similarity applicability boundary
    (``wiki/target-prediction-similarity-ml-2020.md`` &
    ``wiki/off-target-prediction-sea-and-safety44.md``):
    - ``max_tc > 0.66``        -> ``("High", False)``   (93-95% rank-1 success)
    - ``0.33 <= max_tc <= 0.66`` -> ``("Medium", False)`` (70-88% top-3/top-15 success)
    - ``max_tc < 0.33``        -> ``("Low", True)``     (collapses to 5-13%; unreliable)

    Args:
        max_tc: Maximum pairwise Morgan2/ECFP4 Tanimoto similarity to target actives.

    Returns:
        Tuple ``(confidence_tier, low_confidence_flag)``.
    """
    tc = float(max_tc)
    if tc > MAX_TC_HIGH_THRESHOLD:
        return "High", False
    if tc >= MAX_TC_MEDIUM_THRESHOLD:
        return "Medium", False
    return "Low", True
