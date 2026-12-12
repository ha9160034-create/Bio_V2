"""Bio-Impact Analyzer (Bio_V2) Tab 4 ADMET profiling package.

Combines 100% offline Tier-1 RDKit physicochemical, drug-likeness, BOILED-Egg, and
screening-artifact rules (`admet.rules`) with lazy-loaded Tier-2 offline TDC ADMET
models and Dual-Axis Applicability Domain assessment (`admet.predictor`).

Wiki Traceability:
- wiki/admet-prediction-platforms.md
- wiki/daina-2017-swissadme.md
- wiki/chemical-screening-artifacts.md
- wiki/molecular-ml-benchmarks-tdc-moleculenet.md
- wiki/applicability-domain-and-splitting.md
- wiki/qsar-modeling-and-oecd-principles.md
- wiki/clinical-toxicity-clintox-and-sider.md
"""

from admet.predictor import (
    ADMET_ENDPOINT_SPECS,
    CYP_ENDPOINTS,
    DEFAULT_ADMET_MODELS_DIR,
    MISSING_ARTIFACT_WARNING,
    clear_model_cache,
    predict_admet,
)
from admet.rules import (
    compute_abbott_bioavailability_score,
    compute_esol,
    compute_sa_score,
    evaluate_boiled_egg,
    evaluate_tier1_admet,
)

__all__ = [
    "ADMET_ENDPOINT_SPECS",
    "CYP_ENDPOINTS",
    "DEFAULT_ADMET_MODELS_DIR",
    "MISSING_ARTIFACT_WARNING",
    "clear_model_cache",
    "compute_abbott_bioavailability_score",
    "compute_esol",
    "compute_sa_score",
    "evaluate_boiled_egg",
    "evaluate_tier1_admet",
    "predict_admet",
]
