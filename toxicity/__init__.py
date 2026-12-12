"""Comprehensive multi-endpoint toxicity and mechanistic AOP screening package for Bio_V2.

Exports offline Tier-2 toxicity predictors and wiki-cited structural alert engines:
- ``toxicophores``: Kazius (2005) mutagenic toxicophores (with ortho-steric
  nitroaromatic detoxification exception), DILI reactive-metabolite/oxidative/
  mitochondrial alerts, and ETKDGv3 3D planarity descriptors (PBF, SpherocityIndex).
- ``herg``: ICH S7B hERG cardiotoxicity (MBDS XGBoost ensemble, ISE-map ADL/CL,
  >= 30x free-Cmax safety margin, pro-hERG SAR mitigation, cryo-EM 7CN1 docking trigger).
- ``dili``: DILIst/DILIrank hepatotoxicity with Rule-of-Two and Liver AOP sub-models
  (BSEP AOP 27, Nrf2/ARE AOP 220, Mitochondrial AOP 273).
- ``ames``: ICH M7 two-system consensus Ames mutagenicity (QSAR + toxicophores + 3D planarity).
- ``acute_aop_clinical``: Rodent oral LD50 + UN GHS Rev. 10 Classes I-VI + top-3 analog
  read-across, Tox21 12-pathway OECD AOP mapping, ClinTox/PrOCTOR clinical toxicity,
  and mechanistic nephro/neuro screening.

Wiki Traceability:
- wiki/herg-cardiotoxicity.md
- wiki/dili-hepatotoxicity.md
- wiki/mutagenicity-ames-and-toxicophores.md
- wiki/acute-toxicity-ld50-ghs-and-protox.md
- wiki/adverse-outcome-pathways-aop.md
- wiki/clinical-toxicity-clintox-and-sider.md
"""

from __future__ import annotations

from toxicity.acute_aop_clinical import (
    TOX21_ALL_ASSAYS,
    TOX21_AOP_MAP,
    TOX21_NR_ASSAYS,
    TOX21_SR_ASSAYS,
    map_ld50_to_ghs,
    predict_acute_toxicity,
    predict_aop_tox21,
    predict_clintox,
    screen_nephro_neuro_mechanistic,
)
from toxicity.ames import predict_ames
from toxicity.dili import predict_dili
from toxicity.herg import predict_herg
from toxicity.toxicophores import (
    clear_shared_bundle_cache,
    compute_planarity_descriptors,
    screen_dili_alerts,
    screen_mutagenic_toxicophores,
)


def clear_model_cache() -> None:
    """Clear cached .joblib toxicity model bundles across all toxicity submodules."""
    clear_shared_bundle_cache()


__all__ = [
    "TOX21_ALL_ASSAYS",
    "TOX21_AOP_MAP",
    "TOX21_NR_ASSAYS",
    "TOX21_SR_ASSAYS",
    "clear_model_cache",
    "compute_planarity_descriptors",
    "map_ld50_to_ghs",
    "predict_acute_toxicity",
    "predict_ames",
    "predict_aop_tox21",
    "predict_clintox",
    "predict_dili",
    "predict_herg",
    "screen_dili_alerts",
    "screen_mutagenic_toxicophores",
    "screen_nephro_neuro_mechanistic",
]
