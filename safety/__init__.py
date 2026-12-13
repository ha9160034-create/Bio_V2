"""
Tab 4 Safety, Functional Pocket Classification, QSAR/ADMET, Toxicity, and Off-Target package.

Wiki traceability:
- wiki/binding-site-detection.md
- wiki/fpocket-and-mdpocket.md
- wiki/p2rank-pocket-detection.md
- wiki/pocket-druggability.md
- wiki/active-site-classification-mcsa.md
- wiki/allosteric-site-prediction.md
- wiki/chemical-structure-curation-rdkit.md
- wiki/applicability-domain-and-splitting.md
- wiki/admet-prediction-platforms.md
- wiki/herg-cardiotoxicity.md
- wiki/dili-hepatotoxicity.md
- wiki/mutagenicity-ames-and-toxicophores.md
- wiki/acute-toxicity-ld50-ghs-and-protox.md
- wiki/adverse-outcome-pathways-aop.md
- wiki/clinical-toxicity-clintox-and-sider.md
- wiki/off-target-prediction-sea-and-safety44.md
- wiki/drug-drug-interaction-prediction.md
- wiki/chemical-screening-artifacts.md
"""

from __future__ import annotations

import importlib
from typing import Any, Dict, List, Tuple

from safety.schemas import (
    ADMETReport,
    AMESReport,
    AOPTox21Report,
    AcuteToxicityReport,
    ClinToxReport,
    CuratedMolecule,
    DILIReport,
    DualAxisADResult,
    EndpointPrediction,
    HERGReport,
    OffTargetHit,
    OffTargetReport,
    PocketAnalysisReport,
    PocketCandidate,
    PocketDescriptor,
    Tab4InputContext,
    Tab4Report,
)

# PEP 562 lazy exports for `safety.pipeline` and `safety.visualization` to avoid circular imports
# when `pockets.*` imports `safety.schemas` before `safety.pipeline` is loaded.
_LAZY_EXPORTS: Dict[str, Tuple[str, str]] = {
    "DEFAULT_MODELS_DIR": ("safety.pipeline", "DEFAULT_MODELS_DIR"),
    "load_training_manifest": ("safety.pipeline", "load_training_manifest"),
    "check_model_artifacts_status": ("safety.pipeline", "check_model_artifacts_status"),
    "scan_saved_docking_runs": ("safety.pipeline", "scan_saved_docking_runs"),
    "scan_saved_md_runs": ("safety.pipeline", "scan_saved_md_runs"),
    "build_context_from_docking_run": ("safety.pipeline", "build_context_from_docking_run"),
    "build_context_from_session": ("safety.pipeline", "build_context_from_session"),
    "get_nephro_neuro_screen": ("safety.pipeline", "get_nephro_neuro_screen"),
    "run_tab4_analysis": ("safety.pipeline", "run_tab4_analysis"),
    "POCKET_CLASS_COLORS": ("safety.visualization", "POCKET_CLASS_COLORS"),
}


def __getattr__(name: str) -> Any:
    target = _LAZY_EXPORTS.get(name)
    if target is None:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    module_name, attr_name = target
    module = importlib.import_module(module_name)
    value = getattr(module, attr_name)
    globals()[name] = value
    return value


def __dir__() -> List[str]:
    return sorted(set(globals().keys()) | set(__all__))

__all__ = [
    # Schemas
    "Tab4InputContext",
    "CuratedMolecule",
    "PocketDescriptor",
    "PocketCandidate",
    "PocketAnalysisReport",
    "DualAxisADResult",
    "EndpointPrediction",
    "ADMETReport",
    "HERGReport",
    "DILIReport",
    "AMESReport",
    "AcuteToxicityReport",
    "AOPTox21Report",
    "ClinToxReport",
    "OffTargetHit",
    "OffTargetReport",
    "Tab4Report",
    # Pipeline orchestration
    "DEFAULT_MODELS_DIR",
    "load_training_manifest",
    "check_model_artifacts_status",
    "scan_saved_docking_runs",
    "scan_saved_md_runs",
    "build_context_from_docking_run",
    "build_context_from_session",
    "get_nephro_neuro_screen",
    "run_tab4_analysis",
    # Visualization palette
    "POCKET_CLASS_COLORS",
]
