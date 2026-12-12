"""
Bio-Impact Analyzer — Module A: Functional Binding Pocket Classification Package.

Wiki References (Mandatory Traceability):
- wiki/binding-site-detection.md
- wiki/fpocket-and-mdpocket.md
- wiki/p2rank-pocket-detection.md
- wiki/pocket-druggability.md
- wiki/active-site-classification-mcsa.md
- wiki/allosteric-site-prediction.md
- wiki/cryptic-and-allosteric-pockets.md
- wiki/pocket-similarity.md
"""

from pockets.allostery import compute_allopred_enm, score_allosteric_candidates
from pockets.annotations import (
    MCSA_CATALYTIC_PROPENSITY,
    TargetAnnotations,
    annotate_pocket_overlap,
    load_offline_annotation_cache,
    resolve_target_annotations,
)
from pockets.classifier import (
    CLASS_ALLOSTERIC,
    CLASS_CRYPTIC,
    CLASS_INERT,
    CLASS_ORTHOSTERIC,
    assign_pocket_functional_class,
    classify_protein_pockets,
    match_ligand_to_pockets,
)
from pockets.cryptic import MDTrajectoryPocketSummary, analyze_md_trajectory_pockets
from pockets.descriptors import (
    check_grid_box_volume,
    classify_residue_tier,
    compute_pocket_descriptors,
    evaluate_volume_window,
    score_pocket_druggability,
)
from pockets.detectors import (
    RawPocket,
    detect_available_engines,
    detect_pockets,
    detect_pockets_pure_python,
    parse_ligand_heavy_coords,
    parse_protein_heavy_atoms,
)

__all__ = [
    "CLASS_ALLOSTERIC",
    "CLASS_CRYPTIC",
    "CLASS_INERT",
    "CLASS_ORTHOSTERIC",
    "MCSA_CATALYTIC_PROPENSITY",
    "MDTrajectoryPocketSummary",
    "RawPocket",
    "TargetAnnotations",
    "analyze_md_trajectory_pockets",
    "annotate_pocket_overlap",
    "assign_pocket_functional_class",
    "check_grid_box_volume",
    "classify_protein_pockets",
    "classify_residue_tier",
    "compute_allopred_enm",
    "compute_pocket_descriptors",
    "detect_available_engines",
    "detect_pockets",
    "detect_pockets_pure_python",
    "evaluate_volume_window",
    "load_offline_annotation_cache",
    "match_ligand_to_pockets",
    "parse_ligand_heavy_coords",
    "parse_protein_heavy_atoms",
    "resolve_target_annotations",
    "score_allosteric_candidates",
    "score_pocket_druggability",
]
