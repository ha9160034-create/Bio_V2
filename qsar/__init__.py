"""QSAR curation, featurization, OOD splitting, and Applicability Domain package for Bio_V2.

Wiki Traceability:
- wiki/chemical-structure-curation-rdkit.md
- wiki/chembl-bioactivity-curation.md
- wiki/qsar-modeling-and-oecd-principles.md
- wiki/bento-2020-chembl-structure-curation.md
- wiki/applicability-domain-and-splitting.md
- wiki/scaffold-splits-admet-failures-2026.md
"""

from qsar.applicability_domain import DualAxisAD
from qsar.curation import (
    curate_molblock,
    curate_smiles,
    deduplicate_dataset,
    filter_chembl_activities,
)
from qsar.features import (
    DESCRIPTOR_NAMES,
    check_topliss_costello,
    compute_morgan_bitvect,
    compute_morgan_fp,
    compute_rdkit_2d_descriptors,
    featurize_molecule,
    featurize_smiles_list,
    prune_collinear_descriptors,
)
from qsar.splitting import (
    bemis_murcko_scaffold,
    scaffold_split,
    structural_frontier_split,
    temporal_split,
    y_scrambling_check,
)

__all__ = [
    # Structure & bioactivity curation
    "curate_smiles",
    "curate_molblock",
    "deduplicate_dataset",
    "filter_chembl_activities",
    # Featurization & OECD descriptor guardrails
    "DESCRIPTOR_NAMES",
    "compute_morgan_fp",
    "compute_morgan_bitvect",
    "compute_rdkit_2d_descriptors",
    "featurize_molecule",
    "featurize_smiles_list",
    "prune_collinear_descriptors",
    "check_topliss_costello",
    # OOD dataset splitters & Y-scrambling
    "bemis_murcko_scaffold",
    "scaffold_split",
    "structural_frontier_split",
    "temporal_split",
    "y_scrambling_check",
    # Dual-axis Applicability Domain
    "DualAxisAD",
]
