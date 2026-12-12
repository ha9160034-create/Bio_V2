"""
Shared dataclass schemas for Bio-Impact Analyzer Tab 4:
Functional Pocket Classification, Chemical Structure Curation, QSAR/ADMET,
Comprehensive Toxicity, and Off-Target / DDI Safety Profiling.

Design, thresholds, and scientific guardrails are grounded in:
- Pocket detection & classification:
  wiki/binding-site-detection.md, wiki/fpocket-and-mdpocket.md,
  wiki/p2rank-pocket-detection.md, wiki/pocket-druggability.md,
  wiki/active-site-classification-mcsa.md, wiki/allosteric-site-prediction.md,
  wiki/cryptic-and-allosteric-pockets.md, wiki/pocket-similarity.md
- Structure curation, QSAR, AD & ADMET:
  wiki/chemical-structure-curation-rdkit.md, wiki/chembl-bioactivity-curation.md,
  wiki/qsar-modeling-and-oecd-principles.md, wiki/applicability-domain-and-splitting.md,
  wiki/molecular-ml-benchmarks-tdc-moleculenet.md, wiki/admet-prediction-platforms.md
- Comprehensive toxicity & AOPs:
  wiki/herg-cardiotoxicity.md, wiki/dili-hepatotoxicity.md,
  wiki/mutagenicity-ames-and-toxicophores.md, wiki/acute-toxicity-ld50-ghs-and-protox.md,
  wiki/adverse-outcome-pathways-aop.md, wiki/clinical-toxicity-clintox-and-sider.md,
  wiki/drug-drug-interaction-prediction.md
- Off-target profiling & screening artifacts:
  wiki/off-target-prediction-sea-and-safety44.md, wiki/chemical-screening-artifacts.md
"""

from dataclasses import asdict, dataclass, field
from typing import Any, Dict, List, Optional, Tuple


class _DictSerializable:
    """Mixin providing uniform dictionary serialization via dataclasses.asdict."""

    def to_dict(self) -> Dict[str, Any]:
        return asdict(self)  # type: ignore[arg-type]


# ---------------------------------------------------------------------------
# Phase 1: Input Context, Structure Curation & Functional Pocket Schemas
# ---------------------------------------------------------------------------


@dataclass
class Tab4InputContext(_DictSerializable):
    pdb_id: str = ""
    receptor_pdb_text: str = ""
    receptor_pdb_path: Optional[str] = None
    chain_id: Optional[str] = None
    docked_pose_pdbqt: str = ""
    ref_ligand_pdb: str = ""
    grid_box: Optional[Any] = None
    ligand_name: str = ""
    raw_smiles: str = ""
    docking_run_dir: Optional[str] = None
    md_run_dir: Optional[str] = None
    md_trajectory_pdb_path: Optional[str] = None
    daily_dose_mg: Optional[float] = None
    free_cmax_uM: Optional[float] = None
    is_covalent_intended: bool = False


@dataclass
class CuratedMolecule(_DictSerializable):
    raw_smiles: str
    standardized_smiles: str = ""
    v2000_molblock: str = ""
    inchikey: str = ""
    inchikey_connectivity: str = ""
    checker_max_score: int = 0
    checker_issues: List[Any] = field(default_factory=list)
    exclude_flag: bool = False
    exclude_reason: str = ""
    salts_stripped: bool = False
    pipeline_backend: str = "chembl_structure_pipeline"
    is_valid: bool = False
    warnings: List[str] = field(default_factory=list)


@dataclass
class PocketDescriptor(_DictSerializable):
    volume_a3: float = 0.0
    total_sasa: float = 0.0
    polar_sasa: float = 0.0
    apolar_sasa: float = 0.0
    n_alpha_spheres: int = 0
    apolar_alpha_sphere_proportion: float = 0.0
    mean_alpha_sphere_radius: float = 0.0
    mean_local_hydrophobic_density: float = 0.0
    hydrophobicity_score: float = 0.0
    polarity_score: float = 0.0
    charge_score: float = 0.0
    proportion_polar_atoms: float = 0.0
    alpha_sphere_density: float = 0.0
    com_max_dist: float = 0.0
    aromatic_residue_fraction: float = 0.0
    mean_rsa: float = 0.5
    protrusion_score: float = 0.0
    flexibility_score: float = 0.0
    fpocket_score: float = 0.0
    fpocket_druggability: float = 0.0


@dataclass
class PocketCandidate(_DictSerializable):
    pocket_id: str
    rank: int
    engine_used: str
    center: Tuple[float, float, float]
    residues: List[str]
    residue_names: List[str] = field(default_factory=list)
    residue_count: int = 0
    residue_tier: str = ""
    descriptors: PocketDescriptor = field(default_factory=PocketDescriptor)
    druggability_score: float = 0.0
    druggability_sd: float = 0.0
    druggability_source: str = "heuristic_pockdrug"
    ad_inlier: bool = True
    functional_class: str = "Inert / Low-Druggability Cavity"
    confidence_badge: str = "Low"
    is_docked_pocket: bool = False
    ligand_overlap_ppc_a: Optional[float] = None
    ligand_overlap_moc_lig_frac: float = 0.0
    ligand_overlap_moc_pocket_frac: float = 0.0
    mcsa_overlap: List[str] = field(default_factory=list)
    uniprot_overlap: List[str] = field(default_factory=list)
    co_crystal_overlap: List[str] = field(default_factory=list)
    catalytic_propensity_mean: float = 1.0
    allosteric_score: float = 0.0
    enm_coupling_e200: Optional[float] = None
    enm_coupling_eall: Optional[float] = None
    asd_annotation_source: str = ""
    md_occupancy_frac: Optional[float] = None
    md_volume_mean_a3: Optional[float] = None
    md_volume_max_a3: Optional[float] = None
    md_frames_analyzed: int = 0
    alpha_spheres: List[Any] = field(default_factory=list)
    evidence_notes: List[str] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)


@dataclass
class PocketAnalysisReport(_DictSerializable):
    pdb_id: str
    engine_used: str
    available_engines: Dict[str, Any] = field(default_factory=dict)
    pockets: List[PocketCandidate] = field(default_factory=list)
    docked_pocket_id: Optional[str] = None
    docked_pocket_class: str = "Unassigned"
    docked_pocket_confidence: str = "Low"
    docked_pocket_druggability: Optional[float] = None
    md_frames_analyzed: int = 0
    warnings: List[str] = field(default_factory=list)
    runtime_ms: float = 0.0


# ---------------------------------------------------------------------------
# Phase 2-4: Forward-Compatible QSAR, ADMET, Toxicity & Off-Target Schemas
# ---------------------------------------------------------------------------


@dataclass
class DualAxisADResult(_DictSerializable):
    """Dual-axis Applicability Domain check (Morgan/ECFP4 Tanimoto + physchem density)."""

    in_domain: bool = True
    ad_status: str = "In-Domain"  # "In-Domain" | "Borderline" | "Out-of-Domain"
    confidence_tier: str = "High"  # "High" | "Medium" | "Low"
    max_tanimoto: float = 0.0
    mean_top5_tanimoto: float = 0.0
    tanimoto_threshold: float = 0.33
    structural_in_domain: bool = True
    physchem_distance: float = 0.0
    physchem_knn_sparsity: float = 0.0
    physchem_distance_threshold: float = 0.0
    physchem_in_domain: bool = True
    nearest_neighbors: List[Dict[str, Any]] = field(default_factory=list)
    warning: str = ""
    warnings: List[str] = field(default_factory=list)


@dataclass
class EndpointPrediction(_DictSerializable):
    """Generic QSAR/ADMET/Toxicity model output with OECD AD and uncertainty."""

    endpoint: str = ""
    task_type: str = "classification"  # "classification" | "regression"
    prediction: Any = None
    probability: Optional[float] = None
    value: Optional[float] = None
    units: str = ""
    uncertainty: Optional[float] = None
    risk_level: str = "Unknown"  # "Low" | "Moderate" | "High" | "Unknown"
    ad_result: Optional[DualAxisADResult] = None
    model_name: str = ""
    model_version: str = ""
    calibration_metrics: Dict[str, Any] = field(default_factory=dict)
    evidence_notes: List[str] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)


@dataclass
class ADMETReport(_DictSerializable):
    """Physicochemical, drug-likeness, screening-artifact, and ADME summary."""

    inchikey: str = ""
    standardized_smiles: str = ""
    physchem: Dict[str, Any] = field(default_factory=dict)
    drug_likeness: Dict[str, Any] = field(default_factory=dict)
    bioavailability_score: Optional[float] = None
    sa_score: Optional[float] = None
    esol_log_s: Optional[float] = None
    esol_solubility_class: str = ""
    boiled_egg: Dict[str, Any] = field(default_factory=dict)
    pains_alerts: List[Dict[str, Any]] = field(default_factory=list)
    brenk_alerts: List[Dict[str, Any]] = field(default_factory=list)
    aggregator_risk: Dict[str, Any] = field(default_factory=dict)
    endpoints: Dict[str, EndpointPrediction] = field(default_factory=dict)
    cyp_profile: Dict[str, EndpointPrediction] = field(default_factory=dict)
    ad_summary: Optional[DualAxisADResult] = None
    warnings: List[str] = field(default_factory=list)
    runtime_ms: float = 0.0


@dataclass
class HERGReport(_DictSerializable):
    """ICH S7B hERG (KCNH2) cardiotoxicity assessment with ISE-map AD and >=30x free-Cmax margin."""

    prediction: Optional[EndpointPrediction] = None
    probability: Optional[float] = None
    predicted_pic50: Optional[float] = None
    predicted_ic50_uM: Optional[float] = None
    ise_adl_level: Optional[int] = None
    ise_cl_level: Optional[int] = None
    ad_result: Optional[DualAxisADResult] = None
    free_cmax_uM: Optional[float] = None
    safety_margin_fold: Optional[float] = None
    safety_margin_adequate: Optional[bool] = None
    borderline_10uM_flag: bool = False
    sb_docking_triggered: bool = False
    sb_7cn1_mean_score: Optional[float] = None
    risk_level: str = "Unknown"
    mitigation_notes: List[str] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)


@dataclass
class DILIReport(_DictSerializable):
    """DILIst/DILIrank hepatotoxicity paired with Rule-of-Two and liver AOP sub-models."""

    prediction: Optional[EndpointPrediction] = None
    probability: Optional[float] = None
    ad_result: Optional[DualAxisADResult] = None
    rule_of_two_triggered: Optional[bool] = None
    rule_of_two_logp: Optional[float] = None
    rule_of_two_daily_dose_mg: Optional[float] = None
    bsep_inhibition: Optional[EndpointPrediction] = None
    nrf2_oxidative_stress: Optional[EndpointPrediction] = None
    mitochondrial_toxicity: Optional[EndpointPrediction] = None
    reactive_metabolite_alerts: List[Dict[str, Any]] = field(default_factory=list)
    hili_botanical_drift_flag: bool = False
    risk_level: str = "Unknown"
    evidence_notes: List[str] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)


@dataclass
class AMESReport(_DictSerializable):
    """ICH M7 consensus Ames mutagenicity (statistical QSAR + toxicophore alerts + 3D planarity)."""

    prediction: Optional[EndpointPrediction] = None
    probability: Optional[float] = None
    ad_result: Optional[DualAxisADResult] = None
    toxicophore_alerts: List[Dict[str, Any]] = field(default_factory=list)
    steric_detoxification_exceptions: List[str] = field(default_factory=list)
    planarity_pbf: Optional[float] = None
    spherocity_index: Optional[float] = None
    ich_m7_consensus: str = "Inconclusive"
    risk_level: str = "Unknown"
    evidence_notes: List[str] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)


@dataclass
class AcuteToxicityReport(_DictSerializable):
    """Rodent oral LD50 regression, WHO/GHS hazard class, and top-3 analog read-across."""

    prediction: Optional[EndpointPrediction] = None
    predicted_ld50_mg_kg: Optional[float] = None
    predicted_log_ld50: Optional[float] = None
    ghs_class: Optional[int] = None
    ghs_label: str = ""
    who_highly_toxic_flag: bool = False
    top3_analogs: List[Dict[str, Any]] = field(default_factory=list)
    ad_result: Optional[DualAxisADResult] = None
    risk_level: str = "Unknown"
    warnings: List[str] = field(default_factory=list)


@dataclass
class AOPTox21Report(_DictSerializable):
    """Tox21 12-pathway (7 NR + 5 SR) predictions linked to OECD AOP MIE -> KE -> AO chains."""

    tox21_endpoints: Dict[str, EndpointPrediction] = field(default_factory=dict)
    mie_hits: List[Dict[str, Any]] = field(default_factory=list)
    linked_aops: List[Dict[str, Any]] = field(default_factory=list)
    active_nr_count: int = 0
    active_sr_count: int = 0
    risk_level: str = "Unknown"
    caveat: str = "MIE/Tox21 activation alone does not guarantee an in vivo apical adverse outcome."
    warnings: List[str] = field(default_factory=list)


@dataclass
class ClinToxReport(_DictSerializable):
    """Clinical trial toxicity (ClinTox / PrOCTOR target-biology risk) and SIDER 4 ADR lookup."""

    prediction: Optional[EndpointPrediction] = None
    clintox_probability: Optional[float] = None
    proctor_score: Optional[float] = None
    proctor_used_target_biology: bool = False
    sider_matched_drug: Optional[str] = None
    sider_adrs: List[Dict[str, Any]] = field(default_factory=list)
    ad_result: Optional[DualAxisADResult] = None
    risk_level: str = "Unknown"
    warnings: List[str] = field(default_factory=list)


@dataclass
class OffTargetHit(_DictSerializable):
    """Single predicted secondary-pharmacology hit (SEA + Morgan2 maxTC) with Safety44 tagging."""

    target_name: str
    gene_symbol: str = ""
    uniprot_id: str = ""
    chembl_target_id: str = ""
    target_class: str = ""
    is_safety44: bool = False
    sea_z_score: Optional[float] = None
    sea_p_value: Optional[float] = None
    sea_votes: int = 0
    sea_total_fps: int = 0
    max_tc_morgan2: float = 0.0
    confidence_tier: str = "Low"  # "High" (>0.66) | "Medium" (0.33-0.66) | "Low" (<0.33)
    low_confidence_flag: bool = True
    nearest_active_smiles: str = ""
    nearest_active_pchembl: Optional[float] = None
    safety_implication: str = ""
    linked_aop_ids: List[str] = field(default_factory=list)


@dataclass
class OffTargetReport(_DictSerializable):
    """Safety44 off-target screening, promiscuity index, and Tier-1/Tier-2 DDI alerts."""

    hits: List[OffTargetHit] = field(default_factory=list)
    safety44_hits: List[OffTargetHit] = field(default_factory=list)
    promiscuity_index_pct: float = 0.0
    promiscuity_tier: str = "Selective"  # "Selective" | "Medium" | "Promiscuous"
    max_tc_overall: float = 0.0
    low_similarity_warning: bool = False
    cyp_ddi_alerts: List[Dict[str, Any]] = field(default_factory=list)
    pd_ddi_collisions: List[Dict[str, Any]] = field(default_factory=list)
    ddi_cold_start_warning: str = ""
    warnings: List[str] = field(default_factory=list)
    runtime_ms: float = 0.0


@dataclass
class Tab4Report(_DictSerializable):
    """Top-level aggregate report for Tab 4 (Functional Pocket, QSAR/ADMET, Toxicity & Off-Target)."""

    input_context: Optional[Tab4InputContext] = None
    curated_molecule: Optional[CuratedMolecule] = None
    pocket_report: Optional[PocketAnalysisReport] = None
    admet_report: Optional[ADMETReport] = None
    herg_report: Optional[HERGReport] = None
    dili_report: Optional[DILIReport] = None
    ames_report: Optional[AMESReport] = None
    acute_toxicity_report: Optional[AcuteToxicityReport] = None
    aop_tox21_report: Optional[AOPTox21Report] = None
    clintox_report: Optional[ClinToxReport] = None
    off_target_report: Optional[OffTargetReport] = None
    overall_safety_tier: str = "Unknown"
    executive_summary: List[str] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)
    runtime_ms: float = 0.0
