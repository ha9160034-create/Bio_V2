"""
Functional Pocket Classification Orchestrator (Tab 4 — Module A).

Wiki References (Mandatory Traceability):
- wiki/binding-site-detection.md: Site validation, co-crystal site definition, 27,000 A^3 GridBox warning.
- wiki/fpocket-and-mdpocket.md: Voronoi/alpha-sphere cavity detection, 0.936 allosteric recall,
  PPc (<= 4.0 A) and MOc (>= 50% ligand atoms within 3 A & >= 20% pocket spheres within 3 A) criteria,
  and >= 200 MD frames cryptic-tracking guardrail.
- wiki/p2rank-pocket-detection.md: High-precision orthosteric detection (100% recall) paired with fpocket.
- wiki/pocket-druggability.md: PockDrug residue-count guardrails (<10 decoy, 10-13 caution, >=14 reliable),
  200-800 A^3 pharmacological volume window, and PocketBagger PU + AD druggability scoring.
- wiki/active-site-classification-mcsa.md: M-CSA/UniProt catalytic annotation, His=7.0 catalytic propensity,
  CHED metal triad, and M-CSA coverage-gap guardrail for non-enzymatic targets.
- wiki/allosteric-site-prediction.md: PASSer + AlloPred ENM perturbation, ASD2023 experimental vs.
  computational (AlloSite > 0.6) separation, and Top-3 pocket inspection rule.
- wiki/cryptic-and-allosteric-pockets.md: MD-induced cryptic pocket classification & occupancy.
- wiki/pocket-similarity.md: Size-normalized cavity overlap and structural hypothesis caveats.
"""

from __future__ import annotations

from dataclasses import replace
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
from scipy.spatial import cKDTree

from pockets.allostery import compute_allopred_enm, score_allosteric_candidates
from pockets.annotations import TargetAnnotations, annotate_pocket_overlap, resolve_target_annotations
from pockets.cryptic import MDTrajectoryPocketSummary, analyze_md_trajectory_pockets
from pockets.descriptors import (
    check_grid_box_volume,
    classify_residue_tier,
    compute_pocket_descriptors,
    evaluate_volume_window,
    score_pocket_druggability,
)
from pockets.detectors import ProteinAtom, RawPocket, detect_pockets, parse_ligand_heavy_coords
from safety.schemas import (
    PocketAnalysisReport,
    PocketCandidate,
    PocketDescriptor,
    Tab4InputContext,
)


# Canonical Tab 4 Functional Classes
CLASS_ORTHOSTERIC = "Orthosteric (Active Site)"
CLASS_ALLOSTERIC = "Allosteric (Regulatory Site)"
CLASS_CRYPTIC = "Cryptic (MD-Induced)"
CLASS_INERT = "Inert / Low-Druggability Cavity"


# ---------------------------------------------------------------------------
# Docked Pose / Reference Ligand / GridBox Matching (PPc & MOc Criteria)
# ---------------------------------------------------------------------------

def match_ligand_to_pockets(
    raw_pockets: Sequence[RawPocket],
    ligand_coords: np.ndarray,
    grid_box: Optional[Any] = None,
) -> Tuple[Optional[str], Dict[str, Tuple[Optional[float], float, float]], str]:
    """Match a docked pose (or ref ligand / grid center) to detected pockets using PPc & MOc.

    Criteria from wiki/leguilloux-2009-fpocket.md & wiki/fpocket-and-mdpocket.md:
    - PocketPicker Criterion (PPc): distance from pocket geometric center to nearest ligand atom <= 4.0 A.
    - Mutual Overlap Criterion (MOc): >= 50% of ligand atoms within 3.0 A of any pocket alpha sphere
      AND >= 20% of pocket alpha spheres within 3.0 A of any ligand atom.
    - Graceful fallback: if neither strict criterion triggers (e.g., slightly shifted docked pose or
      grid-box-only context), match the closest overlapping pocket within 8.0 A.
    """
    overlap_stats: Dict[str, Tuple[Optional[float], float, float]] = {}
    if not raw_pockets:
        return None, overlap_stats, "no_pockets"

    has_ligand = len(ligand_coords) > 0
    grid_center: Optional[np.ndarray] = None
    if grid_box is not None:
        if isinstance(grid_box, dict):
            grid_center = np.array(
                [float(grid_box.get("center_x", 0.0)), float(grid_box.get("center_y", 0.0)), float(grid_box.get("center_z", 0.0))],
                dtype=np.float64,
            )
        else:
            grid_center = np.array(
                [float(getattr(grid_box, "center_x", 0.0)), float(getattr(grid_box, "center_y", 0.0)), float(getattr(grid_box, "center_z", 0.0))],
                dtype=np.float64,
            )

    if not has_ligand and grid_center is None:
        return None, overlap_stats, "no_query_pose"

    lig_tree = cKDTree(ligand_coords) if has_ligand else None
    best_moc_id: Optional[str] = None
    best_moc_score = -1.0
    best_ppc_id: Optional[str] = None
    best_ppc_dist = float("inf")
    best_fallback_id: Optional[str] = None
    best_fallback_score = -1.0

    for p in raw_pockets:
        p_center = np.asarray(p.center, dtype=np.float64)
        s_coords = p.sphere_coords if len(p.sphere_coords) > 0 else p_center.reshape(1, 3)

        if has_ligand and lig_tree is not None:
            ppc_dist = float(lig_tree.query(p_center, k=1)[0])
            stree = cKDTree(s_coords)
            lig_to_sph_d, _ = stree.query(ligand_coords, k=1)
            sph_to_lig_d, _ = lig_tree.query(s_coords, k=1)
            moc_lig_frac = float(np.mean(lig_to_sph_d <= 3.0))
            moc_pkt_frac = float(np.mean(sph_to_lig_d <= 3.0))
            overlap_stats[p.pocket_id] = (round(ppc_dist, 3), round(moc_lig_frac, 4), round(moc_pkt_frac, 4))

            # Strict MOc match
            if moc_lig_frac >= 0.50 and moc_pkt_frac >= 0.20:
                score = moc_lig_frac + moc_pkt_frac
                if score > best_moc_score:
                    best_moc_score = score
                    best_moc_id = p.pocket_id

            # Strict PPc match
            if ppc_dist <= 4.0 and ppc_dist < best_ppc_dist:
                best_ppc_dist = ppc_dist
                best_ppc_id = p.pocket_id

            # Fallback metric: ligand atoms within 4.5 A + inverse center distance
            lig_45 = float(np.mean(lig_to_sph_d <= 4.5))
            if lig_45 > 0.15 or ppc_dist <= 8.0:
                fb_score = lig_45 * 2.0 + max(0.0, (8.0 - ppc_dist) / 8.0)
                if fb_score > best_fallback_score:
                    best_fallback_score = fb_score
                    best_fallback_id = p.pocket_id
        elif grid_center is not None:
            g_dist = float(np.linalg.norm(p_center - grid_center))
            overlap_stats[p.pocket_id] = (round(g_dist, 3), 0.0, 0.0)
            if g_dist <= 8.0:
                fb_score = max(0.0, (8.0 - g_dist) / 8.0)
                if fb_score > best_fallback_score:
                    best_fallback_score = fb_score
                    best_fallback_id = p.pocket_id

    if best_moc_id is not None:
        return best_moc_id, overlap_stats, "MOc"
    if best_ppc_id is not None:
        return best_ppc_id, overlap_stats, "PPc"
    if best_fallback_id is not None:
        return best_fallback_id, overlap_stats, "closest_fallback"
    return None, overlap_stats, "unmatched"


# ---------------------------------------------------------------------------
# Functional Class & Confidence Assignment Logic
# ---------------------------------------------------------------------------

def assign_pocket_functional_class(
    residue_count: int,
    druggability_score: float,
    ad_inlier: bool,
    mcsa_overlap: Sequence[str],
    uniprot_overlap: Sequence[str],
    co_crystal_overlap: Sequence[str],
    catalytic_propensity_mean: float,
    allosteric_score: float,
    asd_annotation_source: str,
    enm_coupling_e200: Optional[float],
    enm_is_top_coupled: bool,
    is_md_emergent_cryptic: bool,
    md_occupancy_frac: Optional[float],
    md_volume_max_a3: Optional[float],
    static_volume_a3: float,
    rank: int,
    has_any_db_annotation: bool,
) -> Tuple[str, str, List[str]]:
    """Classify a single pocket into one of the 4 canonical Tab 4 functional classes + confidence badge."""
    notes: List[str] = []

    # 1. Hard PockDrug decoy/inert size guardrail (<10 residues)
    if residue_count < 10:
        notes.append(
            f"Classified as Inert / Low-Druggability Cavity per PockDrug <10 residue guardrail ({residue_count} residues)."
        )
        return CLASS_INERT, "Low", notes

    # 2. MD-induced cryptic pocket (absent in static crystal or transient expansion from closed state)
    if is_md_emergent_cryptic:
        notes.append(
            f"Cryptic pocket emerged dynamically across MD trajectory (occupancy={md_occupancy_frac:.2f})."
        )
        conf = "Moderate" if (residue_count >= 14 and druggability_score >= 0.45) else "Low"
        return CLASS_CRYPTIC, conf, notes

    if (
        md_occupancy_frac is not None
        and md_volume_max_a3 is not None
        and static_volume_a3 < 160.0
        and md_volume_max_a3 >= 260.0
        and 0.10 <= md_occupancy_frac <= 0.85
    ):
        notes.append(
            f"Static micro-cavity ({static_volume_a3:.0f} A^3) expanded dynamically to {md_volume_max_a3:.0f} A^3 "
            f"in MD (occupancy={md_occupancy_frac:.2f})."
        )
        return CLASS_CRYPTIC, "Moderate", notes

    # 3. Orthosteric (Active Site) evidence
    has_mcsa = len(mcsa_overlap) >= 1
    has_uniprot = len(uniprot_overlap) >= 3
    has_cocrystal = len(co_crystal_overlap) >= 4
    is_asd_exp_only = (asd_annotation_source == "ASD2023_experimental") and not (has_mcsa or has_uniprot)

    if (has_mcsa or has_uniprot or (has_cocrystal and not is_asd_exp_only)):
        reasons = []
        if has_mcsa:
            reasons.append(f"M-CSA catalytic overlap ({', '.join(mcsa_overlap[:5])})")
        if has_uniprot:
            reasons.append(f"UniProt active/binding overlap ({len(uniprot_overlap)} residues)")
        if has_cocrystal:
            reasons.append(f"co-crystal ligand contact overlap ({len(co_crystal_overlap)} residues)")
        notes.append("Orthosteric active-site assignment supported by " + "; ".join(reasons) + ".")

        if residue_count >= 14 and ad_inlier and (has_mcsa or len(uniprot_overlap) >= 5 or has_cocrystal):
            conf = "High"
        else:
            conf = "Moderate"
        return CLASS_ORTHOSTERIC, conf, notes

    # 4. Allosteric (Regulatory Site) evidence
    if asd_annotation_source == "ASD2023_experimental":
        notes.append("Overlaps experimentally curated ASD2023 allosteric regulatory pocket.")
        conf = "High" if (residue_count >= 14 and ad_inlier) else "Moderate"
        return CLASS_ALLOSTERIC, conf, notes

    if allosteric_score >= 0.60 and druggability_score >= 0.35:
        if enm_is_top_coupled and enm_coupling_e200 is not None and enm_coupling_e200 > 0.0:
            notes.append(
                f"Putative allosteric site: PASSer/AlloSite score {allosteric_score:.2f} (>0.60) "
                f"corroborated by AlloPred ENM active-site coupling (E_200={enm_coupling_e200:.4f})."
            )
            conf = "Moderate" if residue_count >= 14 else "Low"
        else:
            notes.append(
                f"Putative allosteric site: computational PASSer/AlloSite score {allosteric_score:.2f} (>0.60); "
                "not yet experimentally confirmed in ASD2023."
            )
            conf = "Moderate" if (residue_count >= 14 and allosteric_score >= 0.72) else "Low"
        return CLASS_ALLOSTERIC, conf, notes

    # 5. Unannotated protein fallback (M-CSA coverage gap guardrail: absence of M-CSA != non-orthosteric)
    if (
        not has_any_db_annotation
        and rank == 1
        and residue_count >= 14
        and druggability_score >= 0.50
        and catalytic_propensity_mean >= 1.15
    ):
        notes.append(
            "Top-ranked druggable pocket with enriched catalytic residue propensity on an unannotated "
            "target (M-CSA covers ~30% of EC enzymes and 0% of non-enzymatic targets); provisionally "
            "assigned as putative Orthosteric (Active Site)."
        )
        return CLASS_ORTHOSTERIC, "Moderate", notes

    # 6. Default: Inert / Low-Druggability Cavity
    if druggability_score >= 0.50 and residue_count >= 14:
        notes.append(
            f"Druggable secondary surface cavity (P={druggability_score:.2f}) without M-CSA/UniProt "
            "or strong allosteric coupling evidence; inspect manually within Top-3 candidates."
        )
        return CLASS_INERT, "Moderate", notes

    notes.append(
        f"Low druggability (P={druggability_score:.2f}) and no active-site/allosteric annotation."
    )
    return CLASS_INERT, "Low", notes


# ---------------------------------------------------------------------------
# Main Public API: classify_protein_pockets
# ---------------------------------------------------------------------------

def _resolve_pdb_inputs(ctx: Tab4InputContext) -> Tuple[str, Optional[str], str, str, Optional[str]]:
    """Resolve receptor PDB text/path, docked pose PDBQT, ref ligand PDB, and MD trajectory path."""
    receptor_text = ctx.receptor_pdb_text or ""
    receptor_path = ctx.receptor_pdb_path
    docked_pdbqt = ctx.docked_pose_pdbqt or ""
    ref_ligand = ctx.ref_ligand_pdb or ""
    md_traj_path = ctx.md_trajectory_pdb_path

    # Fall back to files inside docking_run_dir / md_run_dir when provided
    if not receptor_text and receptor_path and Path(receptor_path).exists():
        receptor_text = Path(receptor_path).read_text(encoding="utf-8", errors="ignore")

    if not receptor_text and ctx.docking_run_dir:
        d_dir = Path(ctx.docking_run_dir)
        for fname in ("receptor_clean.pdb", "receptor_source.pdb"):
            cand = d_dir / fname
            if cand.exists():
                receptor_path = str(cand)
                receptor_text = cand.read_text(encoding="utf-8", errors="ignore")
                break

    if not ref_ligand and ctx.docking_run_dir:
        cand = Path(ctx.docking_run_dir) / "reference_ligand.pdb"
        if cand.exists():
            ref_ligand = cand.read_text(encoding="utf-8", errors="ignore")

    if not docked_pdbqt and ctx.docking_run_dir:
        d_dir = Path(ctx.docking_run_dir)
        for cand in sorted(d_dir.glob("out_seed_*.pdbqt")):
            docked_pdbqt = cand.read_text(encoding="utf-8", errors="ignore")
            break

    if not md_traj_path and ctx.md_run_dir:
        cand = Path(ctx.md_run_dir) / "trajectory_pbc_fit.pdb"
        if cand.exists():
            md_traj_path = str(cand)

    return receptor_text, receptor_path, docked_pdbqt, ref_ligand, md_traj_path


def _remap_cryptic_pockets_to_static_atoms(
    cryptic_pockets: Sequence[RawPocket],
    static_atoms: Sequence[ProteinAtom],
) -> List[RawPocket]:
    """Remap MD-derived cryptic pocket atom indices onto the static receptor `atoms` array.

    MD trajectories (e.g., GROMACS `trjconv`) can differ in atom count or ordering from the
    static crystal PDB (e.g., terminal `OC1`/`OC2`, hydrogens/ligands stripped, or chain shifts).
    Remaps by exact `residue_key` (`CHAIN:RESSEQ`), falling back to `resseq` and finally nearest
    spatial neighbors so every `atom_indices` entry strictly satisfies `0 <= idx < len(static_atoms)`.
    """
    n_static = len(static_atoms)
    if not cryptic_pockets:
        return []
    if n_static == 0:
        return [
            replace(cp, atom_indices=np.empty((0,), dtype=np.int64))
            for cp in cryptic_pockets
        ]

    res_key_to_indices: Dict[str, List[int]] = {}
    resseq_to_indices: Dict[int, List[int]] = {}
    for idx, atom in enumerate(static_atoms):
        res_key_to_indices.setdefault(atom.residue_key, []).append(idx)
        resseq_to_indices.setdefault(atom.resseq, []).append(idx)

    static_coords = np.array([[a.x, a.y, a.z] for a in static_atoms], dtype=np.float64)
    static_tree = cKDTree(static_coords)

    remapped: List[RawPocket] = []
    for cp in cryptic_pockets:
        matched: Set[int] = set()

        # 1. Primary mapping: exact residue_key ('CHAIN:RESSEQ')
        for rkey in cp.residues:
            for idx in res_key_to_indices.get(rkey, ()):
                matched.add(idx)

        # 2. Secondary mapping: residue sequence number (handles chain-ID relabeling in MD)
        if not matched:
            for rkey in cp.residues:
                tail = rkey.rsplit(":", 1)[-1]
                try:
                    rnum = int(tail)
                except ValueError:
                    continue
                for idx in resseq_to_indices.get(rnum, ()):
                    matched.add(idx)

        # 3. Spatial fallback: nearest static atoms within 5.0 A (or k-nearest to pocket center)
        if not matched:
            query_pts = (
                cp.sphere_coords
                if len(cp.sphere_coords) > 0
                else np.asarray(cp.center, dtype=np.float64).reshape(1, 3)
            )
            for sub in static_tree.query_ball_point(query_pts, r=5.0):
                for idx in sub:
                    matched.add(int(idx))
            if not matched:
                k_near = min(20, n_static)
                _, nearest = static_tree.query(np.asarray(cp.center, dtype=np.float64), k=k_near)
                for idx in np.atleast_1d(nearest):
                    matched.add(int(idx))

        valid_indices = np.array(
            sorted(i for i in matched if 0 <= i < n_static),
            dtype=np.int64,
        )
        if len(valid_indices) > 0:
            remapped_residues = sorted({static_atoms[i].residue_key for i in valid_indices})
            remapped_resnames = sorted({static_atoms[i].residue_label for i in valid_indices})
        else:
            remapped_residues = list(cp.residues)
            remapped_resnames = list(cp.residue_names)

        remapped.append(
            replace(
                cp,
                atom_indices=valid_indices,
                residues=remapped_residues,
                residue_names=remapped_resnames,
            )
        )

    return remapped


def classify_protein_pockets(
    ctx: Tab4InputContext,
    enable_online_annotation: bool = False,
    run_enm: bool = True,
    prefer_external_detectors: bool = True,
) -> PocketAnalysisReport:
    """Run the full Module A Functional Pocket Classification workflow on Tab4InputContext.

    Returns a complete PocketAnalysisReport with 19 descriptors per cavity, PockDrug residue-count
    tiers, PocketBagger/PockDrug druggability + SD + AD flags, M-CSA/UniProt/ASD2023 annotations,
    AlloPred C-alpha ENM coupling, optional Tab 3 MD cryptic tracking, and docked-pose matching.
    """
    t0 = time.perf_counter()
    report_warnings: List[str] = []

    receptor_text, receptor_path, docked_pdbqt, ref_ligand, md_traj_path = _resolve_pdb_inputs(ctx)

    # Check GridBox > 27,000 A^3 guardrail (wiki/binding-site-detection.md)
    grid_warn = check_grid_box_volume(ctx.grid_box)
    if grid_warn:
        report_warnings.append(grid_warn)

    if not receptor_text.strip():
        report_warnings.append("No receptor PDB structure provided in Tab4InputContext.")
        return PocketAnalysisReport(
            pdb_id=ctx.pdb_id or "",
            engine_used="None",
            available_engines={},
            pockets=[],
            warnings=report_warnings,
            runtime_ms=round((time.perf_counter() - t0) * 1000.0, 2),
        )

    # 1. Pocket detection (P2Rank/fpocket consensus if installed, else PurePython-AlphaSphere)
    raw_pockets, atoms, engine_used, available_engines, det_warnings = detect_pockets(
        pdb_text=receptor_text,
        pdb_path=receptor_path,
        chain_id=ctx.chain_id,
        prefer_external=prefer_external_detectors,
    )
    report_warnings.extend(det_warnings)

    # 2. Target-level annotations (M-CSA / UniProt / ASD2023 + co-crystal contacts)
    annotations: TargetAnnotations = resolve_target_annotations(
        pdb_id=ctx.pdb_id,
        atoms=atoms,
        ref_ligand_pdb=ref_ligand,
        raw_pdb_text=receptor_text,
        enable_online=enable_online_annotation,
    )
    report_warnings.extend(annotations.warnings)
    pdb_id_resolved = annotations.pdb_id or ctx.pdb_id or ""

    # 3. Optional MD trajectory cryptic pocket tracking (Tab 3 handoff)
    md_summary: Optional[MDTrajectoryPocketSummary] = None
    md_frames_analyzed = 0
    if md_traj_path and Path(md_traj_path).exists():
        md_summary = analyze_md_trajectory_pockets(
            trajectory_pdb_path=md_traj_path,
            static_pockets=raw_pockets,
            chain_id=ctx.chain_id,
        )
        md_frames_analyzed = md_summary.md_frames_analyzed
        report_warnings.extend(md_summary.warnings)
        # Append any newly emerged cryptic pockets so they receive descriptors & classification,
        # remapping MD atom indices onto static `atoms` so bounds (0 <= idx < len(atoms)) always hold.
        if md_summary.cryptic_pockets:
            remapped_cryptic = _remap_cryptic_pockets_to_static_atoms(
                md_summary.cryptic_pockets,
                atoms,
            )
            raw_pockets = list(raw_pockets) + remapped_cryptic

    if not raw_pockets:
        report_warnings.append("No candidate pockets detected on the provided receptor structure.")
        return PocketAnalysisReport(
            pdb_id=pdb_id_resolved,
            engine_used=engine_used,
            available_engines=available_engines,
            pockets=[],
            md_frames_analyzed=md_frames_analyzed,
            warnings=report_warnings,
            runtime_ms=round((time.perf_counter() - t0) * 1000.0, 2),
        )

    # 4. Compute 19 fpocket-equivalent descriptors across all candidate pockets
    descriptors: List[PocketDescriptor] = compute_pocket_descriptors(raw_pockets, atoms)

    # 5. Per-pocket M-CSA / UniProt / co-crystal / ASD2023 overlap & catalytic propensity
    pocket_ann_map: Dict[str, Dict[str, Any]] = {}
    asd_overlap_summary: Dict[str, Tuple[str, str]] = {}
    active_site_residues: Set[str] = set()
    active_site_center: Optional[Tuple[float, float, float]] = None
    best_active_hits = 0

    for p in raw_pockets:
        p_ann = annotate_pocket_overlap(p.residues, p.residue_names, annotations)
        pocket_ann_map[p.pocket_id] = p_ann
        if p_ann["asd_source"]:
            asd_overlap_summary[p.pocket_id] = (p_ann["asd_source"], p_ann["asd_site_name"])

        ortho_hits = len(p_ann["mcsa_overlap"]) * 3 + len(p_ann["uniprot_overlap"]) + len(p_ann["co_crystal_overlap"])
        if ortho_hits > best_active_hits:
            best_active_hits = ortho_hits
            active_site_center = p.center
            active_site_residues = set(p.residues)

    # If no pocket overlapped DB annotations, still map known M-CSA/UniProt resnums directly to receptor residues
    if not active_site_residues and (annotations.mcsa_catalytic_resnums or annotations.uniprot_binding_resnums):
        target_resnums = annotations.mcsa_catalytic_resnums | annotations.uniprot_binding_resnums
        active_site_residues = {a.residue_key for a in atoms if a.resseq in target_resnums}
        if active_site_residues:
            act_coords = np.array([[a.x, a.y, a.z] for a in atoms if a.residue_key in active_site_residues], dtype=np.float64)
            active_site_center = tuple(float(v) for v in act_coords.mean(axis=0))

    # 6. AlloPred C-alpha ENM perturbation + PASSer-style 19-descriptor allosteric scoring
    enm_metrics: Dict[str, Dict[str, float]] = {}
    if run_enm and active_site_residues:
        enm_metrics, enm_warnings = compute_allopred_enm(
            atoms=atoms,
            raw_pockets=raw_pockets,
            active_site_residues=active_site_residues,
            oligomeric_flag=annotations.oligomeric_cooperativity,
        )
        report_warnings.extend(enm_warnings)

    allosteric_map = score_allosteric_candidates(
        raw_pockets=raw_pockets,
        descriptors=descriptors,
        enm_metrics=enm_metrics,
        active_site_center=active_site_center,
        asd_overlaps=asd_overlap_summary,
    )

    # Identify top-quartile ENM-coupled pockets (for corroborating allosteric confidence)
    valid_e200 = [
        float(v["enm_coupling_e200"])
        for v in allosteric_map.values()
        if v.get("enm_coupling_e200") is not None and float(v["enm_coupling_e200"]) > 0.0
    ]
    e200_top_cutoff = float(np.percentile(valid_e200, 75)) if len(valid_e200) >= 3 else 0.0

    # 7. Match docked pose (or ref ligand / grid center) via PPc & MOc criteria
    pose_coords = parse_ligand_heavy_coords(docked_pdbqt, first_model_only=True)
    if len(pose_coords) == 0 and ref_ligand:
        pose_coords = parse_ligand_heavy_coords(ref_ligand, first_model_only=True)
    matched_pocket_id, overlap_stats, match_mode = match_ligand_to_pockets(
        raw_pockets=raw_pockets,
        ligand_coords=pose_coords,
        grid_box=ctx.grid_box,
    )

    # 8. Assemble PocketCandidate objects with full guardrails & classification
    has_any_db_annotation = bool(
        annotations.mcsa_catalytic_resnums or annotations.uniprot_binding_resnums or annotations.allosteric_sites
    )
    if not has_any_db_annotation:
        report_warnings.append(
            f"No M-CSA/UniProt/ASD2023 cache entry found for PDB '{pdb_id_resolved or 'unknown'}'. "
            "M-CSA covers ~30% of 4th-level EC enzymes and 0% of non-enzymatic targets—absence of an "
            "M-CSA hit never implies a pocket is non-orthosteric (wiki/active-site-classification-mcsa.md)."
        )

    candidates: List[PocketCandidate] = []
    cryptic_ids = {p.pocket_id for p in (md_summary.cryptic_pockets if md_summary else [])}

    for rank_idx, (p, desc) in enumerate(zip(raw_pockets, descriptors), start=1):
        res_count = len(p.residues)
        res_tier, tier_warnings = classify_residue_tier(res_count)
        vol_warnings = evaluate_volume_window(desc.volume_a3)
        drug_score, drug_sd, drug_src, ad_inlier, drug_warnings = score_pocket_druggability(desc, res_count)

        p_ann = pocket_ann_map[p.pocket_id]
        allo_info = allosteric_map.get(p.pocket_id, {})
        allo_score = float(allo_info.get("allosteric_score", 0.0))
        e200 = allo_info.get("enm_coupling_e200")
        eall = allo_info.get("enm_coupling_eall")
        asd_src = str(allo_info.get("asd_annotation_source", ""))

        md_occ: Optional[float] = None
        md_vmean: Optional[float] = None
        md_vmax: Optional[float] = None
        if md_summary is not None:
            m_entry = md_summary.static_pocket_metrics.get(p.pocket_id) or md_summary.cryptic_pocket_metrics.get(p.pocket_id)
            if m_entry:
                md_occ = float(m_entry["occupancy_frac"])
                md_vmean = float(m_entry["volume_mean_a3"])
                md_vmax = float(m_entry["volume_max_a3"])

        enm_top = bool(e200 is not None and e200 > 0.0 and e200 >= e200_top_cutoff)
        func_class, conf_badge, class_notes = assign_pocket_functional_class(
            residue_count=res_count,
            druggability_score=drug_score,
            ad_inlier=ad_inlier,
            mcsa_overlap=p_ann["mcsa_overlap"],
            uniprot_overlap=p_ann["uniprot_overlap"],
            co_crystal_overlap=p_ann["co_crystal_overlap"],
            catalytic_propensity_mean=p_ann["catalytic_propensity_mean"],
            allosteric_score=allo_score,
            asd_annotation_source=asd_src,
            enm_coupling_e200=e200,
            enm_is_top_coupled=enm_top,
            is_md_emergent_cryptic=(p.pocket_id in cryptic_ids),
            md_occupancy_frac=md_occ,
            md_volume_max_a3=md_vmax,
            static_volume_a3=desc.volume_a3,
            rank=rank_idx,
            has_any_db_annotation=has_any_db_annotation,
        )

        evidence_notes = list(class_notes)
        if p_ann["has_ched_triad"]:
            evidence_notes.append(
                f"Contains CHED metal-coordination motif ({p_ann['ched_count']} Cys/His/Glu/Asp residues)."
            )
        if p.pocket_id == matched_pocket_id:
            evidence_notes.append(f"Matched query ligand/docked pose via {match_mode} criterion.")
        if asd_src == "ASD2023_computational_AlloSite>0.6":
            evidence_notes.append(
                "Computational AlloSite/PASSer score > 0.6 (distinguished from experimentally confirmed ASD2023 sites)."
            )

        ppc_val, moc_lig, moc_pkt = overlap_stats.get(p.pocket_id, (None, 0.0, 0.0))

        # Store compact serializable alpha-sphere list (capped at 250 spheres for JSON compactness)
        step = max(1, len(p.sphere_coords) // 250) if len(p.sphere_coords) > 250 else 1
        compact_spheres = [
            {
                "x": round(float(c[0]), 3),
                "y": round(float(c[1]), 3),
                "z": round(float(c[2]), 3),
                "r": round(float(r), 3),
                "type": "APOL" if bool(ap) else "POL",
            }
            for c, r, ap in zip(p.sphere_coords[::step], p.sphere_radii[::step], p.sphere_is_apolar[::step])
        ]

        pocket_warnings = list(p.warnings) + tier_warnings + vol_warnings + drug_warnings

        candidates.append(
            PocketCandidate(
                pocket_id=p.pocket_id,
                rank=rank_idx,
                engine_used=p.engine_used,
                center=(round(p.center[0], 3), round(p.center[1], 3), round(p.center[2], 3)),
                residues=list(p.residues),
                residue_names=list(p.residue_names),
                residue_count=res_count,
                residue_tier=res_tier,
                descriptors=desc,
                druggability_score=drug_score,
                druggability_sd=drug_sd,
                druggability_source=drug_src,
                ad_inlier=ad_inlier,
                functional_class=func_class,
                confidence_badge=conf_badge,
                is_docked_pocket=(p.pocket_id == matched_pocket_id),
                ligand_overlap_ppc_a=ppc_val,
                ligand_overlap_moc_lig_frac=moc_lig,
                ligand_overlap_moc_pocket_frac=moc_pkt,
                mcsa_overlap=list(p_ann["mcsa_overlap"]),
                uniprot_overlap=list(p_ann["uniprot_overlap"]),
                co_crystal_overlap=list(p_ann["co_crystal_overlap"]),
                catalytic_propensity_mean=float(p_ann["catalytic_propensity_mean"]),
                allosteric_score=allo_score,
                enm_coupling_e200=e200,
                enm_coupling_eall=eall,
                asd_annotation_source=asd_src,
                md_occupancy_frac=md_occ,
                md_volume_mean_a3=md_vmean,
                md_volume_max_a3=md_vmax,
                md_frames_analyzed=md_frames_analyzed,
                alpha_spheres=compact_spheres,
                evidence_notes=evidence_notes,
                warnings=pocket_warnings,
            )
        )

    # Always include the Top-3 inspection guardrail note (wiki/fpocket-and-mdpocket.md & allosteric-site-prediction.md)
    report_warnings.append(
        "Top-3 inspection guardrail: Always inspect at least the Top-3 ranked cavities (rather than Rank 1 alone) "
        "to guard against apo conformational shifts and pocket-splitting boundary artifacts."
    )

    docked_pocket = next((c for c in candidates if c.is_docked_pocket), None)
    runtime_ms = round((time.perf_counter() - t0) * 1000.0, 2)

    return PocketAnalysisReport(
        pdb_id=pdb_id_resolved,
        engine_used=engine_used,
        available_engines=available_engines,
        pockets=candidates,
        docked_pocket_id=docked_pocket.pocket_id if docked_pocket else None,
        docked_pocket_class=docked_pocket.functional_class if docked_pocket else "Unassigned",
        docked_pocket_confidence=docked_pocket.confidence_badge if docked_pocket else "Low",
        docked_pocket_druggability=docked_pocket.druggability_score if docked_pocket else None,
        md_frames_analyzed=md_frames_analyzed,
        warnings=report_warnings,
        runtime_ms=runtime_ms,
    )
