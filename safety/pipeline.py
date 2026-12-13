"""End-to-end Tab 4 Pipeline Orchestrator for Bio-Impact Analyzer (Bio_V2).

Connects Tab 2 docking outputs and optional Tab 3 MD trajectories to all four
Tab 4 scientific modules (100% offline by default):
  1. Chemical structure curation (ChEMBL 3-stage pipeline, post-desalt InChIKey)
  2. Functional pocket classification (P2Rank/fpocket/PurePython-AlphaSphere,
     PockDrug residue-count guardrails, M-CSA/UniProt/ASD2023, AlloPred ENM,
     optional Tab 3 MD cryptic tracking)
  3. Tier-1 RDKit + Tier-2 offline TDC ADMET with Dual-Axis Applicability Domain
  4. Comprehensive multi-endpoint toxicity (hERG + ISE-map + >=30x free-Cmax,
     DILI + Rule-of-Two + liver AOPs, ICH M7 Ames consensus, Acute LD50/UN GHS,
     12-pathway Tox21 AOPs, ClinTox + PrOCTOR/SIDER 4, Safety44 SEA + Tier-1 DDI,
     and mechanistic nephro/neuro MIE screening)

Wiki Traceability:
- wiki/binding-site-detection.md
- wiki/fpocket-and-mdpocket.md
- wiki/p2rank-pocket-detection.md
- wiki/pocket-druggability.md
- wiki/active-site-classification-mcsa.md
- wiki/allosteric-site-prediction.md
- wiki/cryptic-and-allosteric-pockets.md
- wiki/chemical-structure-curation-rdkit.md
- wiki/qsar-modeling-and-oecd-principles.md
- wiki/applicability-domain-and-splitting.md
- wiki/molecular-ml-benchmarks-tdc-moleculenet.md
- wiki/admet-prediction-platforms.md
- wiki/herg-cardiotoxicity.md
- wiki/dili-hepatotoxicity.md
- wiki/mutagenicity-ames-and-toxicophores.md
- wiki/acute-toxicity-ld50-ghs-and-protox.md
- wiki/adverse-outcome-pathways-aop.md
- wiki/clinical-toxicity-clintox-and-sider.md
- wiki/drug-drug-interaction-prediction.md
- wiki/off-target-prediction-sea-and-safety44.md
- wiki/chemical-screening-artifacts.md
"""

from __future__ import annotations

import json
import logging
import time
from functools import lru_cache
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple, Union

from admet.predictor import ADMET_ENDPOINT_SPECS, predict_admet
from offtarget.sider_ddi import (
    enrich_clintox_with_sider,
    map_sider_adrs,
    predict_offtarget_and_ddi,
)
from pockets.classifier import classify_protein_pockets
from qsar.curation import curate_smiles
from safety.schemas import (
    ADMETReport,
    AMESReport,
    AOPTox21Report,
    AcuteToxicityReport,
    ClinToxReport,
    CuratedMolecule,
    DILIReport,
    HERGReport,
    OffTargetReport,
    PocketAnalysisReport,
    Tab4InputContext,
    Tab4Report,
)
from toxicity.acute_aop_clinical import (
    predict_acute_toxicity,
    predict_aop_tox21,
    predict_clintox,
    screen_nephro_neuro_mechanistic,
)
from toxicity.ames import predict_ames
from toxicity.dili import predict_dili
from toxicity.herg import predict_herg

logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Paths & Expected Model Artifact Registry
# ---------------------------------------------------------------------------

REPO_ROOT: Path = Path(__file__).resolve().parent.parent
DEFAULT_MODELS_DIR: Path = REPO_ROOT / "models" / "tab4"
DEFAULT_DOCKING_RUNS_DIR: Path = REPO_ROOT / "docking_runs"
DEFAULT_MD_RUNS_DIR: Path = REPO_ROOT / "md_runs"

ADMET_ARTIFACT_FILENAMES: Tuple[str, ...] = tuple(
    spec["filename"] for spec in ADMET_ENDPOINT_SPECS
)
TOXICITY_ARTIFACT_FILENAMES: Tuple[str, ...] = (
    "herg.joblib",
    "dili.joblib",
    "ames.joblib",
    "ld50_zhu.joblib",
    "tox21.joblib",
    "clintox.joblib",
)
OFFTARGET_ARTIFACT_FILENAMES: Tuple[str, ...] = (
    "safety44_reference.joblib",
    "sider4_index.joblib",
)

EXPECTED_ARTIFACT_GROUPS: Dict[str, Tuple[str, ...]] = {
    "admet": ADMET_ARTIFACT_FILENAMES,
    "toxicity": TOXICITY_ARTIFACT_FILENAMES,
    "offtarget": OFFTARGET_ARTIFACT_FILENAMES,
}


# ---------------------------------------------------------------------------
# Model Manifest & Artifact Health Checks
# ---------------------------------------------------------------------------


@lru_cache(maxsize=16)
def _read_manifest_json_cached(path_str: str, mtime_ns: int) -> Dict[str, Any]:
    """Load and cache training_manifest.json keyed on resolved path and mtime."""
    _ = mtime_ns
    raw = Path(path_str).read_text(encoding="utf-8")
    data = json.loads(raw)
    return data if isinstance(data, dict) else {}


def load_training_manifest(
    models_dir: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Load ``training_manifest.json`` from ``models/tab4`` (cached, graceful {} fallback)."""
    root = Path(models_dir) if models_dir is not None else DEFAULT_MODELS_DIR
    manifest_path = root / "training_manifest.json"
    if not manifest_path.is_file():
        return {}
    try:
        resolved = str(manifest_path.resolve())
        mtime_ns = manifest_path.stat().st_mtime_ns
        return dict(_read_manifest_json_cached(resolved, mtime_ns))
    except Exception as exc:
        logger.warning("Failed to load training manifest at %s: %s", manifest_path, exc)
        return {}


def check_model_artifacts_status(
    models_dir: Optional[Union[str, Path]] = None,
) -> Dict[str, Any]:
    """Check presence of all 19 Tab 4 offline ``.joblib`` model artifacts.

    Checks 11 ADMET + 6 Toxicity + 2 Off-Target artifacts under ``models_dir``
    (defaults to ``DEFAULT_MODELS_DIR``).
    """
    root = Path(models_dir) if models_dir is not None else DEFAULT_MODELS_DIR
    available: List[str] = []
    missing: List[str] = []
    by_group: Dict[str, Dict[str, List[str]]] = {}

    for group, filenames in EXPECTED_ARTIFACT_GROUPS.items():
        grp_avail: List[str] = []
        grp_miss: List[str] = []
        for fname in filenames:
            rel = f"{group}/{fname}"
            if (root / group / fname).is_file():
                available.append(rel)
                grp_avail.append(rel)
            else:
                missing.append(rel)
                grp_miss.append(rel)
        by_group[group] = {"available": grp_avail, "missing": grp_miss}

    return {
        "available": available,
        "missing": missing,
        "all_present": len(missing) == 0,
        "models_dir": str(root),
        "available_count": len(available),
        "missing_count": len(missing),
        "total_expected": len(available) + len(missing),
        "by_group": by_group,
        "manifest_present": (root / "training_manifest.json").is_file(),
    }


def _resolve_model_subdirs(
    models_dir: Optional[Union[str, Path]],
) -> Tuple[Path, Path, Path]:
    """Resolve (admet_dir, toxicity_dir, offtarget_dir) from a root models_dir."""
    root = Path(models_dir) if models_dir is not None else DEFAULT_MODELS_DIR
    admet_dir = root / "admet"
    tox_dir = root / "toxicity"
    off_dir = root / "offtarget"

    # Support flat-directory overrides only if a matching artifact directly lives in root
    if not admet_dir.is_dir() and any((root / f).is_file() for f in ADMET_ARTIFACT_FILENAMES):
        admet_dir = root
    if not tox_dir.is_dir() and any((root / f).is_file() for f in TOXICITY_ARTIFACT_FILENAMES):
        tox_dir = root
    if not off_dir.is_dir() and any((root / f).is_file() for f in OFFTARGET_ARTIFACT_FILENAMES):
        off_dir = root

    return admet_dir, tox_dir, off_dir


# ---------------------------------------------------------------------------
# Saved Docking & MD Run Scanners (Tab 2 & Tab 3 Handoff)
# ---------------------------------------------------------------------------


def scan_saved_docking_runs(
    docking_runs_dir: Optional[Union[str, Path]] = None,
) -> List[Dict[str, Any]]:
    """Scan ``docking_runs/*/manifest.json``, sorted newest first."""
    base = Path(docking_runs_dir) if docking_runs_dir is not None else DEFAULT_DOCKING_RUNS_DIR
    if not base.is_dir():
        return []

    records: List[Tuple[Tuple[str, float, str], Dict[str, Any]]] = []
    for run_dir in base.iterdir():
        if not run_dir.is_dir() or run_dir.name.startswith("."):
            continue
        manifest_path = run_dir / "manifest.json"
        if not manifest_path.is_file():
            continue
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            if not isinstance(manifest, dict):
                continue
        except (OSError, json.JSONDecodeError):
            continue

        target = manifest.get("target") or {}
        ligand = manifest.get("ligand") or {}
        results = manifest.get("results") or {}

        run_id = str(manifest.get("run_id") or run_dir.name)
        pdb_id = str(target.get("pdb_id") or "")
        ligand_name = str(ligand.get("ligand_name") or ligand.get("name") or "")
        smiles = str(ligand.get("smiles") or ligand.get("prepared_smiles") or "")
        top_score = results.get("top_score")
        status = str(manifest.get("status") or results.get("validation_status") or "")
        created_at = str(
            manifest.get("created_at_utc") or target.get("created_at_utc") or ""
        )

        try:
            mtime = manifest_path.stat().st_mtime
        except OSError:
            mtime = 0.0

        records.append(
            (
                (created_at, mtime, run_dir.name),
                {
                    "run_id": run_id,
                    "dir": str(run_dir),
                    "pdb_id": pdb_id,
                    "ligand_name": ligand_name,
                    "smiles": smiles,
                    "top_score": top_score,
                    "status": status,
                    "created_at_utc": created_at,
                },
            )
        )

    records.sort(key=lambda item: item[0], reverse=True)
    return [entry for _, entry in records]


def scan_saved_md_runs(
    md_runs_dir: Optional[Union[str, Path]] = None,
) -> List[Dict[str, Any]]:
    """Scan ``md_runs/*/md_manifest.json``, sorted newest first."""
    base = Path(md_runs_dir) if md_runs_dir is not None else DEFAULT_MD_RUNS_DIR
    if not base.is_dir():
        return []

    records: List[Tuple[Tuple[int, str, float, str], Dict[str, Any]]] = []
    for run_dir in base.iterdir():
        if not run_dir.is_dir() or run_dir.name.startswith("."):
            continue
        manifest_path = run_dir / "md_manifest.json"
        if not manifest_path.is_file():
            continue
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            if not isinstance(manifest, dict):
                continue
        except (OSError, json.JSONDecodeError):
            continue

        params = manifest.get("parameters") or {}
        topology = manifest.get("topology") or {}
        run_id = str(manifest.get("run_id") or run_dir.name)
        status = str(manifest.get("status") or "")
        duration_ns = params.get("production_duration_ns")
        if duration_ns is None:
            duration_ns = manifest.get("production_duration_ns")
        ligand_resname = str(topology.get("ligand_resname") or "")

        traj_path = run_dir / "trajectory_pbc_fit.pdb"
        trajectory_pdb: Optional[str] = str(traj_path) if traj_path.is_file() else None
        if trajectory_pdb is None:
            for cand in sorted(run_dir.glob("trajectory*.pdb")):
                if cand.is_file():
                    trajectory_pdb = str(cand)
                    break

        created_at = str(manifest.get("created_at_utc") or "")
        try:
            mtime = manifest_path.stat().st_mtime
        except OSError:
            mtime = 0.0

        # Keep newest runs first; completed runs with trajectory naturally surface clearly
        records.append(
            (
                (1 if status == "completed" else 0, created_at, mtime, run_dir.name),
                {
                    "run_id": run_id,
                    "dir": str(run_dir),
                    "status": status,
                    "duration_ns": duration_ns,
                    "trajectory_pdb": trajectory_pdb,
                    "ligand_resname": ligand_resname,
                },
            )
        )

    records.sort(key=lambda item: item[0], reverse=True)
    return [entry for _, entry in records]


# ---------------------------------------------------------------------------
# Context Builders (From Disk Docking Run & From Active Streamlit Session)
# ---------------------------------------------------------------------------


def _normalize_grid_box(grid_raw: Any) -> Optional[Dict[str, float]]:
    """Convert manifest dict or docking.models.GridBox into canonical center_x/size_x dict."""
    if grid_raw is None:
        return None
    if isinstance(grid_raw, Mapping):
        if "center_x" in grid_raw and "size_x" in grid_raw:
            return {
                "center_x": float(grid_raw["center_x"]),
                "center_y": float(grid_raw["center_y"]),
                "center_z": float(grid_raw["center_z"]),
                "size_x": float(grid_raw["size_x"]),
                "size_y": float(grid_raw["size_y"]),
                "size_z": float(grid_raw["size_z"]),
            }
        center = grid_raw.get("center")
        size = grid_raw.get("size")
        if (
            isinstance(center, (list, tuple))
            and len(center) == 3
            and isinstance(size, (list, tuple))
            and len(size) == 3
        ):
            return {
                "center_x": float(center[0]),
                "center_y": float(center[1]),
                "center_z": float(center[2]),
                "size_x": float(size[0]),
                "size_y": float(size[1]),
                "size_z": float(size[2]),
            }
        return None

    if all(
        hasattr(grid_raw, attr)
        for attr in ("center_x", "center_y", "center_z", "size_x", "size_y", "size_z")
    ):
        return {
            "center_x": float(getattr(grid_raw, "center_x")),
            "center_y": float(getattr(grid_raw, "center_y")),
            "center_z": float(getattr(grid_raw, "center_z")),
            "size_x": float(getattr(grid_raw, "size_x")),
            "size_y": float(getattr(grid_raw, "size_y")),
            "size_z": float(getattr(grid_raw, "size_z")),
        }
    return None


def _split_pdbqt_models(pdbqt_text: str) -> List[Tuple[Optional[float], str]]:
    """Split a multi-model Vina PDBQT file into (score, model_block) tuples."""
    if not pdbqt_text or not pdbqt_text.strip():
        return []
    parts = pdbqt_text.split("MODEL ")
    if len(parts) <= 1:
        return [(None, pdbqt_text)]

    models: List[Tuple[Optional[float], str]] = []
    for chunk in parts[1:]:
        score: Optional[float] = None
        for line in chunk.splitlines():
            if "REMARK VINA RESULT:" in line:
                toks = line.split()
                if len(toks) >= 4:
                    try:
                        score = float(toks[3])
                    except ValueError:
                        score = None
                break
        models.append((score, "MODEL " + chunk))
    return models


def _extract_best_pose_pdbqt(
    run_path: Path,
    manifest: Optional[Dict[str, Any]] = None,
) -> str:
    """Extract the best docked pose PDBQT block from a docking run directory."""
    # 1. Prefer manifest-recorded validated pose or top-1 scored pose if file exists
    if isinstance(manifest, dict):
        redocking = (manifest.get("results") or {}).get("redocking") or {}
        for pose_key in ("validated_pose", "top1_scored_pose"):
            pinfo = redocking.get(pose_key) or {}
            out_file = pinfo.get("output_file")
            rank = pinfo.get("rank")
            if out_file:
                cand_path = run_path / str(out_file)
                if cand_path.is_file():
                    models = _split_pdbqt_models(
                        cand_path.read_text(encoding="utf-8", errors="ignore")
                    )
                    if models:
                        if isinstance(rank, int) and 1 <= rank <= len(models):
                            return models[rank - 1][1]
                        return models[0][1]

    # 2. Scan all out_seed_*.pdbqt or *_out.pdbqt files and pick the lowest Vina score
    pose_files = sorted(run_path.glob("out_seed_*.pdbqt"))
    if not pose_files:
        pose_files = sorted(run_path.glob("*_out.pdbqt"))

    best_score: Optional[float] = None
    best_block: str = ""
    for pf in pose_files:
        try:
            text = pf.read_text(encoding="utf-8", errors="ignore")
        except OSError:
            continue
        models = _split_pdbqt_models(text)
        for score, block in models:
            if not best_block:
                best_block = block
                best_score = score
            elif score is not None and (best_score is None or score < best_score):
                best_score = score
                best_block = block

    return best_block


def _resolve_md_trajectory(md_run_dir: Optional[Union[str, Path]]) -> Tuple[Optional[str], Optional[str]]:
    """Resolve normalized md_run_dir and trajectory_pbc_fit.pdb path when present."""
    if not md_run_dir:
        return None, None
    md_path = Path(md_run_dir)
    if not md_path.exists():
        return str(md_path), None
    if md_path.is_file():
        return str(md_path.parent), str(md_path)
    traj = md_path / "trajectory_pbc_fit.pdb"
    if traj.is_file():
        return str(md_path), str(traj)
    for cand in sorted(md_path.glob("trajectory*.pdb")):
        if cand.is_file():
            return str(md_path), str(cand)
    return str(md_path), None


def build_context_from_docking_run(
    run_dir: Union[str, Path],
    md_run_dir: Optional[Union[str, Path]] = None,
    daily_dose_mg: Optional[float] = None,
    free_cmax_uM: Optional[float] = None,
    is_covalent_intended: bool = False,
) -> Tab4InputContext:
    """Build a ``Tab4InputContext`` from a saved Tab 2 docking run directory."""
    run_path = Path(run_dir)
    if not run_path.is_dir():
        raise FileNotFoundError(f"Docking run directory not found: {run_path}")

    manifest: Dict[str, Any] = {}
    manifest_file = run_path / "manifest.json"
    if manifest_file.is_file():
        try:
            loaded = json.loads(manifest_file.read_text(encoding="utf-8"))
            if isinstance(loaded, dict):
                manifest = loaded
        except (OSError, json.JSONDecodeError) as exc:
            logger.warning("Failed to parse docking manifest %s: %s", manifest_file, exc)

    target = manifest.get("target") or {}
    binding_site = manifest.get("binding_site") or {}
    ligand = manifest.get("ligand") or {}

    pdb_id = str(target.get("pdb_id") or "")
    chain_id = binding_site.get("chain_id")
    if isinstance(chain_id, str):
        chain_id = chain_id.strip() or None
    else:
        chain_id = None

    ligand_name = str(ligand.get("ligand_name") or ligand.get("name") or "")
    raw_smiles = str(ligand.get("smiles") or ligand.get("prepared_smiles") or "")
    grid_box = _normalize_grid_box(manifest.get("grid"))

    # Receptor PDB (prefer receptor_clean.pdb, fallback receptor_source.pdb or any non-ligand PDB)
    receptor_path: Optional[str] = None
    receptor_text: str = ""
    for fname in ("receptor_clean.pdb", "receptor_source.pdb"):
        cand = run_path / fname
        if cand.is_file():
            receptor_path = str(cand)
            receptor_text = cand.read_text(encoding="utf-8", errors="ignore")
            break
    if not receptor_text:
        for cand in sorted(run_path.glob("*.pdb")):
            if cand.name.lower() == "reference_ligand.pdb":
                continue
            receptor_path = str(cand)
            receptor_text = cand.read_text(encoding="utf-8", errors="ignore")
            break

    ref_ligand_pdb = ""
    ref_path = run_path / "reference_ligand.pdb"
    if ref_path.is_file():
        ref_ligand_pdb = ref_path.read_text(encoding="utf-8", errors="ignore")

    docked_pose_pdbqt = _extract_best_pose_pdbqt(run_path, manifest=manifest)
    resolved_md_dir, traj_path = _resolve_md_trajectory(md_run_dir)

    return Tab4InputContext(
        pdb_id=pdb_id,
        receptor_pdb_text=receptor_text,
        receptor_pdb_path=receptor_path,
        chain_id=chain_id,
        docked_pose_pdbqt=docked_pose_pdbqt,
        ref_ligand_pdb=ref_ligand_pdb,
        grid_box=grid_box,
        ligand_name=ligand_name,
        raw_smiles=raw_smiles,
        docking_run_dir=str(run_path),
        md_run_dir=resolved_md_dir,
        md_trajectory_pdb_path=traj_path,
        daily_dose_mg=daily_dose_mg,
        free_cmax_uM=free_cmax_uM,
        is_covalent_intended=bool(is_covalent_intended),
    )


def _extract_best_pose_from_session_poses(poses: Sequence[Any]) -> str:
    """Extract lowest-scoring pose PDBQT block from session_state['current_docking_result']['poses']."""
    best_score: Optional[float] = None
    best_block = ""
    for pose in poses:
        if isinstance(pose, Mapping):
            block = str(pose.get("pdbqt_block") or "")
            score = pose.get("score")
        else:
            block = str(getattr(pose, "pdbqt_block", "") or "")
            score = getattr(pose, "score", None)
        if not block:
            continue
        score_f: Optional[float] = None
        if score is not None:
            try:
                score_f = float(score)
            except (TypeError, ValueError):
                score_f = None
        if not best_block or (
            score_f is not None and (best_score is None or score_f < best_score)
        ):
            best_block = block
            best_score = score_f
    return best_block


def build_context_from_session(
    session_state: Mapping[str, Any],
    md_run_dir: Optional[Union[str, Path]] = None,
    daily_dose_mg: Optional[float] = None,
    free_cmax_uM: Optional[float] = None,
    is_covalent_intended: bool = False,
) -> Optional[Tab4InputContext]:
    """Build ``Tab4InputContext`` from Streamlit ``session_state`` (Tab 2 + optional Tab 3)."""
    if not session_state:
        return None
    dock_res = session_state.get("current_docking_result")
    if not isinstance(dock_res, Mapping) or not dock_res:
        return None

    # Auto-detect active Tab 3 MD run if md_run_dir not explicitly overridden
    effective_md_dir = md_run_dir
    if effective_md_dir is None:
        md_res = session_state.get("current_md_result")
        if isinstance(md_res, Mapping) and md_res.get("run_dir"):
            effective_md_dir = md_res.get("run_dir")

    # Start from disk docking run if available, then overlay in-memory session fields
    run_dir_val = dock_res.get("run_dir")
    base_ctx: Optional[Tab4InputContext] = None
    if run_dir_val and Path(run_dir_val).is_dir():
        try:
            base_ctx = build_context_from_docking_run(
                run_dir_val,
                md_run_dir=effective_md_dir,
                daily_dose_mg=daily_dose_mg,
                free_cmax_uM=free_cmax_uM,
                is_covalent_intended=is_covalent_intended,
            )
        except Exception as exc:
            logger.warning("Failed to hydrate context from run_dir %s: %s", run_dir_val, exc)

    pdb_id = str(
        dock_res.get("target_id")
        or dock_res.get("pdb_id")
        or (base_ctx.pdb_id if base_ctx else "")
        or ""
    )
    ligand_name = str(
        dock_res.get("ligand_name")
        or (base_ctx.ligand_name if base_ctx else "")
        or ""
    )
    raw_smiles = str(
        dock_res.get("smiles")
        or dock_res.get("ligand_smiles")
        or session_state.get("dock_lig_smiles_val")
        or (base_ctx.raw_smiles if base_ctx else "")
        or ""
    ).strip()

    receptor_text = base_ctx.receptor_pdb_text if base_ctx else ""
    receptor_path = base_ctx.receptor_pdb_path if base_ctx else None
    clean_pdb = dock_res.get("clean_pdb")
    if clean_pdb is not None:
        if isinstance(clean_pdb, Path) or (
            isinstance(clean_pdb, str) and "\n" not in clean_pdb and Path(clean_pdb).is_file()
        ):
            p = Path(clean_pdb)
            if p.is_file():
                receptor_path = str(p)
                receptor_text = p.read_text(encoding="utf-8", errors="ignore")
        elif isinstance(clean_pdb, str) and clean_pdb.strip():
            receptor_text = clean_pdb

    docked_pose = ""
    poses = dock_res.get("poses")
    if isinstance(poses, Sequence) and not isinstance(poses, (str, bytes)):
        docked_pose = _extract_best_pose_from_session_poses(poses)
    if not docked_pose and base_ctx:
        docked_pose = base_ctx.docked_pose_pdbqt

    ref_ligand_pdb = str(
        dock_res.get("ref_ligand_pdb")
        or (base_ctx.ref_ligand_pdb if base_ctx else "")
        or ""
    )
    grid_box = _normalize_grid_box(dock_res.get("grid")) or (
        base_ctx.grid_box if base_ctx else None
    )

    resolved_md_dir, traj_path = _resolve_md_trajectory(effective_md_dir)

    return Tab4InputContext(
        pdb_id=pdb_id,
        receptor_pdb_text=receptor_text,
        receptor_pdb_path=receptor_path,
        chain_id=base_ctx.chain_id if base_ctx else None,
        docked_pose_pdbqt=docked_pose,
        ref_ligand_pdb=ref_ligand_pdb,
        grid_box=grid_box,
        ligand_name=ligand_name,
        raw_smiles=raw_smiles,
        docking_run_dir=str(run_dir_val) if run_dir_val else None,
        md_run_dir=resolved_md_dir,
        md_trajectory_pdb_path=traj_path,
        daily_dose_mg=daily_dose_mg,
        free_cmax_uM=free_cmax_uM,
        is_covalent_intended=bool(is_covalent_intended),
    )


# ---------------------------------------------------------------------------
# Mechanistic Nephro/Neuro Export Helper & Executive Synthesis
# ---------------------------------------------------------------------------


def get_nephro_neuro_screen(
    curated: Union[CuratedMolecule, str],
    admet_report: Optional[ADMETReport] = None,
    aop_report: Optional[AOPTox21Report] = None,
) -> Dict[str, Any]:
    """Run transparent rule/MIE-level nephrotoxicity and neurotoxicity screen."""
    return screen_nephro_neuro_mechanistic(
        curated,
        admet_report=admet_report,
        aop_report=aop_report,
    )


def _dedupe_strings(items: Sequence[str]) -> List[str]:
    seen: set[str] = set()
    out: List[str] = []
    for item in items:
        s = str(item).strip()
        if s and s not in seen:
            seen.add(s)
            out.append(s)
    return out


def _synthesize_overall_safety_tier(
    curated: Optional[CuratedMolecule],
    admet_report: Optional[ADMETReport],
    herg_report: Optional[HERGReport],
    dili_report: Optional[DILIReport],
    ames_report: Optional[AMESReport],
    acute_report: Optional[AcuteToxicityReport],
    aop_report: Optional[AOPTox21Report],
    clintox_report: Optional[ClinToxReport],
    off_target_report: Optional[OffTargetReport],
    nephro_neuro: Optional[Dict[str, Any]],
) -> str:
    """Synthesize overall safety triage tier across all Tab 4 toxicity/safety modules."""
    if curated is None or not curated.is_valid:
        return "Insufficient Data"

    core_risks: List[str] = []
    for rep in (herg_report, dili_report, ames_report, acute_report, aop_report, clintox_report):
        if rep is not None:
            core_risks.append(str(getattr(rep, "risk_level", "Unknown") or "Unknown"))

    known_core = [r for r in core_risks if r in {"Low", "Moderate", "High"}]

    high_flags = 0
    moderate_flags = 0

    if herg_report is not None:
        if herg_report.risk_level == "High" or herg_report.safety_margin_adequate is False:
            high_flags += 1
        elif herg_report.risk_level == "Moderate":
            moderate_flags += 1

    if dili_report is not None:
        if dili_report.risk_level == "High" or dili_report.rule_of_two_triggered is True:
            high_flags += 1
        elif dili_report.risk_level == "Moderate":
            moderate_flags += 1

    if ames_report is not None:
        if ames_report.risk_level == "High":
            high_flags += 1
        elif ames_report.risk_level == "Moderate":
            moderate_flags += 1

    if acute_report is not None:
        if acute_report.risk_level == "High" or acute_report.who_highly_toxic_flag:
            high_flags += 1
        elif acute_report.risk_level == "Moderate":
            moderate_flags += 1

    if aop_report is not None:
        if aop_report.risk_level == "High":
            high_flags += 1
        elif aop_report.risk_level == "Moderate":
            moderate_flags += 1

    if clintox_report is not None:
        if clintox_report.risk_level == "High":
            high_flags += 1
        elif clintox_report.risk_level == "Moderate":
            moderate_flags += 1

    if off_target_report is not None:
        if off_target_report.promiscuity_tier == "Promiscuous":
            high_flags += 1
        elif off_target_report.promiscuity_tier == "Medium":
            moderate_flags += 1
        if any(c.get("severity") == "High" for c in (off_target_report.pd_ddi_collisions or [])):
            high_flags += 1
        elif off_target_report.pd_ddi_collisions or off_target_report.cyp_ddi_alerts:
            moderate_flags += 1

    if admet_report is not None:
        if admet_report.pains_alerts or (admet_report.aggregator_risk or {}).get("risk_level") == "High":
            moderate_flags += 1
        if admet_report.ad_summary is not None and admet_report.ad_summary.ad_status == "Out-of-Domain":
            moderate_flags += 1

    if isinstance(nephro_neuro, dict):
        neph_r = (nephro_neuro.get("nephrotoxicity") or {}).get("risk_level")
        neur_r = (nephro_neuro.get("neurotoxicity") or {}).get("risk_level")
        if neph_r == "High" or neur_r == "High":
            moderate_flags += 1

    if not known_core and high_flags == 0 and moderate_flags == 0:
        return "Insufficient Data"
    if high_flags >= 1:
        return "High Risk / Alert"
    if moderate_flags >= 1:
        return "Moderate Caution"
    return "Favorable"


def _build_executive_summary(
    ctx: Tab4InputContext,
    curated: Optional[CuratedMolecule],
    pocket_report: Optional[PocketAnalysisReport],
    admet_report: Optional[ADMETReport],
    herg_report: Optional[HERGReport],
    dili_report: Optional[DILIReport],
    ames_report: Optional[AMESReport],
    acute_report: Optional[AcuteToxicityReport],
    aop_report: Optional[AOPTox21Report],
    clintox_report: Optional[ClinToxReport],
    off_target_report: Optional[OffTargetReport],
    nephro_neuro: Optional[Dict[str, Any]],
    overall_safety_tier: str,
) -> List[str]:
    """Generate decision-oriented executive bullets answering pocket mechanism & safety."""
    bullets: List[str] = []
    lig_label = ctx.ligand_name or "Query ligand"
    target_label = (pocket_report.pdb_id if pocket_report else "") or ctx.pdb_id or "target receptor"

    # 1. Pocket Mechanism & Functional Binding Interpretation
    if pocket_report is not None and pocket_report.pockets:
        docked = next((p for p in pocket_report.pockets if p.is_docked_pocket), None)
        if docked is not None:
            mech_map = {
                "Orthosteric (Active Site)": "supports competitive active-site inhibition/modulation",
                "Allosteric (Regulatory Site)": "indicates putative distal allosteric modulation",
                "Cryptic (MD-Induced)": "engages a conformationally gated MD-induced cryptic pocket",
                "Inert / Low-Druggability Cavity": "maps to a low-druggability or inert surface cavity (unlikely to drive productive inhibition)",
            }
            mech_phrase = mech_map.get(docked.functional_class, "requires manual structural inspection")
            bullets.append(
                f"Pocket Mechanism ({target_label}): {lig_label} binds {docked.pocket_id} — "
                f"{docked.functional_class} ({docked.confidence_badge} confidence; "
                f"{docked.residue_count} residues, PockDrug tier {docked.residue_tier}, "
                f"druggability={docked.druggability_score:.2f} via {pocket_report.engine_used}), "
                f"which {mech_phrase}."
            )
        else:
            top_p = pocket_report.pockets[0]
            bullets.append(
                f"Pocket Mechanism ({target_label}): Detected {len(pocket_report.pockets)} cavities "
                f"({pocket_report.engine_used}); top cavity {top_p.pocket_id} is "
                f"{top_p.functional_class} (druggability={top_p.druggability_score:.2f}), "
                "but no docked pose/grid overlapped a detected pocket."
            )
    elif ctx.receptor_pdb_text or ctx.receptor_pdb_path:
        bullets.append(
            f"Pocket Mechanism ({target_label}): Pocket classification was skipped or returned no cavities."
        )

    # 2. Curation, Tier-1 Drug-Likeness & Dual-Axis AD
    if curated is not None and curated.is_valid:
        ad_txt = "AD unavailable (offline models missing)"
        if admet_report is not None and admet_report.ad_summary is not None:
            ad_s = admet_report.ad_summary
            ad_txt = f"Dual-Axis AD = {ad_s.ad_status} (min maxTC={ad_s.max_tanimoto:.2f})"
        egg_region = (
            (admet_report.boiled_egg or {}).get("region", "Unknown")
            if admet_report is not None
            else "Unknown"
        )
        lip_ok = (
            ((admet_report.drug_likeness or {}).get("lipinski") or {}).get("passed")
            if admet_report is not None
            else None
        )
        lip_txt = "Lipinski Pass" if lip_ok is True else ("Lipinski Fail" if lip_ok is False else "Lipinski N/A")
        salt_txt = "salts stripped" if curated.salts_stripped else "parent unchanged"
        bullets.append(
            f"Curation & ADMET ({lig_label}): Standardized InChIKey {curated.inchikey} ({salt_txt}); "
            f"{lip_txt}, BOILED-Egg={egg_region}, {ad_txt}."
        )
    elif curated is not None:
        bullets.append(
            f"Curation ({lig_label}): Structure invalid or excluded "
            f"({curated.exclude_reason or 'failed ChEMBL curation'}); QSAR/ADMET/Toxicity models skipped."
        )

    # 3. Multi-Endpoint Toxicity Triage
    tox_parts: List[str] = []
    if herg_report is not None:
        h_p = f"p={herg_report.probability:.2f}" if herg_report.probability is not None else "model N/A"
        ise_s = (
            f"ISE({herg_report.ise_adl_level},{herg_report.ise_cl_level})"
            if herg_report.ise_adl_level is not None
            else ""
        )
        margin_s = (
            f", {herg_report.safety_margin_fold:.1f}x free-Cmax"
            if herg_report.safety_margin_fold is not None
            else ""
        )
        tox_parts.append(f"hERG={herg_report.risk_level} ({h_p}{', ' + ise_s if ise_s else ''}{margin_s})")
    if dili_report is not None:
        d_p = f"p={dili_report.probability:.2f}" if dili_report.probability is not None else "model N/A"
        ro2_s = (
            ", RO2 triggered"
            if dili_report.rule_of_two_triggered is True
            else (", RO2 clear" if dili_report.rule_of_two_triggered is False else "")
        )
        tox_parts.append(f"DILI={dili_report.risk_level} ({d_p}{ro2_s})")
    if ames_report is not None:
        tox_parts.append(f"AMES={ames_report.ich_m7_consensus}")
    if acute_report is not None and acute_report.predicted_ld50_mg_kg is not None:
        tox_parts.append(
            f"Acute LD50={acute_report.predicted_ld50_mg_kg:.0f} mg/kg (GHS Class {acute_report.ghs_class})"
        )
    if aop_report is not None:
        tox_parts.append(
            f"Tox21 active={aop_report.active_nr_count}/7 NR, {aop_report.active_sr_count}/5 SR"
        )
    if clintox_report is not None and clintox_report.clintox_probability is not None:
        tox_parts.append(f"ClinTox={clintox_report.risk_level} (p={clintox_report.clintox_probability:.2f})")
    if tox_parts:
        bullets.append("Toxicity Triage: " + "; ".join(tox_parts) + ".")

    # 4. Off-Target Safety44 & Tier-1 DDI
    if off_target_report is not None:
        top_hit_txt = "no high/medium-confidence hits"
        if off_target_report.safety44_hits:
            h0 = off_target_report.safety44_hits[0]
            lc_tag = " [Low-Conf <0.33]" if h0.low_confidence_flag else ""
            top_hit_txt = f"top={h0.gene_symbol} (votes={h0.sea_votes}/{h0.sea_total_fps}, maxTC={h0.max_tc_morgan2:.2f}{lc_tag})"
        bullets.append(
            f"Off-Target & DDI: Safety44 Promiscuity={off_target_report.promiscuity_index_pct:.1f}% "
            f"({off_target_report.promiscuity_tier}; {top_hit_txt}); "
            f"Tier-1 DDI alerts: {len(off_target_report.cyp_ddi_alerts)} PK CYP, "
            f"{len(off_target_report.pd_ddi_collisions)} PD Safety44."
        )

    # 5. Mechanistic Nephro / Neuro Screen
    if isinstance(nephro_neuro, dict):
        neph = nephro_neuro.get("nephrotoxicity") or {}
        neur = nephro_neuro.get("neurotoxicity") or {}
        bullets.append(
            f"Nephro/Neuro ({nephro_neuro.get('evidence_level', 'Mechanistic / MIE Rule-Based Screen (not apical in vivo proof)')}): "
            f"Nephrotoxicity={neph.get('risk_level', 'Unknown')} ({neph.get('alert_count', 0)} alert(s)); "
            f"Neurotoxicity={neur.get('risk_level', 'Unknown')} "
            f"(BBB-permeant={neur.get('bbb_permeant')}, {neur.get('alert_count', 0)} alert(s))."
        )

    # 6. Overall Decision Synthesis
    tier_guidance = {
        "Favorable": "No major computational toxicity or off-target red flags; proceed to experimental validation and dose-response confirmation.",
        "Moderate Caution": "One or more moderate liabilities or out-of-domain flags detected; prioritize targeted counter-screens (hERG/CYP/AOP) during lead optimization.",
        "High Risk / Alert": "One or more high-risk safety liabilities flagged; experimental mitigation and structural redesign are strongly advised prior to advancement.",
        "Insufficient Data": "Incomplete ligand structure or missing offline model artifacts prevent full safety triage; inspect Tier-1 rules and train/provide missing inputs.",
    }
    bullets.append(
        f"Overall Safety Tier: {overall_safety_tier} — {tier_guidance.get(overall_safety_tier, '')}"
    )

    return bullets


# ---------------------------------------------------------------------------
# Main End-to-End Orchestrator
# ---------------------------------------------------------------------------


def run_tab4_analysis(
    ctx: Tab4InputContext,
    models_dir: Optional[Union[str, Path]] = None,
    enable_online_annotation: bool = False,
    run_enm: bool = True,
    run_pockets: bool = True,
) -> Tab4Report:
    """Execute the complete offline Tab 4 functional pocket, QSAR/ADMET, toxicity & off-target suite.

    Parameters
    ----------
    ctx : Tab4InputContext
        Combined receptor, docked pose, ligand SMILES, and optional translational/MD context.
    models_dir : str | Path, optional
        Root Tab 4 models directory (defaults to ``models/tab4``; automatically resolves
        ``admet/``, ``toxicity/``, and ``offtarget/`` subdirectories).
    enable_online_annotation : bool
        If False (default), pocket annotation uses offline curated cache only.
    run_enm : bool
        Whether to run AlloPred C-alpha Elastic Network Model coupling during pocket analysis.
    run_pockets : bool
        Whether to execute Module A functional pocket classification when receptor PDB is present.
    """
    t0 = time.perf_counter()
    admet_dir, tox_dir, off_dir = _resolve_model_subdirs(models_dir)
    all_warnings: List[str] = []

    # 1. Chemical Structure Curation (ChEMBL 3-stage pipeline)
    has_smiles = bool(ctx.raw_smiles and ctx.raw_smiles.strip())
    if has_smiles:
        curated = curate_smiles(ctx.raw_smiles)
    else:
        curated = CuratedMolecule(
            raw_smiles="",
            is_valid=False,
            warnings=["No ligand SMILES provided; QSAR/ADMET, Toxicity, and Off-Target screening skipped."],
        )
    all_warnings.extend(curated.warnings)

    # 2. Functional Pocket Classification (if enabled and receptor structure present)
    pocket_report: Optional[PocketAnalysisReport] = None
    has_receptor = bool(
        (ctx.receptor_pdb_text and ctx.receptor_pdb_text.strip())
        or (ctx.receptor_pdb_path and Path(ctx.receptor_pdb_path).is_file())
        or (ctx.docking_run_dir and Path(ctx.docking_run_dir).is_dir())
    )
    if run_pockets and has_receptor:
        pocket_report = classify_protein_pockets(
            ctx,
            enable_online_annotation=enable_online_annotation,
            run_enm=run_enm,
        )
        all_warnings.extend(pocket_report.warnings)

    # 3-11. Ligand QSAR/ADMET, Comprehensive Toxicity & Off-Target Safety Modules
    admet_report: Optional[ADMETReport] = None
    herg_report: Optional[HERGReport] = None
    aop_report: Optional[AOPTox21Report] = None
    dili_report: Optional[DILIReport] = None
    ames_report: Optional[AMESReport] = None
    acute_report: Optional[AcuteToxicityReport] = None
    clintox_report: Optional[ClinToxReport] = None
    off_target_report: Optional[OffTargetReport] = None
    nephro_neuro: Optional[Dict[str, Any]] = None

    if has_smiles:
        # 3. Tier-1 RDKit + Tier-2 TDC ADMET
        admet_report = predict_admet(
            curated,
            models_dir=admet_dir,
            is_covalent_intended=ctx.is_covalent_intended,
        )
        all_warnings.extend(admet_report.warnings)

        # 4. hERG Cardiotoxicity (MBDS + ISE-map + >=30x free-Cmax)
        herg_report = predict_herg(
            curated,
            free_cmax_uM=ctx.free_cmax_uM,
            models_dir=tox_dir,
        )
        all_warnings.extend(herg_report.warnings)

        # 5. Tox21 12-Pathway AOP Suite (7 NR + 5 SR)
        aop_report = predict_aop_tox21(curated, models_dir=tox_dir)
        all_warnings.extend(aop_report.warnings)

        # 6. DILI Hepatotoxicity (DILIst + RO2 + Liver AOPs: BSEP, Nrf2, Mito)
        dili_report = predict_dili(
            curated,
            daily_dose_mg=ctx.daily_dose_mg,
            tox21_report=aop_report,
            models_dir=tox_dir,
        )
        all_warnings.extend(dili_report.warnings)

        # 7. Mutagenicity (ICH M7 Consensus Ames + Toxicophores + 3D Planarity)
        ames_report = predict_ames(curated, models_dir=tox_dir)
        all_warnings.extend(ames_report.warnings)

        # 8. Acute Oral Toxicity (LD50_Zhu + UN GHS I-VI + Top-3 Analogs)
        acute_report = predict_acute_toxicity(curated, models_dir=tox_dir)
        all_warnings.extend(acute_report.warnings)

        # 9. Clinical Trial Toxicity (ClinTox + PrOCTOR guardrails)
        clintox_report = predict_clintox(curated, models_dir=tox_dir)

        # 10. Off-Target Safety44 SEA + SIDER 4 + Tier-1 PK/PD DDI + ClinTox SIDER enrichment
        off_target_report = predict_offtarget_and_ddi(
            curated,
            admet_report=admet_report,
            herg_report=herg_report,
            models_dir=off_dir,
        )
        sider_res = map_sider_adrs(
            curated,
            safety44_hits=off_target_report.safety44_hits,
            models_dir=off_dir,
        )
        clintox_report = enrich_clintox_with_sider(clintox_report, sider_res)
        all_warnings.extend(clintox_report.warnings)
        all_warnings.extend(off_target_report.warnings)

        # 11. Mechanistic Nephrotoxicity & Neurotoxicity Rule/MIE Screen
        nephro_neuro = get_nephro_neuro_screen(
            curated,
            admet_report=admet_report,
            aop_report=aop_report,
        )
        neph_info = nephro_neuro.get("nephrotoxicity") or {}
        neur_info = nephro_neuro.get("neurotoxicity") or {}
        if neph_info.get("alert_count", 0) > 0:
            names = ", ".join(a.get("name", "") for a in neph_info.get("alerts") or [])
            all_warnings.append(
                f"Mechanistic Nephrotoxicity alert ({neph_info.get('risk_level')} — "
                f"{nephro_neuro.get('evidence_level')}): {names}."
            )
        if neur_info.get("alert_count", 0) > 0:
            names = ", ".join(a.get("name", "") for a in neur_info.get("alerts") or [])
            all_warnings.append(
                f"Mechanistic Neurotoxicity alert ({neur_info.get('risk_level')} — "
                f"{nephro_neuro.get('evidence_level')}): {names}."
            )

    overall_safety_tier = _synthesize_overall_safety_tier(
        curated=curated,
        admet_report=admet_report,
        herg_report=herg_report,
        dili_report=dili_report,
        ames_report=ames_report,
        acute_report=acute_report,
        aop_report=aop_report,
        clintox_report=clintox_report,
        off_target_report=off_target_report,
        nephro_neuro=nephro_neuro,
    )

    executive_summary = _build_executive_summary(
        ctx=ctx,
        curated=curated,
        pocket_report=pocket_report,
        admet_report=admet_report,
        herg_report=herg_report,
        dili_report=dili_report,
        ames_report=ames_report,
        acute_report=acute_report,
        aop_report=aop_report,
        clintox_report=clintox_report,
        off_target_report=off_target_report,
        nephro_neuro=nephro_neuro,
        overall_safety_tier=overall_safety_tier,
    )

    runtime_ms = round((time.perf_counter() - t0) * 1000.0, 2)

    return Tab4Report(
        input_context=ctx,
        curated_molecule=curated,
        pocket_report=pocket_report,
        admet_report=admet_report,
        herg_report=herg_report,
        dili_report=dili_report,
        ames_report=ames_report,
        acute_toxicity_report=acute_report,
        aop_tox21_report=aop_report,
        clintox_report=clintox_report,
        off_target_report=off_target_report,
        overall_safety_tier=overall_safety_tier,
        executive_summary=executive_summary,
        warnings=_dedupe_strings(all_warnings),
        runtime_ms=runtime_ms,
    )


__all__ = [
    "REPO_ROOT",
    "DEFAULT_MODELS_DIR",
    "DEFAULT_DOCKING_RUNS_DIR",
    "DEFAULT_MD_RUNS_DIR",
    "load_training_manifest",
    "check_model_artifacts_status",
    "scan_saved_docking_runs",
    "scan_saved_md_runs",
    "build_context_from_docking_run",
    "build_context_from_session",
    "get_nephro_neuro_screen",
    "run_tab4_analysis",
]
