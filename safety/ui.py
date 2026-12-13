"""Streamlit User Interface for Bio-Impact Analyzer Tab 4:
Functional Pocket Classification, QSAR/ADMET, Comprehensive Toxicity,
and Off-Target / DDI Safety Profiling.

Wiki Traceability:
- Pocket detection, druggability & functional classification:
  wiki/binding-site-detection.md, wiki/fpocket-and-mdpocket.md,
  wiki/p2rank-pocket-detection.md, wiki/pocket-druggability.md,
  wiki/active-site-classification-mcsa.md, wiki/allosteric-site-prediction.md,
  wiki/cryptic-and-allosteric-pockets.md, wiki/pocket-similarity.md
- Chemical structure curation, QSAR, OECD validation & ADMET:
  wiki/chemical-structure-curation-rdkit.md, wiki/chembl-bioactivity-curation.md,
  wiki/qsar-modeling-and-oecd-principles.md, wiki/applicability-domain-and-splitting.md,
  wiki/molecular-ml-benchmarks-tdc-moleculenet.md, wiki/admet-prediction-platforms.md,
  wiki/daina-2017-swissadme.md, wiki/chemical-screening-artifacts.md
- Comprehensive multi-endpoint toxicity & OECD AOPs:
  wiki/herg-cardiotoxicity.md, wiki/dili-hepatotoxicity.md,
  wiki/mutagenicity-ames-and-toxicophores.md, wiki/acute-toxicity-ld50-ghs-and-protox.md,
  wiki/adverse-outcome-pathways-aop.md, wiki/clinical-toxicity-clintox-and-sider.md,
  wiki/drug-drug-interaction-prediction.md
- Off-target Safety44 secondary pharmacology:
  wiki/off-target-prediction-sea-and-safety44.md, wiki/bowes-2012-safety44-profiling.md
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import pandas as pd
import streamlit as st

from components.mol3d_viewer import render_3d_viewer
from reporting.pdf_generator import build_safety_pdf
import safety.pipeline as safety_pipeline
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
    OffTargetReport,
    PocketAnalysisReport,
    PocketCandidate,
    Tab4InputContext,
    Tab4Report,
)
from safety.visualization import (
    POCKET_CLASS_COLORS,
    build_bioavailability_radar_figure,
    build_boiled_egg_figure,
    build_pdf_summary_charts,
    build_pocket_3d_html,
    build_safety44_heatmap_figure,
    build_tox21_bar_figure,
    generate_2d_mol_svg,
)

# Canonical Tier-2 TDC ADME endpoint order and display metadata
_ADME_ENDPOINT_META: Tuple[Tuple[str, str, str], ...] = (
    ("caco2_wang", "Caco-2 Permeability (Wang)", "Absorption"),
    ("hia_hou", "Human Intestinal Absorption (Hou)", "Absorption"),
    ("pgp_broccatelli", "P-gp Efflux (Broccatelli)", "Absorption"),
    ("bbb_martins", "Blood-Brain Barrier (Martins)", "Distribution"),
    ("vdss_lombardo", "Volume of Distribution VDss (Lombardo)", "Distribution"),
    ("cyp2c9_veith", "CYP2C9 Inhibition (Veith)", "Metabolism"),
    ("cyp2d6_veith", "CYP2D6 Inhibition (Veith)", "Metabolism"),
    ("cyp3a4_veith", "CYP3A4 Inhibition (Veith)", "Metabolism"),
    ("half_life_obach", "Terminal Half-Life (Obach)", "Excretion / PK"),
    ("clearance_microsome_az", "Microsomal Clearance (AZ)", "Excretion / PK"),
    ("clearance_hepatocyte_az", "Hepatocyte Clearance (AZ)", "Excretion / PK"),
)

_HIGH_CONF_ISE_STRATA = frozenset({(0, 4), (0, 5), (1, 5)})


# ---------------------------------------------------------------------------
# Formatting & Provenance Helpers
# ---------------------------------------------------------------------------


def _fmt_float(val: Optional[float], decimals: int = 3, suffix: str = "") -> str:
    if val is None:
        return "N/A"
    try:
        return f"{float(val):.{decimals}f}{suffix}"
    except (TypeError, ValueError):
        return "N/A"


def _fmt_prob(val: Optional[float]) -> str:
    if val is None:
        return "N/A"
    try:
        return f"{float(val):.3f}"
    except (TypeError, ValueError):
        return "N/A"


def _risk_badge(risk: Optional[str]) -> str:
    label = str(risk or "Unknown").strip()
    low = label.lower()
    if low in {"high", "high risk / alert", "promiscuous", "positive (consensus)"}:
        return f"🔴 {label}"
    if low in {
        "moderate",
        "moderate caution",
        "medium",
        "borderline",
        "discordant (expert review required)",
    }:
        return f"🟡 {label}"
    if low in {"low", "favorable", "selective", "in-domain", "negative (consensus)"}:
        return f"🟢 {label}"
    if "out-of-domain" in low or "unreliable" in low:
        return f"🟠 {label}"
    return f"⚪ {label}"


def _format_split_metric(
    manifest_ep: Dict[str, Any],
    split_name: str,
    task_type: str,
) -> str:
    """Format a compact Scaffold or Structural-Frontier validation summary from training_manifest.json."""
    metrics = (manifest_ep or {}).get("metrics") or {}
    split_m = metrics.get(split_name) or {}
    if not split_m:
        return "N/A"
    if task_type == "regression":
        r2 = split_m.get("r2")
        rho = split_m.get("spearman")
        rmse = split_m.get("rmse")
        parts: List[str] = []
        if r2 is not None:
            parts.append(f"R²={float(r2):.2f}")
        if rho is not None:
            parts.append(f"ρ={float(rho):.2f}")
        if rmse is not None:
            parts.append(f"RMSE={float(rmse):.2f}")
        return ", ".join(parts) if parts else "N/A"
    roc = split_m.get("roc_auc")
    prc = split_m.get("prc_auc")
    mcc = split_m.get("mcc")
    parts = []
    if prc is not None:
        parts.append(f"PRC={float(prc):.2f}")
    if mcc is not None:
        parts.append(f"MCC={float(mcc):.2f}")
    if roc is not None:
        parts.append(f"ROC={float(roc):.2f}")
    return ", ".join(parts) if parts else "N/A"


def _manifest_endpoint(manifest: Dict[str, Any], key: str) -> Dict[str, Any]:
    endpoints = manifest.get("endpoints") if isinstance(manifest, dict) else None
    if isinstance(endpoints, dict):
        entry = endpoints.get(key)
        if isinstance(entry, dict):
            return entry
    return {}


def _ad_label_and_tc(ad_res: Optional[DualAxisADResult]) -> Tuple[str, str]:
    if ad_res is None:
        return "N/A", "N/A"
    status = str(ad_res.ad_status or "Unknown")
    tc = _fmt_float(ad_res.max_tanimoto, 3)
    return status, tc


def _get_docked_pocket(pocket_report: Optional[PocketAnalysisReport]) -> Optional[PocketCandidate]:
    if pocket_report is None or not pocket_report.pockets:
        return None
    for p in pocket_report.pockets:
        if p.is_docked_pocket or (
            pocket_report.docked_pocket_id and p.pocket_id == pocket_report.docked_pocket_id
        ):
            return p
    return pocket_report.pockets[0]


def _compute_input_fingerprint(
    ctx: Tab4InputContext,
    enable_online: bool,
) -> str:
    payload = "|".join(
        [
            str(ctx.pdb_id or ""),
            str(ctx.ligand_name or ""),
            str(ctx.raw_smiles or ""),
            str(ctx.docking_run_dir or ""),
            str(ctx.md_run_dir or ""),
            str(ctx.daily_dose_mg or ""),
            str(ctx.free_cmax_uM or ""),
            str(bool(ctx.is_covalent_intended)),
            str(bool(enable_online)),
            str(len(ctx.receptor_pdb_text or "")),
            str(len(ctx.docked_pose_pdbqt or "")),
        ]
    )
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()[:16]


def _render_missing_models_banner() -> Dict[str, Any]:
    """Check offline .joblib model artifacts and show actionable warning banner if any are missing."""
    status = safety_pipeline.check_model_artifacts_status()
    if not status.get("all_present", False):
        missing = list(status.get("missing") or [])
        avail = list(status.get("available") or [])
        total = len(missing) + len(avail)
        preview = ", ".join(missing[:6])
        if len(missing) > 6:
            preview += f", ... (+{len(missing) - 6} more)"
        st.warning(
            f"⚠️ **Offline Tab 4 ML Model Artifacts Incomplete ({len(missing)}/{total} missing)** — "
            f"Missing: `{preview or 'all artifacts'}` in `{status.get('models_dir', 'models/tab4')}`.\n\n"
            "Build all offline ADMET, Toxicity, and Off-Target bundles with:\n"
            "```bash\npython scripts/train_tab4_models.py --mode full\n```\n"
            "*Tier-1 RDKit drug-likeness, screening alerts, mechanistic rules, and Functional Pocket "
            "Classification remain fully functional offline without ML artifacts.*"
        )
    return status


# ---------------------------------------------------------------------------
# Context Selector Panel
# ---------------------------------------------------------------------------


def _render_context_selector() -> Optional[Tuple[Tab4InputContext, bool]]:
    """Render the Tab 4 input context selector and return (ctx, allow_online) when user clicks Run."""
    has_active_docking = bool(st.session_state.get("current_docking_result"))
    saved_docking_runs = safety_pipeline.scan_saved_docking_runs()
    saved_md_runs = safety_pipeline.scan_saved_md_runs()

    default_source_idx = 0 if has_active_docking else (1 if saved_docking_runs else 2)
    source_options = [
        "Active Tab 2 Docking Session",
        "Saved Docking Run (docking_runs/)",
        "Custom PDB + SMILES",
    ]

    ctx_to_run: Optional[Tab4InputContext] = None
    allow_online_selected = False

    with st.container(border=True):
        st.markdown("#### 🧭 Analysis Context & Translational Inputs")

        input_source = st.radio(
            "Input Source:",
            source_options,
            index=default_source_idx,
            horizontal=True,
            key="tab4_input_source",
        )

        selected_saved_run: Optional[Dict[str, Any]] = None
        custom_lig_name = "Custom Ligand"
        custom_smiles = ""
        custom_pdb_id = ""
        custom_pdb_text = ""
        session_smiles_override = ""

        if input_source == source_options[0]:
            if has_active_docking:
                dock_res = st.session_state["current_docking_result"]
                default_smi = str(st.session_state.get("dock_lig_smiles_val") or "").strip()
                st.info(
                    f"🔗 Linked to active Tab 2 Docking Run **`{dock_res.get('run_id', 'session')}`** — "
                    f"Target **`{dock_res.get('target_id', 'Unknown')}`**, "
                    f"Ligand **`{dock_res.get('ligand_name', 'Ligand')}`**."
                )
                if not default_smi:
                    session_smiles_override = st.text_input(
                        "Ligand SMILES (optional override if not cached in session):",
                        value="",
                        key="tab4_session_smiles_override",
                        placeholder="Paste SMILES if the active docking session has no SMILES stored",
                    )
            else:
                st.info(
                    "ℹ️ No active Tab 2 docking session found in memory. Run a docking job in Tab 2, "
                    "or switch to **Saved Docking Run** or **Custom PDB + SMILES**."
                )

        elif input_source == source_options[1]:
            if saved_docking_runs:
                labels = []
                for r in saved_docking_runs:
                    score_txt = (
                        f"{float(r['top_score']):.2f} kcal/mol"
                        if r.get("top_score") is not None
                        else "score N/A"
                    )
                    labels.append(
                        f"{r.get('run_id', 'run')} | {r.get('pdb_id', '?')} — "
                        f"{r.get('ligand_name', 'Ligand')} ({score_txt})"
                    )
                sel_idx = st.selectbox(
                    "Select Saved Docking Run:",
                    options=list(range(len(saved_docking_runs))),
                    format_func=lambda i: labels[i],
                    key="tab4_saved_docking_idx",
                )
                selected_saved_run = saved_docking_runs[sel_idx]
                smi_preview = str(selected_saved_run.get("smiles") or "").strip()
                if smi_preview:
                    st.caption(f"Manifest SMILES: `{smi_preview}`")
                else:
                    session_smiles_override = st.text_input(
                        "Manifest has no SMILES — enter Ligand SMILES:",
                        value="",
                        key="tab4_saved_smiles_override",
                    )
            else:
                st.info("ℹ️ No saved docking runs found in `docking_runs/`. Use **Custom PDB + SMILES**.")

        else:
            c_c1, c_c2 = st.columns([2, 1])
            with c_c1:
                custom_smiles = st.text_input(
                    "Ligand SMILES:",
                    value="",
                    placeholder="e.g. COCCOc1cc2ncnc(Nc3cccc(C#C)c3)c2cc1OCCOC",
                    key="tab4_custom_smiles",
                )
            with c_c2:
                custom_lig_name = st.text_input(
                    "Ligand Name:",
                    value="Custom Ligand",
                    key="tab4_custom_lig_name",
                )
            c_p1, c_p2 = st.columns([1, 2])
            with c_p1:
                custom_pdb_id = st.text_input(
                    "Target PDB ID (optional):",
                    value="",
                    placeholder="e.g. 1M17",
                    key="tab4_custom_pdb_id",
                )
            with c_p2:
                uploaded_pdb = st.file_uploader(
                    "Upload Receptor PDB (optional — enables Functional Pocket Classification):",
                    type=["pdb"],
                    key="tab4_custom_pdb_upload",
                )
                if uploaded_pdb is not None:
                    try:
                        custom_pdb_text = uploaded_pdb.getvalue().decode("utf-8", errors="ignore")
                    except Exception:
                        custom_pdb_text = ""
                elif st.session_state.get("h_pdb"):
                    use_tab1_pdb = st.checkbox(
                        f"Use Tab 1 Healthy/Reference PDB ({st.session_state.get('h_id') or 'loaded'})",
                        value=False,
                        key="tab4_use_tab1_pdb",
                    )
                    if use_tab1_pdb:
                        custom_pdb_text = str(st.session_state.get("h_pdb") or "")
                        if not custom_pdb_id:
                            custom_pdb_id = str(st.session_state.get("h_id") or "")

        # Optional Tab 3 MD Run selector
        md_options: List[Tuple[str, Optional[str]]] = [("None (Static Receptor Structure)", None)]
        active_md = st.session_state.get("current_md_result")
        if isinstance(active_md, dict) and active_md.get("run_dir"):
            md_options.append(
                (
                    f"Active Tab 3 MD Session ({active_md.get('run_id', 'md_session')})",
                    str(active_md["run_dir"]),
                )
            )
        for mr in saved_md_runs:
            dur = mr.get("duration_ns")
            dur_txt = f"{dur} ns" if dur is not None else "MD"
            md_options.append(
                (
                    f"Saved MD Run: {mr.get('run_id', 'md')} ({dur_txt}, {mr.get('status', 'unknown')})",
                    str(mr.get("dir", "")),
                )
            )

        md_sel_idx = st.selectbox(
            "Optional Tab 3 MD Trajectory (Cryptic Pocket & Occupancy Analysis):",
            options=list(range(len(md_options))),
            format_func=lambda i: md_options[i][0],
            key="tab4_md_source",
        )
        selected_md_dir = md_options[md_sel_idx][1]

        # Translational inputs row
        t_col1, t_col2, t_col3, t_col4 = st.columns(4)
        with t_col1:
            daily_dose_in = st.number_input(
                "Daily Dose (mg/day)",
                min_value=0.0,
                value=0.0,
                step=10.0,
                key="tab4_daily_dose",
                help="0 = omitted. Used for DILI Rule-of-Two (daily dose >= 100 mg/day & logP >= 3.0).",
            )
        with t_col2:
            free_cmax_in = st.number_input(
                "Free Cmax (uM)",
                min_value=0.0,
                value=0.0,
                step=0.1,
                format="%.4f",
                key="tab4_free_cmax",
                help="0 = omitted. Used for ICH S7B hERG >= 30x free-Cmax safety margin.",
            )
        with t_col3:
            st.markdown("<div style='height: 28px;'></div>", unsafe_allow_html=True)
            is_covalent_intended = st.checkbox(
                "Intended Covalent Inhibitor",
                value=False,
                key="tab4_is_covalent",
                help="Prevents PAINS/Brenk electrophile alerts from being treated as hard rejections.",
            )
        with t_col4:
            st.markdown("<div style='height: 28px;'></div>", unsafe_allow_html=True)
            allow_online_selected = st.checkbox(
                "Allow Online M-CSA/UniProt Fallback",
                value=False,
                key="tab4_allow_online",
                help="Offline by default; enables optional M-CSA / UniProt REST annotation lookup.",
            )

        daily_dose_opt: Optional[float] = float(daily_dose_in) if daily_dose_in > 0.0 else None
        free_cmax_opt: Optional[float] = float(free_cmax_in) if free_cmax_in > 0.0 else None

        run_clicked = st.button(
            "🛡️ Run Comprehensive Safety & Pocket Analysis",
            type="primary",
            width="stretch",
            key="tab4_run_btn",
        )

        if run_clicked:
            if input_source == source_options[0]:
                if not has_active_docking:
                    st.error("No active Tab 2 docking result available. Select a saved run or custom input.")
                    return None
                ctx_to_run = safety_pipeline.build_context_from_session(
                    st.session_state,
                    md_run_dir=selected_md_dir,
                    daily_dose_mg=daily_dose_opt,
                    free_cmax_uM=free_cmax_opt,
                    is_covalent_intended=is_covalent_intended,
                )
                if ctx_to_run is not None and session_smiles_override.strip() and not ctx_to_run.raw_smiles:
                    ctx_to_run.raw_smiles = session_smiles_override.strip()
            elif input_source == source_options[1]:
                if selected_saved_run is None:
                    st.error("No saved docking run selected.")
                    return None
                ctx_to_run = safety_pipeline.build_context_from_docking_run(
                    selected_saved_run["dir"],
                    md_run_dir=selected_md_dir,
                    daily_dose_mg=daily_dose_opt,
                    free_cmax_uM=free_cmax_opt,
                    is_covalent_intended=is_covalent_intended,
                )
                if session_smiles_override.strip() and not ctx_to_run.raw_smiles:
                    ctx_to_run.raw_smiles = session_smiles_override.strip()
            else:
                if not custom_smiles.strip() and not custom_pdb_text.strip():
                    st.error("Enter at least a Ligand SMILES or upload a Receptor PDB to run analysis.")
                    return None
                md_traj_path: Optional[str] = None
                if selected_md_dir:
                    cand_traj = Path(selected_md_dir) / "trajectory_pbc_fit.pdb"
                    if cand_traj.is_file():
                        md_traj_path = str(cand_traj)
                ctx_to_run = Tab4InputContext(
                    pdb_id=custom_pdb_id.strip() or ("CUSTOM" if custom_pdb_text else ""),
                    receptor_pdb_text=custom_pdb_text,
                    ligand_name=custom_lig_name.strip() or "Custom Ligand",
                    raw_smiles=custom_smiles.strip(),
                    md_run_dir=selected_md_dir,
                    md_trajectory_pdb_path=md_traj_path,
                    daily_dose_mg=daily_dose_opt,
                    free_cmax_uM=free_cmax_opt,
                    is_covalent_intended=is_covalent_intended,
                )

            if ctx_to_run is not None:
                return ctx_to_run, allow_online_selected

    return None


# ---------------------------------------------------------------------------
# Executive Decision KPI Cards & Synthesis
# ---------------------------------------------------------------------------


def _render_executive_summary(report: Tab4Report) -> None:
    """Render the 4 Executive Decision KPI cards and the post-docking Executive Synthesis box."""
    pocket_rep = report.pocket_report
    curated = report.curated_molecule
    admet_rep = report.admet_report
    herg_rep = report.herg_report
    dili_rep = report.dili_report
    ames_rep = report.ames_report
    acute_rep = report.acute_toxicity_report
    off_rep = report.off_target_report

    docked_p = _get_docked_pocket(pocket_rep)

    with st.container(border=True):
        k1, k2, k3, k4 = st.columns(4)

        # Card 1: Docked Pocket Function
        with k1:
            if pocket_rep is not None:
                p_class = pocket_rep.docked_pocket_class or "Unassigned"
                p_conf = pocket_rep.docked_pocket_confidence or "Low"
                res_n = docked_p.residue_count if docked_p is not None else 0
                res_tier = (docked_p.residue_tier if docked_p is not None else "") or "N/A"
                drug_s = (
                    f"{pocket_rep.docked_pocket_druggability:.2f}"
                    if pocket_rep.docked_pocket_druggability is not None
                    else "N/A"
                )
                st.metric("🎯 Docked Pocket Function", p_class)
                st.caption(
                    f"Confidence: **{p_conf}** | Residues: **{res_n}** ({res_tier}) | "
                    f"Druggability: **{drug_s}** | Engine: `{pocket_rep.engine_used}`"
                )
            else:
                st.metric("🎯 Docked Pocket Function", "No Receptor PDB")
                st.caption("Ligand-only mode (upload PDB or select a docking run for pocket mapping).")

        # Card 2: Curation & Dual-Axis AD
        with k2:
            ad_sum = admet_rep.ad_summary if admet_rep is not None else None
            ad_status, ad_tc = _ad_label_and_tc(ad_sum)
            ik_short = (
                curated.inchikey[:14]
                if curated is not None and curated.inchikey
                else "Unavailable"
            )
            salts_txt = (
                "Salts stripped"
                if (curated is not None and curated.salts_stripped)
                else "Parent intact"
            )
            excl_txt = (
                f" | Excluded: {curated.exclude_reason or 'Inorganic/Organometallic'}"
                if (curated is not None and curated.exclude_flag)
                else ""
            )
            st.metric("🧪 Curation & Dual-Axis AD", _risk_badge(ad_status))
            st.caption(
                f"InChIKey: `{ik_short}` | maxTC: **{ad_tc}** | {salts_txt}{excl_txt}"
            )

        # Card 3: Critical Toxicity Triage
        with k3:
            herg_r = herg_rep.risk_level if herg_rep is not None else "Unknown"
            dili_r = dili_rep.risk_level if dili_rep is not None else "Unknown"
            ro2_str = (
                "RO2+"
                if (dili_rep is not None and dili_rep.rule_of_two_triggered is True)
                else ("RO2-" if (dili_rep is not None and dili_rep.rule_of_two_triggered is False) else "RO2 N/A")
            )
            ames_c = ames_rep.ich_m7_consensus if ames_rep is not None else "Inconclusive"
            ghs_txt = (
                f"GHS Class {acute_rep.ghs_class}"
                if (acute_rep is not None and acute_rep.ghs_class is not None)
                else "GHS N/A"
            )
            st.metric("☣️ Critical Toxicity Triage", _risk_badge(report.overall_safety_tier))
            st.caption(
                f"hERG: **{herg_r}** | DILI: **{dili_r}** ({ro2_str}) | "
                f"AMES: **{ames_c}** | Acute: **{ghs_txt}**"
            )

        # Card 4: Off-Target & DDI Risk
        with k4:
            if off_rep is not None:
                prom_val = f"{off_rep.promiscuity_index_pct:.1f}% ({off_rep.promiscuity_tier})"
                top_hit = (
                    off_rep.safety44_hits[0]
                    if off_rep.safety44_hits
                    else (off_rep.hits[0] if off_rep.hits else None)
                )
                top_hit_txt = (
                    f"{top_hit.gene_symbol or top_hit.target_name} (maxTC={top_hit.max_tc_morgan2:.2f})"
                    if top_hit is not None
                    else "No Safety44 hits"
                )
                cyp_n = len(off_rep.cyp_ddi_alerts or [])
                pd_n = len(off_rep.pd_ddi_collisions or [])
                st.metric("🎯 Off-Target & DDI Risk", prom_val)
                st.caption(
                    f"Top Safety44: **{top_hit_txt}** | DDI Alerts: **{cyp_n} CYP PK**, **{pd_n} Safety44 PD**"
                )
            else:
                st.metric("🎯 Off-Target & DDI Risk", "N/A")
                st.caption("Off-target screening unavailable.")

    # Executive Synthesis Callout Box
    with st.container(border=True):
        hdr_l, hdr_r = st.columns([4, 1])
        with hdr_l:
            st.markdown(
                "#### 🛡️ Executive Synthesis — *Will the docked ligand inhibit/modulate this protein "
                "through this specific pocket, and is it pharmacologically safe?*"
            )
        with hdr_r:
            st.markdown(
                f"**Overall Tier:** {_risk_badge(report.overall_safety_tier)}  \n"
                f"<span style='color:#64748B;font-size:0.85em;'>Runtime: {report.runtime_ms:.1f} ms</span>",
                unsafe_allow_html=True,
            )

        if report.executive_summary:
            for line in report.executive_summary:
                st.markdown(f"- {line}")
        else:
            st.markdown(
                f"- Overall safety tier assessed as **{report.overall_safety_tier}**. "
                "Inspect the 4 sub-tabs below for pocket evidence, ADMET Applicability Domain, "
                "multi-endpoint toxicity, and Safety44 off-target liabilities."
            )


# ---------------------------------------------------------------------------
# Sub-Tab 1: Functional Pocket & 3D Map
# ---------------------------------------------------------------------------


def _render_subtab_pockets(report: Tab4Report) -> None:
    pocket_rep = report.pocket_report
    ctx = report.input_context

    if pocket_rep is None:
        st.info(
            "ℹ️ Functional Pocket Classification was not executed because no receptor PDB was provided. "
            "Select a Tab 2 docking session, a saved docking run, or upload a receptor PDB to map pockets."
        )
        return

    # Engine provenance badge
    avail_engines = pocket_rep.available_engines or {}
    avail_names = [k for k, v in avail_engines.items() if v] if isinstance(avail_engines, dict) else []
    st.markdown(
        f"**Engine Provenance:** `{pocket_rep.engine_used}` "
        f"| **Docked Pocket:** `{pocket_rep.docked_pocket_id or 'Unassigned'}` "
        f"(`{pocket_rep.docked_pocket_class}`, Confidence: **{pocket_rep.docked_pocket_confidence}**) "
        f"| **MD Frames Analyzed:** `{pocket_rep.md_frames_analyzed}`"
        + (f" | **Detected Engines:** `{', '.join(avail_names)}`" if avail_names else "")
    )

    pockets = list(pocket_rep.pockets or [])
    if not pockets:
        st.warning("⚠️ No druggable binding pockets were detected in the supplied receptor structure.")
    else:
        # Ranked pockets DataFrame
        rows: List[Dict[str, Any]] = []
        for p in pockets:
            ppc_txt = f"PPC={p.ligand_overlap_ppc_a:.1f} Å" if p.ligand_overlap_ppc_a is not None else "PPC N/A"
            moc_txt = f"MOC={p.ligand_overlap_moc_lig_frac:.2f}"
            allo_parts = [f"Allo={p.allosteric_score:.2f}"]
            if p.enm_coupling_e200 is not None:
                allo_parts.append(f"ENM={p.enm_coupling_e200:.2f}")
            md_txt = (
                f"{p.md_occupancy_frac * 100:.0f}% ({p.md_frames_analyzed}f)"
                if p.md_occupancy_frac is not None
                else "Static"
            )
            rows.append(
                {
                    "Rank": p.rank,
                    "Pocket ID": p.pocket_id,
                    "Docked": "★ Yes" if p.is_docked_pocket else "",
                    "Functional Class": p.functional_class,
                    "Confidence": p.confidence_badge,
                    "Druggability (± SD)": f"{p.druggability_score:.2f} ± {p.druggability_sd:.2f}",
                    "Residues (PockDrug Tier)": f"{p.residue_count} ({p.residue_tier or 'N/A'})",
                    "AD Inlier": "In-Domain" if p.ad_inlier else "Out-of-Domain",
                    "Ligand Overlap": f"{ppc_txt}; {moc_txt}",
                    "AlloPred / ENM": ", ".join(allo_parts),
                    "MD Occupancy": md_txt,
                }
            )
        st.dataframe(pd.DataFrame(rows), width="stretch", hide_index=True)

        # Interactive 3D Pocket Viewer
        st.markdown("##### 🔮 Interactive 3D Functional Pocket Map")
        st.markdown(
            f"<span style='color:{POCKET_CLASS_COLORS.get('Orthosteric (Active Site)', '#10B981')};font-weight:700;'>● Emerald (#10B981)</span> = Orthosteric (Active Site) &nbsp;&nbsp;|&nbsp;&nbsp; "
            f"<span style='color:{POCKET_CLASS_COLORS.get('Allosteric (Regulatory Site)', '#3B82F6')};font-weight:700;'>● Royal Blue (#3B82F6)</span> = Allosteric (Regulatory Site) &nbsp;&nbsp;|&nbsp;&nbsp; "
            f"<span style='color:{POCKET_CLASS_COLORS.get('Cryptic (MD-Induced)', '#A855F7')};font-weight:700;'>● Purple (#A855F7)</span> = Cryptic (MD-Induced) &nbsp;&nbsp;|&nbsp;&nbsp; "
            f"<span style='color:{POCKET_CLASS_COLORS.get('Inert / Low-Druggability Cavity', '#94A3B8')};font-weight:700;'>● Slate (#94A3B8)</span> = Inert / Low-Druggability Cavity",
            unsafe_allow_html=True,
        )

        receptor_pdb_text = (ctx.receptor_pdb_text if ctx is not None else "") or ""
        if not receptor_pdb_text and ctx is not None and ctx.receptor_pdb_path:
            p_path = Path(ctx.receptor_pdb_path)
            if p_path.is_file():
                try:
                    receptor_pdb_text = p_path.read_text(encoding="utf-8", errors="ignore")
                except OSError:
                    receptor_pdb_text = ""

        c_v1, c_v2, c_v3, c_v4 = st.columns([2, 1, 1, 1])
        pocket_ids = [p.pocket_id for p in pockets]
        default_focus_idx = 0
        if pocket_rep.docked_pocket_id in pocket_ids:
            default_focus_idx = pocket_ids.index(pocket_rep.docked_pocket_id)

        with c_v1:
            sel_pocket_id = st.selectbox(
                "Focus Pocket:",
                options=pocket_ids,
                index=default_focus_idx,
                key="tab4_3d_focus_pocket",
                format_func=lambda pid: next(
                    (
                        f"#{p.rank} {p.pocket_id} — {p.functional_class}"
                        + (" ★ Docked" if p.is_docked_pocket else "")
                        for p in pockets
                        if p.pocket_id == pid
                    ),
                    pid,
                ),
            )
        with c_v2:
            show_surface = st.checkbox("Show Surface", value=True, key="tab4_3d_show_surface")
        with c_v3:
            surface_opacity = st.slider(
                "Surface Opacity",
                min_value=0.05,
                max_value=0.80,
                value=0.22,
                step=0.05,
                key="tab4_3d_surf_opacity",
            )
        with c_v4:
            show_alpha = st.checkbox("Alpha-Spheres", value=True, key="tab4_3d_show_alpha")

        if receptor_pdb_text:
            viewer_html = build_pocket_3d_html(
                receptor_pdb_text=receptor_pdb_text,
                pockets=pockets,
                pose_pdbqt=(ctx.docked_pose_pdbqt if ctx is not None else "") or "",
                ref_ligand_pdb=(ctx.ref_ligand_pdb if ctx is not None else "") or "",
                selected_pocket_id=sel_pocket_id,
                show_surface=show_surface,
                surface_opacity=surface_opacity,
                show_alpha_spheres=show_alpha,
                height=480,
            )
            render_3d_viewer(
                viewer_html,
                height=480,
                key="tab4_pocket_3d",
                screenshots_key="safety_screenshots",
            )
        else:
            st.info("ℹ️ Receptor PDB coordinates not loaded in context; 3D viewer skipped.")

        # Focused pocket evidence details
        focused_p = next((p for p in pockets if p.pocket_id == sel_pocket_id), pockets[0])
        with st.expander(f"🔬 Evidence & Residues for {focused_p.pocket_id} ({focused_p.functional_class})", expanded=True):
            if focused_p.evidence_notes:
                for note in focused_p.evidence_notes:
                    st.markdown(f"- {note}")
            if focused_p.mcsa_overlap or focused_p.uniprot_overlap or focused_p.co_crystal_overlap:
                st.caption(
                    f"Catalytic/Active Overlaps — M-CSA: `{', '.join(focused_p.mcsa_overlap) or 'None'}` | "
                    f"UniProt: `{', '.join(focused_p.uniprot_overlap) or 'None'}` | "
                    f"Co-Crystal: `{', '.join(focused_p.co_crystal_overlap[:10]) or 'None'}`"
                )
            st.caption(
                f"Pocket Residues ({focused_p.residue_count}): "
                f"`{', '.join(focused_p.residues[:25])}"
                + (f" ... (+{len(focused_p.residues) - 25} more)" if len(focused_p.residues) > 25 else "")
                + "`"
            )
            for pw in focused_p.warnings or []:
                st.warning(f"⚠️ {pw}")

    # Warnings & mandatory biophysical pocket guardrails panel
    with st.container(border=True):
        st.markdown("##### ⚠️ Pocket Guardrails & Diagnostic Notes")
        for w in pocket_rep.warnings or []:
            st.warning(f"⚠️ {w}")
        st.caption(
            "• **PockDrug Residue Guardrail**: Pockets with `< 10` residues are flagged as likely decoy/inert cavities; "
            "`10–13` residues are borderline; `>= 14` residues provide reliable druggability estimates (`wiki/pocket-druggability.md`).\n"
            "• **Top-3 Pocket Inspection**: True orthosteric or allosteric sites frequently rank #2–#3; always inspect the Top-3 pockets (`wiki/binding-site-detection.md`).\n"
            "• **Grid Volume & MD Sampling**: Blind docking boxes `> 27,000 Å³` degrade Vina search exhaustiveness, and cryptic-pocket tracking requires `>= 200` MD frames for reliable occupancy (`wiki/fpocket-and-mdpocket.md`)."
        )


# ---------------------------------------------------------------------------
# Sub-Tab 2: QSAR Curation & ADMET
# ---------------------------------------------------------------------------


def _render_subtab_admet(report: Tab4Report, manifest: Dict[str, Any]) -> None:
    curated = report.curated_molecule
    admet_rep = report.admet_report

    if curated is None and admet_rep is None:
        st.info("ℹ️ No ligand SMILES was supplied for QSAR curation or ADMET profiling.")
        return

    # Row 1: 2D SVG + Curation metadata (left) vs Bioavailability Radar & BOILED-Egg (right)
    c_left, c_right = st.columns([1.05, 1.45])

    with c_left:
        with st.container(border=True):
            st.markdown("##### 🧪 ChEMBL Structure Curation (3-Stage OECD)")
            smi_for_draw = (
                (curated.standardized_smiles if curated is not None else "")
                or (admet_rep.standardized_smiles if admet_rep is not None else "")
                or (curated.raw_smiles if curated is not None else "")
            )
            svg_markup = generate_2d_mol_svg(smi_for_draw, width=340, height=210)
            if svg_markup:
                st.markdown(
                    f"<div style='background:#FFFFFF;border:1px solid #E2E8F0;border-radius:8px;"
                    f"padding:8px;text-align:center;overflow:hidden;'>{svg_markup}</div>",
                    unsafe_allow_html=True,
                )
            else:
                st.info("2D molecular depiction unavailable for this structure.")

            if curated is not None:
                st.markdown(f"**Standardized SMILES:** `{curated.standardized_smiles or 'N/A'}`")
                st.markdown(f"**Standard InChIKey:** `{curated.inchikey or 'N/A'}`")
                st.markdown(
                    f"**Backend:** `{curated.pipeline_backend}` | "
                    f"**Checker Max Score:** `{curated.checker_max_score}` | "
                    f"**Salts Stripped:** `{'Yes' if curated.salts_stripped else 'No'}`"
                )
                if curated.exclude_flag:
                    st.error(
                        f"🚫 Structure Excluded from Organic QSAR: {curated.exclude_reason or 'Inorganic/Organometallic'}"
                    )
                for w in curated.warnings or []:
                    st.warning(f"⚠️ {w}")

    with c_right:
        if admet_rep is not None:
            p_tab1, p_tab2 = st.tabs(["🕸️ Bioavailability Radar", "🍳 BOILED-Egg (HIA / BBB / P-gp)"])
            with p_tab1:
                radar_fig = build_bioavailability_radar_figure(admet_rep)
                st.plotly_chart(radar_fig, width="stretch", key="tab4_radar_chart")
            with p_tab2:
                egg_fig = build_boiled_egg_figure(admet_rep)
                st.plotly_chart(egg_fig, width="stretch", key="tab4_egg_chart")
                be = admet_rep.boiled_egg or {}
                pgp_state = be.get("pgp_substrate")
                pgp_txt = (
                    "PGP+ (Efflux Substrate)"
                    if pgp_state is True
                    else ("PGP- (Non-Substrate)" if pgp_state is False else "PGP Status Unavailable")
                )
                st.caption(
                    f"BOILED-Egg Region: **{be.get('region', 'N/A')}** | "
                    f"Passive HIA: **{'Yes' if be.get('hia_passive') else 'No'}** | "
                    f"Passive BBB: **{'Yes' if be.get('bbb_permeant') else 'No'}** | "
                    f"P-gp Overlay: **{pgp_txt}**"
                )

    if admet_rep is None:
        return

    # Row 2: Drug-Likeness Rules & Screening Artifacts
    st.markdown("##### 📋 Tier-1 Drug-Likeness, Physicochemical Properties & Screening Artifacts")
    dl = admet_rep.drug_likeness or {}
    pc = admet_rep.physchem or {}

    m1, m2, m3, m4, m5, m6 = st.columns(6)
    m1.metric("MW (Da)", _fmt_float(pc.get("mw"), 1))
    m2.metric("WLOGP", _fmt_float(pc.get("wlogp"), 2))
    m3.metric("TPSA (Å²)", _fmt_float(pc.get("tpsa"), 1))
    m4.metric("QED", _fmt_float(dl.get("qed"), 3))
    m5.metric("Ertl SA Score", _fmt_float(admet_rep.sa_score, 2))
    m6.metric(
        "ESOL logS",
        f"{_fmt_float(admet_rep.esol_log_s, 2)}",
        delta=admet_rep.esol_solubility_class or None,
        delta_color="off",
    )

    st.caption(
        f"**Abbott Bioavailability Score:** `{_fmt_float(admet_rep.bioavailability_score, 2)}` "
        f"({dl.get('bioavailability_score_class', 'N/A')}) | "
        f"**HBD/HBA:** `{pc.get('hbd', 'N/A')}/{pc.get('hba', 'N/A')}` | "
        f"**RotB:** `{pc.get('rotatable_bonds', 'N/A')}` | "
        f"**Fsp3:** `{_fmt_float(pc.get('fsp3'), 2)}` | "
        f"**QED Safety Note:** QED alone has **AUROC 0.581** (p = 0.1069) for separating FDA-approved drugs from "
        "clinical-toxicity failures; do NOT use QED/Lipinski rules alone to judge clinical safety (`wiki/clinical-toxicity-clintox-and-sider.md`)."
    )

    c_rules, c_art = st.columns([1.2, 1.0])
    with c_rules:
        rule_rows: List[Dict[str, Any]] = []
        for r_key, r_label in (
            ("lipinski", "Lipinski (Rule of 5)"),
            ("veber", "Veber"),
            ("egan", "Egan"),
            ("ghose", "Ghose"),
            ("muegge", "Muegge"),
        ):
            r_obj = dl.get(r_key) if isinstance(dl.get(r_key), dict) else {}
            passed = r_obj.get("passed")
            viol_list = r_obj.get("violated_criteria") or []
            rule_rows.append(
                {
                    "Rule": r_label,
                    "Status": "✅ Pass" if passed else ("❌ Fail" if passed is False else "N/A"),
                    "Violations": r_obj.get("violations", 0),
                    "Violated Criteria": "; ".join(str(x) for x in viol_list) if viol_list else "None",
                }
            )
        st.dataframe(pd.DataFrame(rule_rows), width="stretch", hide_index=True)

    with c_art:
        with st.container(border=True):
            st.markdown("**Screening Artifacts & Triage Guardrails**")
            pains = admet_rep.pains_alerts or []
            brenk = admet_rep.brenk_alerts or []
            agg = admet_rep.aggregator_risk or {}
            st.markdown(
                f"- **PAINS (481 catalog):** `{len(pains)}` alert(s)"
                + (
                    " — " + ", ".join(str(a.get("description") or a.get("name") or a) for a in pains[:3])
                    if pains
                    else ""
                )
            )
            st.markdown(
                f"- **Brenk (105 catalog):** `{len(brenk)}` alert(s)"
                + (
                    " — " + ", ".join(str(a.get("description") or a.get("name") or a) for a in brenk[:3])
                    if brenk
                    else ""
                )
            )
            st.markdown(
                f"- **Colloidal Aggregator Heuristic:** {_risk_badge(agg.get('risk_level', 'Low'))} "
                f"(NOT a live Shoichet Aggregator Advisor lookup)"
            )
            if agg.get("recommended_counter_screen"):
                st.caption(f"Counter-screen: {agg['recommended_counter_screen']}")
            else:
                st.caption(
                    "Counter-screen guardrail: confirm suspicious promiscuous hits with **0.01% Triton X-100** "
                    "detergent counter-screen (`wiki/chemical-screening-artifacts.md`)."
                )
            st.caption(
                "Triage guardrail: PAINS/Brenk alerts are triage flags ONLY and must NOT blindly reject "
                "intended covalent inhibitors or approved kinase-inhibitor scaffolds."
            )

    # Row 3: Tier-2 TDC ADME Table with Scaffold & Structural-Frontier provenance
    st.markdown("##### 🤖 Tier-2 Offline TDC ADME Predictions & Dual-Axis Applicability Domain")
    endpoints = admet_rep.endpoints or {}
    adme_rows: List[Dict[str, Any]] = []
    for ep_key, ep_label, ep_cat in _ADME_ENDPOINT_META:
        pred_obj: Optional[EndpointPrediction] = endpoints.get(ep_key)
        man_ep = _manifest_endpoint(manifest, ep_key)
        task_type = (
            pred_obj.task_type
            if pred_obj is not None
            else str(man_ep.get("task_type", "classification"))
        )

        if pred_obj is None or (pred_obj.prediction is None and pred_obj.value is None and pred_obj.probability is None):
            pred_display = "Unavailable"
            risk_display = "Unknown"
            ad_status, max_tc = "N/A", "N/A"
        else:
            if pred_obj.task_type == "classification":
                pred_display = (
                    f"p={_fmt_prob(pred_obj.probability)} ({'Pos' if pred_obj.prediction == 1 else 'Neg'})"
                )
            else:
                units = f" {pred_obj.units}" if pred_obj.units else ""
                pred_display = f"{_fmt_float(pred_obj.value, 3)}{units}"
            risk_display = _risk_badge(pred_obj.risk_level)
            ad_status, max_tc = _ad_label_and_tc(pred_obj.ad_result)

        adme_rows.append(
            {
                "Endpoint": ep_label,
                "Category": ep_cat,
                "Prediction": pred_display,
                "Risk / Label": risk_display,
                "Dual-Axis AD": ad_status,
                "maxTC": max_tc,
                "Scaffold Split (Manifest)": _format_split_metric(man_ep, "scaffold", task_type),
                "Structural-Frontier Split (Manifest)": _format_split_metric(man_ep, "frontier", task_type),
            }
        )

    st.dataframe(pd.DataFrame(adme_rows), width="stretch", hide_index=True)

    # Explicit Structural-Frontier PK uncertainty callout
    hl_man = _manifest_endpoint(manifest, "half_life_obach")
    hep_man = _manifest_endpoint(manifest, "clearance_hepatocyte_az")
    hl_scaf = _format_split_metric(hl_man, "scaffold", "regression")
    hl_front = _format_split_metric(hl_man, "frontier", "regression")
    hep_scaf = _format_split_metric(hep_man, "scaffold", "regression")
    hep_front = _format_split_metric(hep_man, "frontier", "regression")

    st.warning(
        "⚠️ **Structural-Frontier Uncertainty for PK Endpoints (Zheng et al. 2026 Split)**: "
        f"In vivo/cellular pharmacokinetic endpoints degrade sharply on out-of-scaffold chemical frontiers — "
        f"**Terminal Half-Life (`half_life_obach`)**: Scaffold `{hl_scaf}` vs. Structural-Frontier `{hl_front}`; "
        f"**Hepatocyte Clearance (`clearance_hepatocyte_az`)**: Scaffold `{hep_scaf}` vs. Structural-Frontier `{hep_front}`. "
        "Treat novel-scaffold PK regression values as directional rank-order estimates only, and inspect Dual-Axis AD (`wiki/applicability-domain-and-splitting.md`)."
    )


# ---------------------------------------------------------------------------
# Sub-Tab 3: Comprehensive Toxicity
# ---------------------------------------------------------------------------


def _render_subtab_toxicity(report: Tab4Report, manifest: Dict[str, Any]) -> None:
    herg_rep: Optional[HERGReport] = report.herg_report
    dili_rep: Optional[DILIReport] = report.dili_report
    ames_rep: Optional[AMESReport] = report.ames_report
    acute_rep: Optional[AcuteToxicityReport] = report.acute_toxicity_report
    aop_rep: Optional[AOPTox21Report] = report.aop_tox21_report
    clintox_rep: Optional[ClinToxReport] = report.clintox_report

    # 1. hERG Cardiotoxicity
    with st.expander("❤️ 1. hERG Cardiotoxicity (ICH S7B / Kv11.1)", expanded=True):
        if herg_rep is None:
            st.info("hERG assessment unavailable.")
        else:
            herg_man = _manifest_endpoint(manifest, "herg")
            ad_status, max_tc = _ad_label_and_tc(herg_rep.ad_result)
            ise_pair = (
                (herg_rep.ise_adl_level, herg_rep.ise_cl_level)
                if herg_rep.ise_adl_level is not None and herg_rep.ise_cl_level is not None
                else None
            )
            ise_badge = (
                f"ADL={ise_pair[0]}, CL={ise_pair[1]}"
                + (" (High-Confidence Stratum)" if ise_pair in _HIGH_CONF_ISE_STRATA else " (Standard Stratum)")
                if ise_pair is not None
                else "N/A"
            )
            margin_txt = (
                f"{herg_rep.safety_margin_fold:.1f}x ({'Adequate >=30x' if herg_rep.safety_margin_adequate else 'INADEQUATE <30x'})"
                if herg_rep.safety_margin_fold is not None
                else "Provide Free Cmax (uM) to evaluate >=30x margin"
            )

            h1, h2, h3, h4 = st.columns(4)
            h1.metric("MBDS hERG Prob (IC50 ≤ 10 µM)", _fmt_prob(herg_rep.probability))
            h2.metric("Risk Level", _risk_badge(herg_rep.risk_level))
            h3.metric("ISE-map Stratum", ise_badge)
            h4.metric("Dual-Axis AD", f"{ad_status} (maxTC={max_tc})")

            st.markdown(f"**ICH S7B >= 30x Free-Cmax Safety Margin:** `{margin_txt}`")
            st.caption(
                f"Manifest Provenance (`herg`): Scaffold `{_format_split_metric(herg_man, 'scaffold', 'classification')}` | "
                f"Structural-Frontier `{_format_split_metric(herg_man, 'frontier', 'classification')}`"
            )
            if herg_rep.borderline_10uM_flag:
                st.warning(
                    "⚠️ **Borderline 10 µM Uncertainty Band** (p in [0.35, 0.65]): confirm with patch-clamp electrophysiology."
                )
            if herg_rep.sb_docking_triggered:
                st.warning(
                    "🧬 **Cryo-EM 7CN1 Multi-Pose Docking Triggered (`maxTC < 0.50`)**: Novel scaffold relative to "
                    "hERG training set; perform top-5 average docking into cryo-EM hERG pore PDB `7CN1` (Tyr652/Phe656/Thr623/Phe557)."
                )
            if herg_rep.mitigation_notes:
                st.markdown("**Pro-hERG Structural Drivers & Mitigation Guidance:**")
                for note in herg_rep.mitigation_notes:
                    st.markdown(f"- {note}")

    # 2. DILI Hepatotoxicity
    with st.expander("🫀 2. DILI Hepatotoxicity (DILIst / DILIrank + Rule-of-Two + Liver AOPs)", expanded=True):
        if dili_rep is None:
            st.info("DILI assessment unavailable.")
        else:
            dili_man = _manifest_endpoint(manifest, "dili")
            ad_status, max_tc = _ad_label_and_tc(dili_rep.ad_result)
            ro2_status = (
                "🔴 Triggered (Dose ≥ 100 mg/day & logP ≥ 3.0)"
                if dili_rep.rule_of_two_triggered is True
                else (
                    "🟢 Not Triggered"
                    if dili_rep.rule_of_two_triggered is False
                    else "⚪ Not Evaluated (enter Daily Dose)"
                )
            )
            d1, d2, d3, d4 = st.columns(4)
            d1.metric("DILIst/DILIrank Prob", _fmt_prob(dili_rep.probability))
            d2.metric("DILI Risk", _risk_badge(dili_rep.risk_level))
            d3.metric("Rule-of-Two (RO2)", ro2_status)
            d4.metric("Dual-Axis AD", f"{ad_status} (maxTC={max_tc})")

            st.caption(
                f"Rule-of-Two Inputs: logP=`{_fmt_float(dili_rep.rule_of_two_logp, 2)}`, "
                f"Daily Dose=`{_fmt_float(dili_rep.rule_of_two_daily_dose_mg, 1, ' mg/day')}` | "
                f"Manifest Provenance (`dili`): Scaffold `{_format_split_metric(dili_man, 'scaffold', 'classification')}` | "
                f"Structural-Frontier `{_format_split_metric(dili_man, 'frontier', 'classification')}`"
            )

            # Liver AOP sub-signals table
            aop_sub_rows = []
            for label, sub in (
                ("BSEP (ABCB11) Inhibition — AOP 27", dili_rep.bsep_inhibition),
                ("Nrf2 / ARE Oxidative Stress — AOP 220", dili_rep.nrf2_oxidative_stress),
                ("Mitochondrial Dysfunction — AOP 273", dili_rep.mitochondrial_toxicity),
            ):
                if sub is not None:
                    aop_sub_rows.append(
                        {
                            "Liver AOP Pathway": label,
                            "Risk": _risk_badge(sub.risk_level),
                            "Score / Prob": _fmt_prob(sub.probability) if sub.probability is not None else "Rule/Heuristic",
                            "Notes": "; ".join(sub.evidence_notes[:2]) if sub.evidence_notes else "—",
                        }
                    )
            if aop_sub_rows:
                st.dataframe(pd.DataFrame(aop_sub_rows), width="stretch", hide_index=True)

            rm_alerts = dili_rep.reactive_metabolite_alerts or []
            st.markdown(
                f"**Reactive Metabolite Alerts:** `{len(rm_alerts)}`"
                + (
                    " — " + ", ".join(str(a.get("name") or a.get("alert_id") or a) for a in rm_alerts[:5])
                    if rm_alerts
                    else " (none triggered)"
                )
            )
            st.warning(
                "⚠️ **DILI Sensitivity Guardrail**: Structure-only DILI models achieve only **~55–65% external sensitivity** "
                "and cannot predict immune-mediated idiosyncratic DILI or HLA genetic susceptibility; a negative score does "
                "NOT rule out clinical hepatotoxicity (`wiki/dili-hepatotoxicity.md`)."
            )

    # 3. Mutagenicity (AMES)
    with st.expander("🧬 3. Mutagenicity (AMES — ICH M7 Two-System Consensus)", expanded=True):
        if ames_rep is None:
            st.info("AMES assessment unavailable.")
        else:
            ames_man = _manifest_endpoint(manifest, "ames")
            ad_status, max_tc = _ad_label_and_tc(ames_rep.ad_result)
            a1, a2, a3, a4 = st.columns(4)
            a1.metric("ICH M7 Consensus", _risk_badge(ames_rep.ich_m7_consensus))
            a2.metric("Statistical QSAR Prob", _fmt_prob(ames_rep.probability))
            a3.metric("3D Planarity (PBF / Spherocity)", f"{_fmt_float(ames_rep.planarity_pbf, 3)} / {_fmt_float(ames_rep.spherocity_index, 3)}")
            a4.metric("Dual-Axis AD", f"{ad_status} (maxTC={max_tc})")

            st.caption(
                f"Manifest Provenance (`ames`): Scaffold `{_format_split_metric(ames_man, 'scaffold', 'classification')}` | "
                f"Structural-Frontier `{_format_split_metric(ames_man, 'frontier', 'classification')}`"
            )

            tox_alerts = ames_rep.toxicophore_alerts or []
            if tox_alerts:
                st.dataframe(
                    pd.DataFrame(
                        [
                            {
                                "Alert": a.get("name", a.get("alert_id", "Alert")),
                                "Mechanism": a.get("mechanism", a.get("description", "")),
                                "Matches": a.get("match_count", 1),
                            }
                            for a in tox_alerts
                        ]
                    ),
                    width="stretch",
                    hide_index=True,
                )
            else:
                st.markdown("- No active Kazius (2005) mutagenic toxicophore alerts triggered.")

            if ames_rep.steric_detoxification_exceptions:
                for exc in ames_rep.steric_detoxification_exceptions:
                    st.info(f"🛡️ *Ortho*-Steric Detoxification Exception: {exc}")

            st.warning(
                "⚠️ **ICH M7 / OECD TG 471 Scope Guardrail**: Ames bacterial reverse mutation (~85% inter-lab "
                "reproducibility ceiling; no strain/S9 metadata in TDC) detects point/gene mutations only and does "
                "**NOT cover clastogenicity (chromosomal aberrations) or aneugenicity** (`wiki/mutagenicity-ames-and-toxicophores.md`)."
            )

    # 4. Acute Oral Toxicity (LD50 / UN GHS)
    with st.expander("☠️ 4. Acute Oral Toxicity (Rodent LD50 & UN GHS Rev. 10 Classes I–VI)", expanded=True):
        if acute_rep is None:
            st.info("Acute LD50 assessment unavailable.")
        else:
            ld_man = _manifest_endpoint(manifest, "ld50_zhu")
            ad_status, max_tc = _ad_label_and_tc(acute_rep.ad_result)
            ac1, ac2, ac3, ac4 = st.columns(4)
            ac1.metric(
                "Predicted Oral LD50",
                _fmt_float(acute_rep.predicted_ld50_mg_kg, 1, " mg/kg"),
            )
            ac2.metric(
                "-log10(mol/kg)",
                _fmt_float(acute_rep.predicted_log_ld50, 3),
            )
            ac3.metric(
                "UN GHS Class",
                f"Class {acute_rep.ghs_class}" if acute_rep.ghs_class is not None else "N/A",
            )
            ac4.metric("Dual-Axis AD", f"{ad_status} (maxTC={max_tc})")

            if acute_rep.ghs_label:
                st.markdown(f"**GHS Classification:** {acute_rep.ghs_label}")
            if acute_rep.who_highly_toxic_flag:
                st.error(
                    "🚨 **WHO Highly Toxic Alert (`LD50 < 5 mg/kg`)**: Extreme acute oral hazard — special safety controls required."
                )

            st.caption(
                f"Manifest Provenance (`ld50_zhu`): Scaffold `{_format_split_metric(ld_man, 'scaffold', 'regression')}` | "
                f"Structural-Frontier `{_format_split_metric(ld_man, 'frontier', 'regression')}`"
            )

            analogs = acute_rep.top3_analogs or []
            if analogs:
                st.markdown("**Top-3 Nearest Training Analogs (Read-Across):**")
                st.dataframe(
                    pd.DataFrame(
                        [
                            {
                                "Rank": a.get("rank", idx + 1),
                                "Tanimoto": _fmt_float(a.get("tanimoto"), 3),
                                "LD50 (mg/kg)": _fmt_float(a.get("ld50_mg_kg"), 1),
                                "GHS Class": a.get("ghs_class", "N/A"),
                                "InChIKey": a.get("inchikey", ""),
                                "SMILES": a.get("smiles", ""),
                            }
                            for idx, a in enumerate(analogs[:3])
                        ]
                    ),
                    width="stretch",
                    hide_index=True,
                )

            st.info(
                "ℹ️ **Rodent LD50 Uncertainty Caveat**: Experimental rodent oral LD50 models exhibit a typical "
                "external **R² ~ 0.60–0.65** ceiling and substantial cross-species extrapolation uncertainty to humans; "
                "always review the Top-3 training analogs and Dual-Axis AD (`wiki/acute-toxicity-ld50-ghs-and-protox.md`)."
            )

    # 5. Pathway / AOP (Tox21 12 Pathways)
    with st.expander("🧫 5. Pathway / OECD AOP Screening (Tox21 12 Pathways: 7 NR + 5 SR)", expanded=True):
        if aop_rep is None:
            st.info("Tox21 / AOP assessment unavailable.")
        else:
            tox_man = _manifest_endpoint(manifest, "tox21")
            p1, p2, p3 = st.columns(3)
            p1.metric("Active Nuclear Receptor (NR / 7)", str(aop_rep.active_nr_count))
            p2.metric("Active Stress Response (SR / 5)", str(aop_rep.active_sr_count))
            p3.metric("Pathway Risk", _risk_badge(aop_rep.risk_level))

            tox_fig = build_tox21_bar_figure(aop_rep)
            st.plotly_chart(tox_fig, width="stretch", key="tab4_tox21_chart")

            st.caption(
                f"Manifest Provenance (`tox21` macro-avg): Scaffold `{_format_split_metric(tox_man, 'scaffold', 'classification')}` | "
                f"Structural-Frontier `{_format_split_metric(tox_man, 'frontier', 'classification')}`"
            )

            if aop_rep.mie_hits:
                st.markdown("**Active MIE Hits & Linked OECD AOP Chains:**")
                st.dataframe(
                    pd.DataFrame(
                        [
                            {
                                "Assay": h.get("assay", ""),
                                "Group": h.get("group", ""),
                                "Prob": _fmt_prob(h.get("probability")),
                                "AOP ID": h.get("aop_id", ""),
                                "MIE": h.get("mie", ""),
                                "Adverse Outcome (AO)": h.get("adverse_outcome", ""),
                            }
                            for h in aop_rep.mie_hits
                        ]
                    ),
                    width="stretch",
                    hide_index=True,
                )
            else:
                st.markdown("- No active Tox21 MIE hits predicted above assay thresholds.")

            st.warning(
                "⚠️ **Mandatory AOP Non-Apical Guardrail**: "
                "*MIE/Tox21 activation or structural alerts alone do NOT guarantee an in vivo apical adverse outcome.* "
                "Interpret in vitro pathway hits alongside toxicokinetics, exposure, and orthogonal apical data (`wiki/adverse-outcome-pathways-aop.md`)."
            )

    # 6. Clinical Toxicity (ClinTox / PrOCTOR) & Nephro/Neuro Mechanistic Screen
    with st.expander("🏥 6. Clinical Toxicity (ClinTox / PrOCTOR) & Nephro/Neuro Mechanistic Screen", expanded=True):
        ct_man = _manifest_endpoint(manifest, "clintox")
        ct_scaf_m = ((ct_man.get("metrics") or {}).get("scaffold") or {})
        ct_front_m = ((ct_man.get("metrics") or {}).get("frontier") or {})
        scaf_mcc = ct_scaf_m.get("mcc")
        front_mcc = ct_front_m.get("mcc")
        scaf_txt = _format_split_metric(ct_man, "scaffold", "classification")
        front_txt = _format_split_metric(ct_man, "frontier", "classification")

        if clintox_rep is not None:
            ad_status, max_tc = _ad_label_and_tc(clintox_rep.ad_result)
            ct1, ct2, ct3 = st.columns(3)
            ct1.metric("ClinTox Probability", _fmt_prob(clintox_rep.clintox_probability))
            ct2.metric("ClinTox Risk", _risk_badge(clintox_rep.risk_level))
            ct3.metric("Dual-Axis AD", f"{ad_status} (maxTC={max_tc})")

        mcc_detail = (
            f"Scaffold MCC=`{float(scaf_mcc):.3f}` ({scaf_txt}); "
            f"Structural-Frontier MCC=`{float(front_mcc):.3f}` ({front_txt})"
            if (scaf_mcc is not None and front_mcc is not None)
            else f"Scaffold `{scaf_txt}`; Frontier `{front_txt}`"
        )
        st.warning(
            "⚠️ **ClinTox Provenance & Target-Biology (`PrOCTOR` / SIDER 4) Guardrail**: "
            f"Structure-only ClinTox models show near-zero imbalanced MCC in offline validation ({mcc_detail}), "
            "and structure-only drug-likeness rules fail to predict clinical trial toxicity (**QED AUROC = 0.581**, "
            "p = 0.1069; Lipinski specificity = 0.27). Peak clinical safety prediction requires target-biology "
            "features (**PrOCTOR** GTEx tissue expression, network connectivity, ExAC LoF: AUROC `0.8263`) paired "
            "with SIDER 4 post-marketing ADR context and therapeutic indication tolerance (`wiki/clinical-toxicity-clintox-and-sider.md`)."
        )

        # Nephro / Neuro Mechanistic Screen
        st.markdown("##### 🧠🫘 Nephrotoxicity & Neurotoxicity Screen — *Mechanistic / MIE Rule-Based Screen (not apical in vivo proof)*")
        nn_res = _get_nephro_neuro_dict(report)
        if nn_res:
            nephro = nn_res.get("nephrotoxicity") or {}
            neuro = nn_res.get("neurotoxicity") or {}
            nn1, nn2, nn3 = st.columns(3)
            nn1.metric("Nephrotoxicity (Mechanistic)", _risk_badge(nephro.get("risk_level", "Unknown")))
            nn2.metric("Neurotoxicity (Mechanistic)", _risk_badge(neuro.get("risk_level", "Unknown")))
            bbb_val = neuro.get("bbb_permeant")
            nn3.metric(
                "CNS / BBB Exposure Context",
                "BBB+ (Permeant)" if bbb_val is True else ("BBB- (Peripheral)" if bbb_val is False else "Unknown"),
            )
            all_nn_alerts = [
                {
                    "Organ": "Nephrotoxicity",
                    "Alert": a.get("name", a.get("alert_id", "")),
                    "Mechanism": a.get("mechanism", ""),
                }
                for a in (nephro.get("alerts") or [])
            ] + [
                {
                    "Organ": "Neurotoxicity",
                    "Alert": a.get("name", a.get("alert_id", "")),
                    "Mechanism": a.get("mechanism", ""),
                }
                for a in (neuro.get("alerts") or [])
            ]
            if all_nn_alerts:
                st.dataframe(pd.DataFrame(all_nn_alerts), width="stretch", hide_index=True)
            else:
                st.markdown("- No mechanistic nephrotoxicity or neurotoxicity structural/MIE alerts triggered.")
            st.caption(
                f"Evidence Level: **`{nn_res.get('evidence_level', 'Mechanistic / MIE Rule-Based Screen (not apical in vivo proof)')}`**. "
                f"{nn_res.get('caveat', 'Mechanistic / MIE rule-based screen only — NOT apical in vivo proof.')}"
            )
        else:
            st.info("Mechanistic nephrotoxicity/neurotoxicity screen unavailable.")


def _get_nephro_neuro_dict(report: Tab4Report) -> Dict[str, Any]:
    """Retrieve nephro/neuro mechanistic screen result using safety.pipeline helper."""
    if report.curated_molecule is None or not report.curated_molecule.is_valid:
        return {}
    try:
        return safety_pipeline.get_nephro_neuro_screen(
            report.curated_molecule,
            admet_report=report.admet_report,
            aop_report=report.aop_tox21_report,
        )
    except Exception:
        return {}


# ---------------------------------------------------------------------------
# Sub-Tab 4: Off-Target Safety44, SIDER 4 & DDI
# ---------------------------------------------------------------------------


def _render_subtab_offtarget(report: Tab4Report) -> None:
    off_rep: Optional[OffTargetReport] = report.off_target_report
    clintox_rep: Optional[ClinToxReport] = report.clintox_report

    if off_rep is None:
        st.info("ℹ️ Off-target Safety44, SIDER 4, and DDI profiling unavailable.")
        return

    # 1. Bowes Safety44 Panel
    st.markdown("##### 🎯 Bowes Safety44 Secondary Pharmacology Panel (Multi-FP SEA + Morgan2 maxTC)")
    o1, o2, o3, o4 = st.columns(4)
    o1.metric("Bowes Promiscuity Index", f"{off_rep.promiscuity_index_pct:.1f}%")
    o2.metric("Promiscuity Tier", _risk_badge(off_rep.promiscuity_tier))
    o3.metric("Overall maxTC (Morgan2)", _fmt_float(off_rep.max_tc_overall, 3))
    o4.metric("Safety44 Hits Screened", str(len(off_rep.safety44_hits or [])))

    heatmap_fig = build_safety44_heatmap_figure(off_rep)
    st.plotly_chart(heatmap_fig, width="stretch", key="tab4_safety44_heatmap")

    hits = list(off_rep.safety44_hits or off_rep.hits or [])
    if hits:
        hit_rows: List[Dict[str, Any]] = []
        for h in hits:
            is_low_conf = bool(h.low_confidence_flag or float(h.max_tc_morgan2) < 0.33)
            conf_display = (
                f"🟠 Low-Confidence / Unreliable (< 0.33)"
                if is_low_conf
                else (
                    f"🟢 High ({h.confidence_tier})"
                    if str(h.confidence_tier).lower() == "high"
                    else f"🟡 {h.confidence_tier}"
                )
            )
            hit_rows.append(
                {
                    "Gene": h.gene_symbol or h.target_name,
                    "Target": h.target_name,
                    "Class": h.target_class,
                    "SEA P-value": f"{h.sea_p_value:.2e}" if h.sea_p_value is not None else "N/A",
                    "Multi-FP Votes": f"{h.sea_votes}/{h.sea_total_fps or 3}",
                    "Morgan2 maxTC": round(float(h.max_tc_morgan2), 3),
                    "Confidence Tier": conf_display,
                    "Clinical ADR Liability": h.safety_implication or "—",
                }
            )
        st.dataframe(pd.DataFrame(hit_rows), width="stretch", hide_index=True)
    else:
        st.info("No Safety44 off-target hits returned (verify `safety44_reference.joblib` is present).")

    st.info(
        "ℹ️ **Safety44 Mandatory Disclaimers**: "
        "(1) **Agonism vs. Antagonism Limitation**: 2D ligand-similarity SEA predicts target binding association only and "
        "cannot distinguish functional agonism, antagonism, or inverse agonism. "
        "(2) **~1.5% Genome Coverage**: The Bowes Safety44 panel covers only ~1.5% of the druggable human proteome; "
        "absence of hits does NOT guarantee proteome-wide selectivity. Predictions with **Morgan2 maxTC < 0.33** are "
        "explicitly flagged as **Low-Confidence / Unreliable** (`wiki/off-target-prediction-sea-and-safety44.md`)."
    )

    # 2. SIDER 4 Post-Marketing ADR Profile (27 MedDRA SOCs)
    st.markdown("##### 💊 SIDER 4 Post-Marketing Adverse Event Profile (27 MedDRA SOCs)")
    sider_drug = clintox_rep.sider_matched_drug if clintox_rep is not None else None
    sider_adrs = list(clintox_rep.sider_adrs or []) if clintox_rep is not None else []

    if sider_drug:
        st.markdown(f"**Nearest Marketed Drug (SIDER 4):** `{sider_drug}`")
    if sider_adrs:
        sider_rows = [
            {
                "MedDRA System Organ Class (SOC)": r.get("soc", ""),
                "Similarity Score": _fmt_float(r.get("sider_similarity_score"), 3),
                "Neighbor Support": f"{r.get('sider_neighbor_count', 0)}/{r.get('top_k', 5)}",
                "Safety44 Linked Genes": ", ".join(r.get("safety44_linked_genes") or []) or "—",
                "Combined Score": _fmt_float(r.get("combined_score"), 3),
                "Confidence": r.get("confidence_tier", "N/A"),
            }
            for r in sider_adrs[:15]
        ]
        st.dataframe(pd.DataFrame(sider_rows), width="stretch", hide_index=True)
    else:
        st.caption("No SIDER 4 MedDRA SOC associations mapped for this compound.")

    st.warning(
        "⚠️ **SIDER 4 Caveats**: **61%** of SIDER 4 drug-ADR pairs lack quantitative reporting frequency data "
        "(only 39% have frequencies), only **19%** of frequency-annotated pairs include placebo-controlled comparisons, "
        "and FDA package inserts / Phase IV spontaneous reports suffer from reporting bias and concomitant-drug confounding "
        "(`wiki/clinical-toxicity-clintox-and-sider.md`)."
    )

    # 3. Tier-1 PK (CYP450) & PD (Safety44) DDI Alerts
    st.markdown("##### ⚡ Tier-1 Pharmacokinetic (CYP450) & Pharmacodynamic (Safety44) DDI Alerts")
    d_left, d_right = st.columns(2)

    with d_left:
        with st.container(border=True):
            cyp_alerts = list(off_rep.cyp_ddi_alerts or [])
            st.markdown(f"**PK / CYP450 DDI Alerts ({len(cyp_alerts)})**")
            if cyp_alerts:
                for al in cyp_alerts:
                    st.markdown(
                        f"- {_risk_badge(al.get('severity', 'Moderate'))} **{al.get('isoform', 'CYP')}** "
                        f"(p={_fmt_prob(al.get('probability'))}): {al.get('clinical_consequence', al.get('alert_message', ''))}"
                    )
            else:
                st.markdown("- No Tier-1 CYP450 inhibition DDI alerts triggered.")

    with d_right:
        with st.container(border=True):
            pd_alerts = list(off_rep.pd_ddi_collisions or [])
            st.markdown(f"**PD / Safety44 DDI Collisions ({len(pd_alerts)})**")
            if pd_alerts:
                for col in pd_alerts:
                    st.markdown(
                        f"- {_risk_badge(col.get('severity', 'Moderate'))} **{col.get('gene_symbol', 'Target')}**: "
                        f"{col.get('clinical_consequence', col.get('alert_message', ''))}"
                    )
            else:
                st.markdown("- No Tier-1 Safety44 pharmacodynamic DDI collisions triggered.")

    cold_start_msg = (
        off_rep.ddi_cold_start_warning
        or (
            "DDI Cold-Start Uncertainty (CSK-DDI Benchmark): Even state-of-the-art knowledge-graph DDI models "
            "drop to **50.3% Macro-F1 in S1** (one unseen drug) and **23.8% Macro-F1 in S2** (both drugs unseen), "
            "with high false-negative rates on long-tail DDI classes (<= 50 training pairs). Rely on Tier-1 mechanistic "
            "CYP450 PK and Safety44 PD alerts for novel scaffolds (`wiki/drug-drug-interaction-prediction.md`)."
        )
    )
    st.warning(f"⚠️ **CSK-DDI Cold-Start Uncertainty Warning**: {cold_start_msg}")


# ---------------------------------------------------------------------------
# Export Bar (PDF Report & JSON Bundle)
# ---------------------------------------------------------------------------


def _render_export_bar(report: Tab4Report, manifest: Dict[str, Any]) -> None:
    st.markdown("---")
    with st.container(border=True):
        st.markdown("#### 📥 Export Tab 4 Comprehensive Safety & Pocket Report")
        ctx = report.input_context
        pdb_slug = (ctx.pdb_id if ctx is not None and ctx.pdb_id else "target").replace(" ", "_")
        lig_slug = (ctx.ligand_name if ctx is not None and ctx.ligand_name else "ligand").replace(" ", "_")
        base_fname = f"BioImpact_Tab4_Safety_{pdb_slug}_{lig_slug}"

        e_col1, e_col2 = st.columns(2)

        with e_col1:
            report_payload = report.to_dict()
            report_payload["training_manifest"] = manifest
            report_payload["nephro_neuro"] = _get_nephro_neuro_dict(report)
            if report.clintox_report is not None:
                report_payload["sider_summary"] = {
                    "matched_drug": report.clintox_report.sider_matched_drug,
                    "predicted_socs": list(report.clintox_report.sider_adrs or []),
                }

            pdf_bytes: Optional[bytes] = None
            pdf_error: Optional[str] = None
            try:
                plots = build_pdf_summary_charts(report)
                screenshots = list(st.session_state.get("safety_screenshots") or [])
                pdf_bytes = build_safety_pdf(
                    report_payload,
                    plots=plots,
                    screenshots=screenshots,
                )
            except Exception as exc:
                pdf_error = str(exc)

            if pdf_bytes:
                st.download_button(
                    label="📄 Download Tab 4 PDF Report",
                    data=pdf_bytes,
                    file_name=f"{base_fname}.pdf",
                    mime="application/pdf",
                    width="stretch",
                    key="tab4_download_pdf",
                )
            else:
                st.error(f"Unable to assemble Tab 4 PDF report: {pdf_error or 'Unknown error'}")

        with e_col2:
            json_str = json.dumps(report.to_dict(), indent=2, default=str)
            st.download_button(
                label="📦 Download Tab 4 JSON Bundle",
                data=json_str.encode("utf-8"),
                file_name=f"{base_fname}.json",
                mime="application/json",
                width="stretch",
                key="tab4_download_json",
            )


# ---------------------------------------------------------------------------
# Main Tab 4 Entrypoint
# ---------------------------------------------------------------------------


def render_safety_tab() -> None:
    """Render Bio-Impact Analyzer Tab 4: Functional Pocket, QSAR/ADMET, Toxicity & Safety."""
    st.subheader("🛡️ Tab 4: Functional Pocket Classification, QSAR/ADMET & Comprehensive Safety")
    st.caption(
        "Integrated post-docking scientific decision engine answering whether a ligand binds an "
        "orthosteric, allosteric, cryptic, or inert pocket — paired with OECD-compliant QSAR/ADMET, "
        "Dual-Axis Applicability Domain, multi-endpoint toxicity, Safety44 off-target, and DDI profiling."
    )

    # Ensure Tab 4 session state keys exist even if invoked standalone in tests
    if "safety_screenshots" not in st.session_state:
        st.session_state["safety_screenshots"] = []
    if "current_tab4_result" not in st.session_state:
        st.session_state["current_tab4_result"] = None

    # 1. Actionable Missing-Model Banner
    _render_missing_models_banner()

    # 2. Context Selector & Run CTA
    run_request = _render_context_selector()
    if run_request is not None:
        ctx, allow_online = run_request
        has_receptor = bool((ctx.receptor_pdb_text or "").strip() or ctx.receptor_pdb_path)
        with st.spinner("Running Functional Pocket, QSAR/ADMET, Toxicity & Safety44 analysis..."):
            report = safety_pipeline.run_tab4_analysis(
                ctx,
                enable_online_annotation=allow_online,
                run_pockets=has_receptor,
            )
            st.session_state["current_tab4_result"] = report
            st.session_state["tab4_input_fingerprint"] = _compute_input_fingerprint(ctx, allow_online)
        st.success(f"✅ Tab 4 Comprehensive Safety & Pocket Analysis completed in {report.runtime_ms:.1f} ms.")

    # 3. Render cached or injected Tab4Report
    report = st.session_state.get("current_tab4_result")
    if not isinstance(report, Tab4Report):
        return

    manifest = safety_pipeline.load_training_manifest()

    # 4. Executive Decision KPI Cards + Synthesis Box
    _render_executive_summary(report)

    # 5. Four Structured Sub-Tabs
    sub_pockets, sub_admet, sub_tox, sub_offtarget = st.tabs(
        [
            "🎯 Functional Pocket & 3D Map",
            "🧪 QSAR Curation & ADMET",
            "☣️ Comprehensive Toxicity",
            "🎯 Off-Target Safety44, SIDER 4 & DDI",
        ]
    )

    with sub_pockets:
        _render_subtab_pockets(report)

    with sub_admet:
        _render_subtab_admet(report, manifest)

    with sub_tox:
        _render_subtab_toxicity(report, manifest)

    with sub_offtarget:
        _render_subtab_offtarget(report)

    # 6. Export Bar
    _render_export_bar(report, manifest)


__all__ = ["render_safety_tab"]
