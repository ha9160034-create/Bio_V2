"""Interactive 3D, Plotly, 2D SVG, and Pure-Pillow PDF Chart Visualizations for Tab 4.

Provides:
- ``POCKET_CLASS_COLORS`` canonical functional pocket color palette
- ``build_pocket_3d_html``: py3Dmol 3D pocket & docked-pose visualization compatible
  with ``components.mol3d_viewer.render_3d_viewer`` hover screenshot capture
- ``build_bioavailability_radar_figure``: SwissADME 6-axis Bioavailability Radar (Plotly)
- ``build_boiled_egg_figure``: Daina & Zoete (2016) BOILED-Egg HIA/BBB + P-gp overlay (Plotly)
- ``build_tox21_bar_figure``: 12-assay Tox21 bar chart grouped 7 NR vs 5 SR + AOP caveat (Plotly)
- ``build_safety44_heatmap_figure``: Safety44 target-class matrix with SEA votes, Morgan2 maxTC,
  and explicit ``< 0.33`` Low-Confidence annotations (Plotly)
- ``generate_2d_mol_svg``: RDKit 2D SVG molecular depiction
- ``build_pdf_summary_charts``: Pure-Pillow high-DPI PNG charts for Tab 4 PDF export

Wiki Traceability:
- wiki/binding-site-detection.md
- wiki/fpocket-and-mdpocket.md
- wiki/pocket-druggability.md
- wiki/daina-2017-swissadme.md
- wiki/admet-prediction-platforms.md
- wiki/adverse-outcome-pathways-aop.md
- wiki/off-target-prediction-sea-and-safety44.md
- wiki/bowes-2012-safety44-profiling.md
- wiki/target-prediction-similarity-ml-2020.md
"""

from __future__ import annotations

import io
import math
import os
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple, Union

import numpy as np
import plotly.graph_objects as go
import py3Dmol
from PIL import Image, ImageDraw, ImageFont
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

from safety.schemas import (
    ADMETReport,
    AOPTox21Report,
    OffTargetReport,
    PocketCandidate,
    Tab4Report,
)
from toxicity.acute_aop_clinical import TOX21_NR_ASSAYS, TOX21_SR_ASSAYS

# ---------------------------------------------------------------------------
# Canonical Functional Pocket Color Palette
# ---------------------------------------------------------------------------

POCKET_CLASS_COLORS: Dict[str, str] = {
    "Orthosteric (Active Site)": "#10B981",          # Emerald
    "Allosteric (Regulatory Site)": "#3B82F6",       # Royal Blue
    "Cryptic (MD-Induced)": "#A855F7",               # Purple
    "Inert / Low-Druggability Cavity": "#94A3B8",    # Slate
}

# Exact Daina & Zoete (2016) BOILED-Egg ellipse parameters (TPSA [A^2], WLOGP)
# matching admet/rules.py and wiki/daina-2017-swissadme.md
_BOILED_EGG_WHITE = {
    "cx": 71.051,
    "cy": 2.292,
    "a": 142.081 / 2.0,
    "b": 8.740 / 2.0,
    "angle_rad": math.radians(-1.031325),
}
_BOILED_EGG_YOLK = {
    "cx": 38.117,
    "cy": 3.177,
    "a": 82.061 / 2.0,
    "b": 5.557 / 2.0,
    "angle_rad": math.radians(-0.171887),
}


# ---------------------------------------------------------------------------
# Internal Helpers (Dataclass/Dict Extraction & Ellipse Geometry)
# ---------------------------------------------------------------------------


def _get_field(obj: Any, key: str, default: Any = None) -> Any:
    if obj is None:
        return default
    if isinstance(obj, Mapping):
        return obj.get(key, default)
    return getattr(obj, key, default)


def _ellipse_points(
    params: Dict[str, float],
    n_pts: int = 180,
) -> Tuple[np.ndarray, np.ndarray]:
    """Generate closed (x=TPSA, y=WLOGP) contour coordinates for a rotated ellipse."""
    theta = np.linspace(0.0, 2.0 * math.pi, n_pts, endpoint=True)
    u = params["a"] * np.cos(theta)
    v = params["b"] * np.sin(theta)
    cos_t = math.cos(params["angle_rad"])
    sin_t = math.sin(params["angle_rad"])
    x = params["cx"] + u * cos_t - v * sin_t
    y = params["cy"] + u * sin_t + v * cos_t
    return x, y


def _group_residues_by_chain(residues: Sequence[str]) -> Dict[str, List[int]]:
    """Parse residue keys like 'A:721' or '721' into {chain: [int_resseq, ...]}."""
    by_chain: Dict[str, List[int]] = {}
    for item in residues or []:
        tok = str(item).strip()
        if not tok:
            continue
        if ":" in tok:
            ch, rnum_str = tok.split(":", 1)
            ch = ch.strip().upper()
        else:
            ch, rnum_str = "", tok
        # Strip non-digit suffix/prefix if any (e.g. 'LYS721' -> '721')
        digits = "".join(c for c in rnum_str if c.isdigit() or c == "-")
        if not digits:
            continue
        try:
            rnum = int(digits)
        except ValueError:
            continue
        by_chain.setdefault(ch, []).append(rnum)
    for ch in list(by_chain.keys()):
        by_chain[ch] = sorted(set(by_chain[ch]))
    return by_chain


def _normalize_radar_axes(
    admet_report: Optional[Union[ADMETReport, Mapping[str, Any]]],
) -> Tuple[List[str], List[float], List[str], List[bool]]:
    """Compute normalized [0..1.35] radii for the 6 SwissADME Bioavailability Radar axes.

    Optimal zone sits cleanly inside [0.35, 1.00] (or [0.00, 1.00] for one-sided axes
    like FLEX and INSOLU) so any violation spikes visibly outside r = 1.0 or inside r = 0.35.
    """
    physchem = _get_field(admet_report, "physchem", {}) or {}
    wlogp = float(physchem.get("wlogp", 0.0) or 0.0)
    mw = float(physchem.get("mw", 0.0) or 0.0)
    tpsa = float(physchem.get("tpsa", 0.0) or 0.0)
    esol = float(
        _get_field(admet_report, "esol_log_s", physchem.get("esol_log_s", 0.0)) or 0.0
    )
    fsp3 = float(physchem.get("fsp3", 0.0) or 0.0)
    rotb = float(physchem.get("rotatable_bonds", 0) or 0)

    def _map_two_sided(val: float, lo: float, hi: float) -> float:
        span = max(1e-6, hi - lo)
        if lo <= val <= hi:
            return 0.35 + 0.65 * ((val - lo) / span)
        if val < lo:
            return max(0.08, 0.35 - 0.27 * ((lo - val) / span))
        return min(1.35, 1.0 + 0.35 * ((val - hi) / span))

    def _map_upper_only(val: float, hi: float) -> float:
        v = max(0.0, val)
        if v <= hi:
            return 0.35 + 0.65 * (v / max(1e-6, hi))
        return min(1.35, 1.0 + 0.35 * ((v - hi) / max(1e-6, hi)))

    insolu_mag = max(0.0, -esol)
    axes_specs = [
        ("LIPO (WLOGP)", _map_two_sided(wlogp, -0.7, 5.0), f"WLOGP = {wlogp:.2f} (opt: -0.7 to 5.0)", -0.7 <= wlogp <= 5.0),
        ("SIZE (MW)", _map_two_sided(mw, 150.0, 500.0), f"MW = {mw:.1f} Da (opt: 150 to 500)", 150.0 <= mw <= 500.0),
        ("POLAR (TPSA)", _map_two_sided(tpsa, 20.0, 130.0), f"TPSA = {tpsa:.1f} A^2 (opt: 20 to 130)", 20.0 <= tpsa <= 130.0),
        ("INSOLU (|logS|)", _map_upper_only(insolu_mag, 6.0), f"ESOL logS = {esol:.2f} (opt: >= -6.0)", abs(esol) <= 6.0),
        ("INSATU (Fsp3)", _map_two_sided(fsp3, 0.25, 1.0), f"Fsp3 = {fsp3:.2f} (opt: >= 0.25)", fsp3 >= 0.25),
        ("FLEX (RotB)", _map_upper_only(rotb, 9.0), f"RotB = {int(round(rotb))} (opt: <= 9)", rotb <= 9.0),
    ]
    labels = [s[0] for s in axes_specs]
    radii = [round(s[1], 4) for s in axes_specs]
    hover_texts = [s[2] for s in axes_specs]
    in_range = [bool(s[3]) for s in axes_specs]
    return labels, radii, hover_texts, in_range


# ---------------------------------------------------------------------------
# 1. Interactive 3D Functional Pocket Viewer (py3Dmol)
# ---------------------------------------------------------------------------


def build_pocket_3d_html(
    receptor_pdb_text: str,
    pockets: Sequence[Union[PocketCandidate, Mapping[str, Any]]],
    pose_pdbqt: str = "",
    ref_ligand_pdb: str = "",
    selected_pocket_id: Optional[str] = None,
    show_surface: bool = True,
    surface_opacity: float = 0.22,
    show_alpha_spheres: bool = True,
    height: int = 480,
) -> str:
    """Build zero-margin py3Dmol HTML coloring pockets by canonical Tab 4 functional class.

    Compatible with ``components.mol3d_viewer.render_3d_viewer`` hover screenshot capture.
    """
    view = py3Dmol.view(width="100%", height=height)
    view.setBackgroundColor("#0F172A")

    has_receptor = bool(receptor_pdb_text and receptor_pdb_text.strip())
    if has_receptor:
        view.addModel(receptor_pdb_text, "pdb")
        view.setStyle(
            {"model": 0},
            {"cartoon": {"color": "#CBD5E1", "opacity": 0.90}},
        )

    pocket_list = list(pockets or [])

    # Determine focus pocket (explicit selected_pocket_id > docked pocket > rank 1)
    focus_pocket = None
    if selected_pocket_id:
        focus_pocket = next(
            (p for p in pocket_list if str(_get_field(p, "pocket_id", "")) == str(selected_pocket_id)),
            None,
        )
    if focus_pocket is None:
        focus_pocket = next((p for p in pocket_list if bool(_get_field(p, "is_docked_pocket", False))), None)
    if focus_pocket is None and pocket_list:
        focus_pocket = pocket_list[0]

    focus_id = str(_get_field(focus_pocket, "pocket_id", "")) if focus_pocket is not None else None

    # Render up to top 10 pockets (always preserving the focus pocket)
    pockets_to_draw: List[Any] = list(pocket_list[:10])
    if focus_pocket is not None and focus_pocket not in pockets_to_draw:
        pockets_to_draw.append(focus_pocket)

    focus_zoom_selector: Optional[Dict[str, Any]] = None

    for p in pockets_to_draw:
        pid = str(_get_field(p, "pocket_id", ""))
        func_class = str(_get_field(p, "functional_class", "Inert / Low-Druggability Cavity"))
        color = POCKET_CLASS_COLORS.get(func_class, POCKET_CLASS_COLORS["Inert / Low-Druggability Cavity"])
        is_focus = bool(focus_id and pid == focus_id)
        is_docked = bool(_get_field(p, "is_docked_pocket", False))
        emphasized = is_focus or is_docked

        residues = _get_field(p, "residues", []) or []
        by_chain = _group_residues_by_chain(residues)

        if has_receptor and by_chain:
            stick_radius = 0.28 if emphasized else 0.16
            surf_op = (
                min(0.42, float(surface_opacity) + 0.14)
                if emphasized
                else max(0.08, float(surface_opacity))
            )
            for ch, resi_list in by_chain.items():
                sel: Dict[str, Any] = {"model": 0, "resi": resi_list}
                if ch:
                    sel["chain"] = ch
                view.addStyle(
                    sel,
                    {"stick": {"color": color, "radius": stick_radius}},
                )
                if show_surface:
                    view.addSurface(
                        py3Dmol.SES if hasattr(py3Dmol, "SES") else py3Dmol.MS,
                        {"opacity": surf_op, "color": color},
                        sel,
                    )
                if is_focus and focus_zoom_selector is None:
                    focus_zoom_selector = dict(sel)

        if show_alpha_spheres:
            spheres = _get_field(p, "alpha_spheres", []) or []
            if spheres:
                max_spheres = 45 if emphasized else 18
                step = max(1, len(spheres) // max_spheres)
                sph_op = 0.62 if emphasized else 0.28
                for sph in spheres[::step][:max_spheres]:
                    if isinstance(sph, Mapping):
                        sx = float(sph.get("x", 0.0))
                        sy = float(sph.get("y", 0.0))
                        sz = float(sph.get("z", 0.0))
                        sr = float(sph.get("r", 3.5))
                    else:
                        continue
                    view.addSphere(
                        {
                            "center": {"x": sx, "y": sy, "z": sz},
                            "radius": round(max(0.35, min(0.85, sr * 0.18)), 3),
                            "color": color,
                            "opacity": sph_op,
                        }
                    )

    # Render co-crystal reference ligand (subtle silver/gray sticks)
    if ref_ligand_pdb and ref_ligand_pdb.strip():
        view.addModel(ref_ligand_pdb, "pdb")
        view.setStyle(
            {"model": -1},
            {"stick": {"colorscheme": "grayCarbon", "radius": 0.18, "opacity": 0.75}},
        )

    # Render docked pose in bright green/gold sticks
    pose_loaded = False
    if pose_pdbqt and pose_pdbqt.strip():
        view.addModel(pose_pdbqt, "pdb")
        view.setStyle(
            {"model": -1},
            {
                "stick": {"colorscheme": "greenCarbon", "radius": 0.34},
                "sphere": {"color": "#F59E0B", "radius": 0.22},
            },
        )
        pose_loaded = True

    # Zoom target: selected pocket > docked pose > whole structure
    if selected_pocket_id and focus_zoom_selector is not None:
        view.zoomTo(focus_zoom_selector)
    elif pose_loaded:
        view.zoomTo({"model": -1})
    elif focus_zoom_selector is not None:
        view.zoomTo(focus_zoom_selector)
    else:
        view.zoomTo()

    # Zero-margin CSS override matching md/ui.py for seamless mol3d_viewer iframe rendering
    style_tag = (
        "<style>"
        "html, body { margin: 0 !important; padding: 0 !important; "
        "overflow: hidden !important; width: 100% !important; height: 100% !important; } "
        "div[id^='3dmolviewer'] { overflow: hidden !important; width: 100% !important; height: 100% !important; } "
        ".tab4-pocket-legend { position: absolute; bottom: 8px; left: 8px; z-index: 999; "
        "pointer-events: none; background: rgba(15, 23, 42, 0.80); color: #F8FAFC; "
        "padding: 5px 9px; border-radius: 6px; font-size: 11px; "
        "font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, sans-serif; "
        "display: flex; flex-wrap: wrap; gap: 8px; border: 1px solid rgba(148,163,184,0.3); } "
        ".tab4-pocket-legend span { display: inline-flex; align-items: center; gap: 4px; } "
        ".tab4-dot { width: 9px; height: 9px; border-radius: 50%; display: inline-block; }"
        "</style>"
    )
    legend_html = (
        "<div class='tab4-pocket-legend'>"
        f"<span><i class='tab4-dot' style='background:{POCKET_CLASS_COLORS['Orthosteric (Active Site)']};'></i>Orthosteric</span>"
        f"<span><i class='tab4-dot' style='background:{POCKET_CLASS_COLORS['Allosteric (Regulatory Site)']};'></i>Allosteric</span>"
        f"<span><i class='tab4-dot' style='background:{POCKET_CLASS_COLORS['Cryptic (MD-Induced)']};'></i>Cryptic (MD)</span>"
        f"<span><i class='tab4-dot' style='background:{POCKET_CLASS_COLORS['Inert / Low-Druggability Cavity']};'></i>Inert</span>"
        "</div>"
    )
    view.startjs = style_tag + view.startjs
    return view._make_html() + legend_html


# ---------------------------------------------------------------------------
# 2. Plotly Bioavailability Radar (SwissADME Optimal Pink Zone)
# ---------------------------------------------------------------------------


def build_bioavailability_radar_figure(
    admet_report: Optional[Union[ADMETReport, Mapping[str, Any]]],
) -> go.Figure:
    """Build SwissADME 6-axis Bioavailability Radar Plotly figure with optimal pink zone."""
    fig = go.Figure()
    physchem = _get_field(admet_report, "physchem", {}) or {}
    if not physchem:
        fig.add_annotation(
            text="No physicochemical descriptors available for Bioavailability Radar.",
            xref="paper",
            yref="paper",
            x=0.5,
            y=0.5,
            showarrow=False,
        )
        fig.update_layout(height=340, margin=dict(l=30, r=30, t=45, b=30))
        return fig

    labels, radii, hover_texts, in_range = _normalize_radar_axes(admet_report)
    theta_closed = labels + [labels[0]]
    upper_closed = [1.0] * len(theta_closed)
    lower_closed = [0.35] * len(theta_closed)
    mol_closed = radii + [radii[0]]
    hover_closed = [
        f"{h} — {'In Optimal Zone' if ok else 'Out of Optimal Zone'}"
        for h, ok in zip(hover_texts, in_range)
    ]
    hover_closed.append(hover_closed[0])

    # Optimal upper boundary (pink zone)
    fig.add_trace(
        go.Scatterpolar(
            r=upper_closed,
            theta=theta_closed,
            fill="toself",
            fillcolor="rgba(244, 114, 182, 0.24)",
            line=dict(color="#EC4899", width=1.8),
            name="Optimal Zone (Upper)",
            hoverinfo="skip",
        )
    )
    # Optimal lower inner ring (dashed pink)
    fig.add_trace(
        go.Scatterpolar(
            r=lower_closed,
            theta=theta_closed,
            mode="lines",
            line=dict(color="#F472B6", width=1.2, dash="dot"),
            name="Optimal Zone (Lower)",
            hoverinfo="skip",
        )
    )
    # Query molecule polygon
    fig.add_trace(
        go.Scatterpolar(
            r=mol_closed,
            theta=theta_closed,
            fill="toself",
            fillcolor="rgba(37, 99, 235, 0.22)",
            line=dict(color="#2563EB", width=2.5),
            marker=dict(
                size=7,
                color=[
                    "#10B981" if ok else "#EF4444"
                    for ok in (in_range + [in_range[0]])
                ],
                line=dict(color="#FFFFFF", width=1),
            ),
            text=hover_closed,
            hovertemplate="%{theta}<br>%{text}<extra></extra>",
            name="Query Molecule",
        )
    )

    fig.update_layout(
        title=dict(text="Bioavailability Radar (SwissADME Optimal Zone)", x=0.5, font=dict(size=14)),
        polar=dict(
            radialaxis=dict(
                visible=True,
                range=[0.0, 1.4],
                showticklabels=False,
                gridcolor="rgba(148, 163, 184, 0.35)",
            ),
            angularaxis=dict(
                gridcolor="rgba(148, 163, 184, 0.35)",
                tickfont=dict(size=11),
            ),
            bgcolor="rgba(248, 250, 252, 0.6)",
        ),
        showlegend=True,
        legend=dict(orientation="h", yanchor="bottom", y=-0.18, xanchor="center", x=0.5, font=dict(size=10)),
        margin=dict(l=45, r=45, t=50, b=45),
        height=350,
    )
    return fig


# ---------------------------------------------------------------------------
# 3. Plotly BOILED-Egg (Daina & Zoete 2016 White HIA & Yolk BBB + P-gp)
# ---------------------------------------------------------------------------


def build_boiled_egg_figure(
    admet_report: Optional[Union[ADMETReport, Mapping[str, Any]]],
) -> go.Figure:
    """Build Plotly BOILED-Egg (WLOGP vs TPSA) with HIA White, BBB Yolk & P-gp color."""
    fig = go.Figure()

    wx, wy = _ellipse_points(_BOILED_EGG_WHITE)
    yx, yy = _ellipse_points(_BOILED_EGG_YOLK)

    # White (Passive HIA)
    fig.add_trace(
        go.Scatter(
            x=wx,
            y=wy,
            mode="lines",
            fill="toself",
            fillcolor="#FFFFFF",
            line=dict(color="#475569", width=1.8),
            name="White: Passive HIA",
            hoverinfo="skip",
        )
    )
    # Yolk (Passive BBB)
    fig.add_trace(
        go.Scatter(
            x=yx,
            y=yy,
            mode="lines",
            fill="toself",
            fillcolor="#FDE047",
            line=dict(color="#CA8A04", width=1.8),
            name="Yolk: Passive BBB",
            hoverinfo="skip",
        )
    )

    boiled = _get_field(admet_report, "boiled_egg", {}) or {}
    physchem = _get_field(admet_report, "physchem", {}) or {}
    tpsa = boiled.get("tpsa", physchem.get("tpsa"))
    wlogp = boiled.get("wlogp", physchem.get("wlogp"))

    x_max = 180.0
    y_min, y_max = -4.0, 8.0

    if tpsa is not None and wlogp is not None:
        tpsa_f = float(tpsa)
        wlogp_f = float(wlogp)
        x_max = max(180.0, tpsa_f + 25.0)
        y_min = min(-4.0, wlogp_f - 1.5)
        y_max = max(8.0, wlogp_f + 1.5)

        pgp_sub = boiled.get("pgp_substrate")
        pgp_prob = boiled.get("pgp_probability")
        region = str(boiled.get("region", "Unknown"))
        if pgp_sub is True:
            pt_color = "#2563EB"  # Blue: PGP+
            pgp_label = f"PGP+ (Efflux, p={pgp_prob:.2f})" if pgp_prob is not None else "PGP+ (Efflux)"
        elif pgp_sub is False:
            pt_color = "#DC2626"  # Red: PGP-
            pgp_label = f"PGP- (Non-Efflux, p={pgp_prob:.2f})" if pgp_prob is not None else "PGP- (Non-Efflux)"
        else:
            pt_color = "#64748B"  # Gray: Unknown
            pgp_label = "P-gp Unknown"

        fig.add_trace(
            go.Scatter(
                x=[tpsa_f],
                y=[wlogp_f],
                mode="markers",
                marker=dict(
                    size=14,
                    color=pt_color,
                    symbol="circle",
                    line=dict(color="#0F172A", width=2),
                ),
                name=f"Molecule ({pgp_label})",
                hovertemplate=(
                    f"<b>Query Molecule</b><br>"
                    f"TPSA: {tpsa_f:.1f} A^2<br>"
                    f"WLOGP: {wlogp_f:.2f}<br>"
                    f"Region: {region}<br>"
                    f"P-gp: {pgp_label}<extra></extra>"
                ),
            )
        )

    fig.update_layout(
        title=dict(text="BOILED-Egg (Passive HIA & BBB + P-gp Efflux)", x=0.5, font=dict(size=14)),
        xaxis=dict(
            title="TPSA (A^2)",
            range=[-10.0, x_max],
            gridcolor="rgba(148, 163, 184, 0.35)",
            zeroline=False,
        ),
        yaxis=dict(
            title="WLOGP",
            range=[y_min, y_max],
            gridcolor="rgba(148, 163, 184, 0.35)",
            zeroline=True,
            zerolinecolor="rgba(100, 116, 139, 0.4)",
        ),
        plot_bgcolor="#E2E8F0",
        showlegend=True,
        legend=dict(orientation="h", yanchor="bottom", y=-0.24, xanchor="center", x=0.5, font=dict(size=10)),
        margin=dict(l=50, r=25, t=50, b=55),
        height=350,
    )
    return fig


# ---------------------------------------------------------------------------
# 4. Plotly Tox21 12-Pathway Bar Chart (7 NR vs 5 SR + Non-Apical Caveat)
# ---------------------------------------------------------------------------


def build_tox21_bar_figure(
    aop_report: Optional[Union[AOPTox21Report, Mapping[str, Any]]],
) -> go.Figure:
    """Build horizontal Plotly bar chart of all 12 Tox21 pathways (7 NR vs 5 SR)."""
    fig = go.Figure()
    endpoints = _get_field(aop_report, "tox21_endpoints", {}) or {}

    # Display order: SR group at bottom, NR group at top (horizontal bar plots bottom->top)
    ordered_assays = list(TOX21_SR_ASSAYS) + list(TOX21_NR_ASSAYS)
    y_labels: List[str] = []
    probs: List[float] = []
    colors: List[str] = []
    texts: List[str] = []
    hovers: List[str] = []

    for assay in ordered_assays:
        group = "NR" if assay in TOX21_NR_ASSAYS else "SR"
        ep = endpoints.get(assay)
        prob = _get_field(ep, "probability", None)
        pred = _get_field(ep, "prediction", None)
        ad_res = _get_field(ep, "ad_result", None)
        ad_status = _get_field(ad_res, "ad_status", "Unknown") if ad_res is not None else "Unknown"

        y_labels.append(f"[{group}] {assay}")
        if prob is None:
            probs.append(0.0)
            colors.append("#CBD5E1")
            texts.append("N/A")
            hovers.append(f"{assay} ({group}): offline artifact unavailable")
        else:
            p_val = float(prob)
            is_act = bool(pred == 1 or p_val >= 0.5)
            probs.append(p_val)
            if group == "NR":
                colors.append("#EA580C" if is_act else "#60A5FA")
            else:
                colors.append("#DC2626" if is_act else "#A78BFA")
            texts.append(f"{p_val:.2f}{' *' if is_act else ''}")
            hovers.append(
                f"<b>{assay}</b> ({'Nuclear Receptor' if group == 'NR' else 'Stress Response'})<br>"
                f"Probability: {p_val:.3f}<br>"
                f"Call: {'Active MIE' if is_act else 'Inactive'}<br>"
                f"AD Status: {ad_status}"
            )

    fig.add_trace(
        go.Bar(
            y=y_labels,
            x=probs,
            orientation="h",
            marker=dict(color=colors, line=dict(color="#1E293B", width=0.6)),
            text=texts,
            textposition="outside",
            hovertext=hovers,
            hoverinfo="text",
            name="Tox21 Activity Probability",
        )
    )

    # 0.5 decision threshold line
    fig.add_vline(
        x=0.5,
        line_width=1.8,
        line_dash="dash",
        line_color="#EF4444",
        annotation_text="Threshold (0.50)",
        annotation_position="top right",
        annotation_font=dict(size=10, color="#DC2626"),
    )

    # Horizontal divider separating 5 SR (bottom) from 7 NR (top)
    fig.add_hline(
        y=len(TOX21_SR_ASSAYS) - 0.5,
        line_width=1.0,
        line_dash="dot",
        line_color="#64748B",
    )

    caveat = str(
        _get_field(
            aop_report,
            "caveat",
            "MIE/Tox21 activation alone does NOT guarantee an in vivo apical adverse outcome.",
        )
    )

    fig.update_layout(
        title=dict(text="Tox21 12-Pathway AOP Profile (7 NR vs 5 SR)", x=0.5, font=dict(size=14)),
        xaxis=dict(title="Predicted Activity Probability", range=[0.0, 1.15], gridcolor="rgba(148, 163, 184, 0.3)"),
        yaxis=dict(title="", automargin=True, tickfont=dict(size=11)),
        annotations=[
            dict(
                text=f"Caveat: {caveat}",
                xref="paper",
                yref="paper",
                x=0.5,
                y=-0.20,
                showarrow=False,
                font=dict(size=10, color="#B45309"),
            )
        ],
        margin=dict(l=120, r=40, t=50, b=70),
        height=420,
        showlegend=False,
    )
    return fig


# ---------------------------------------------------------------------------
# 5. Plotly Safety44 Off-Target Matrix / Heatmap
# ---------------------------------------------------------------------------


def build_safety44_heatmap_figure(
    offtarget_report: Optional[Union[OffTargetReport, Mapping[str, Any]]],
) -> go.Figure:
    """Build Safety44 target-class Plotly heatmap showing SEA votes, maxTC & <0.33 flags."""
    fig = go.Figure()
    hits = _get_field(offtarget_report, "safety44_hits", None)
    if not hits:
        hits = _get_field(offtarget_report, "hits", []) or []

    if not hits:
        fig.add_annotation(
            text="No Safety44 off-target screening hits available (offline reference missing or molecule invalid).",
            xref="paper",
            yref="paper",
            x=0.5,
            y=0.5,
            showarrow=False,
            font=dict(size=12, color="#64748B"),
        )
        fig.update_layout(
            title=dict(text="Safety44 Secondary Pharmacology Matrix", x=0.5, font=dict(size=14)),
            height=300,
            margin=dict(l=30, r=30, t=50, b=30),
        )
        return fig

    # Group by target_class, keeping highest-priority targets up to 24 rows for readability
    sorted_hits = sorted(
        list(hits),
        key=lambda h: (
            str(_get_field(h, "target_class", "Other")),
            -int(_get_field(h, "sea_votes", 0) or 0),
            -float(_get_field(h, "max_tc_morgan2", 0.0) or 0.0),
            str(_get_field(h, "gene_symbol", "")),
        ),
    )[:24]

    # Reverse so top class sits at top of heatmap
    sorted_hits = list(reversed(sorted_hits))

    y_labels: List[str] = []
    z_matrix: List[List[float]] = []
    text_matrix: List[List[str]] = []
    hover_matrix: List[List[str]] = []

    for h in sorted_hits:
        gene = str(_get_field(h, "gene_symbol", "") or _get_field(h, "target_name", "Target"))
        tname = str(_get_field(h, "target_name", gene))
        tclass = str(_get_field(h, "target_class", "Other"))
        votes = int(_get_field(h, "sea_votes", 0) or 0)
        tot_fps = int(_get_field(h, "sea_total_fps", 3) or 3)
        max_tc = float(_get_field(h, "max_tc_morgan2", 0.0) or 0.0)
        low_conf = bool(_get_field(h, "low_confidence_flag", max_tc < 0.33))
        p_val = _get_field(h, "sea_p_value", None)
        liability = str(_get_field(h, "safety_implication", ""))

        vote_frac = float(votes) / float(max(1, tot_fps))
        tc_label = f"{max_tc:.2f} [Low-Conf <0.33]" if low_conf else f"{max_tc:.2f}"
        vote_label = f"{votes}/{tot_fps} FPs" + (f" (p={p_val:.2e})" if p_val is not None else "")

        y_labels.append(f"{gene} [{tclass}]")
        z_matrix.append([max_tc, vote_frac])
        text_matrix.append([tc_label, f"{votes}/{tot_fps}"])
        hover_base = (
            f"<b>{gene}</b> — {tname}<br>"
            f"Class: {tclass}<br>"
            f"Morgan2 maxTC: {max_tc:.3f} ({'Low-Confidence < 0.33' if low_conf else 'In Similarity Tier'})<br>"
            f"Multi-FP SEA Votes: {vote_label}<br>"
            f"Clinical Liability: {liability}"
        )
        hover_matrix.append([hover_base, hover_base])

    fig.add_trace(
        go.Heatmap(
            z=z_matrix,
            x=["Morgan2 maxTC (0.33 Reliability Floor)", "Multi-FP SEA Votes (frac)"],
            y=y_labels,
            text=text_matrix,
            texttemplate="%{text}",
            textfont=dict(size=10),
            customdata=hover_matrix,
            hovertemplate="%{customdata}<extra></extra>",
            colorscale=[
                [0.0, "#F1F5F9"],
                [0.33, "#FEF08A"],
                [0.66, "#FB923C"],
                [1.0, "#DC2626"],
            ],
            zmin=0.0,
            zmax=1.0,
            colorbar=dict(title="Score", len=0.8),
        )
    )

    row_h = max(320, min(680, 120 + 24 * len(sorted_hits)))
    fig.update_layout(
        title=dict(
            text="Safety44 Secondary Pharmacology Matrix (SEA Votes & Morgan2 maxTC)",
            x=0.5,
            font=dict(size=14),
        ),
        xaxis=dict(side="top", tickfont=dict(size=11)),
        yaxis=dict(automargin=True, tickfont=dict(size=10)),
        annotations=[
            dict(
                text="Guardrail: Items annotated [Low-Conf <0.33] fall below Mathai & Kirchmair (2020) Morgan2 reliability floor (maxTC < 0.33).",
                xref="paper",
                yref="paper",
                x=0.5,
                y=-0.12,
                showarrow=False,
                font=dict(size=10, color="#B45309"),
            )
        ],
        margin=dict(l=165, r=30, t=75, b=55),
        height=row_h,
    )
    return fig


# ---------------------------------------------------------------------------
# 6. 2D Molecular SVG Depiction (RDKit)
# ---------------------------------------------------------------------------


def generate_2d_mol_svg(
    smiles: str,
    width: int = 340,
    height: int = 220,
) -> str:
    """Render a clean 2D RDKit SVG depiction for ``smiles``; return '' if invalid."""
    if not isinstance(smiles, str) or not smiles.strip():
        return ""
    try:
        mol = Chem.MolFromSmiles(smiles.strip())
        if mol is None:
            return ""
        rdDepictor.Compute2DCoords(mol)
        drawer = rdMolDraw2D.MolDraw2DSVG(int(width), int(height))
        opts = drawer.drawOptions()
        opts.clearBackground = True
        opts.padding = 0.08
        drawer.DrawMolecule(mol)
        drawer.FinishDrawing()
        svg = drawer.GetDrawingText()
        return svg if isinstance(svg, str) and "<svg" in svg else ""
    except Exception:
        return ""


# ---------------------------------------------------------------------------
# 7. Pure-Pillow High-DPI Summary Charts for Tab 4 PDF Export (No Matplotlib)
# ---------------------------------------------------------------------------


def _load_pil_font(size: int, bold: bool = False) -> ImageFont.ImageFont:
    """Load a clean TrueType font when available on Windows/Linux, else default."""
    candidates = (
        [
            "C:/Windows/Fonts/segoeuib.ttf",
            "C:/Windows/Fonts/arialbd.ttf",
            "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
        ]
        if bold
        else [
            "C:/Windows/Fonts/segoeui.ttf",
            "C:/Windows/Fonts/arial.ttf",
            "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        ]
    )
    for path in candidates:
        if os.path.isfile(path):
            try:
                return ImageFont.truetype(path, size=size)
            except OSError:
                continue
    try:
        return ImageFont.load_default(size=size)
    except TypeError:
        return ImageFont.load_default()


def _save_pil_png(img: Image.Image) -> io.BytesIO:
    buf = io.BytesIO()
    img.save(buf, format="PNG", dpi=(200, 200))
    buf.seek(0)
    return buf


def _render_pillow_bioavailability_radar(
    admet_report: Optional[Union[ADMETReport, Mapping[str, Any]]],
) -> io.BytesIO:
    """Render high-DPI SwissADME Bioavailability Radar PNG via pure Pillow."""
    W, H = 1100, 760
    img = Image.new("RGB", (W, H), "#FFFFFF")
    draw = ImageDraw.Draw(img, "RGBA")

    font_title = _load_pil_font(30, bold=True)
    font_sub = _load_pil_font(19, bold=False)
    font_lbl = _load_pil_font(20, bold=True)
    font_sm = _load_pil_font(17, bold=False)

    draw.text((40, 24), "Bioavailability Radar (SwissADME Optimal Zone)", fill="#0F172A", font=font_title)
    draw.text((40, 64), "Pink polygon = optimal oral drug-likeness envelope; Blue = query molecule", fill="#475569", font=font_sub)

    cx, cy = 410, 420
    max_r = 250.0
    max_scale = 1.4

    labels, radii, hover_texts, in_range = _normalize_radar_axes(admet_report)
    n_axes = len(labels)
    angles = [-math.pi / 2.0 + 2.0 * math.pi * i / n_axes for i in range(n_axes)]

    # Concentric grid polygons
    for ring_val in (0.35, 0.70, 1.00, 1.35):
        r_px = (ring_val / max_scale) * max_r
        pts = [(cx + r_px * math.cos(a), cy + r_px * math.sin(a)) for a in angles]
        draw.polygon(pts, outline="#CBD5E1", width=2)

    # Optimal pink zone (r = 1.0)
    opt_r = (1.0 / max_scale) * max_r
    opt_pts = [(cx + opt_r * math.cos(a), cy + opt_r * math.sin(a)) for a in angles]
    draw.polygon(opt_pts, fill=(244, 114, 182, 65), outline="#EC4899", width=3)

    # Inner optimal boundary (r = 0.35)
    low_r = (0.35 / max_scale) * max_r
    low_pts = [(cx + low_r * math.cos(a), cy + low_r * math.sin(a)) for a in angles]
    draw.polygon(low_pts, outline="#F472B6", width=2)

    # Spokes & axis labels
    for i, a in enumerate(angles):
        ex = cx + max_r * math.cos(a)
        ey = cy + max_r * math.sin(a)
        draw.line([(cx, cy), (ex, ey)], fill="#94A3B8", width=2)
        lx = cx + (max_r + 34) * math.cos(a)
        ly = cy + (max_r + 26) * math.sin(a)
        short_lbl = labels[i].split(" ")[0]
        draw.text((lx - 35, ly - 12), short_lbl, fill="#1E293B", font=font_lbl)

    # Query molecule polygon
    mol_pts = [
        (cx + (rad / max_scale) * max_r * math.cos(a), cy + (rad / max_scale) * max_r * math.sin(a))
        for rad, a in zip(radii, angles)
    ]
    draw.polygon(mol_pts, fill=(37, 99, 235, 65), outline="#2563EB", width=4)
    for (px, py), ok in zip(mol_pts, in_range):
        dot_color = "#10B981" if ok else "#EF4444"
        draw.ellipse((px - 8, py - 8, px + 8, py + 8), fill=dot_color, outline="#FFFFFF", width=2)

    # Right-hand property breakdown table
    rx = 740
    ry = 150
    draw.rounded_rectangle((rx - 20, ry - 20, W - 30, H - 60), radius=12, fill="#F8FAFC", outline="#CBD5E1", width=2)
    draw.text((rx, ry), "Axis Values & Optimal Windows", fill="#0F172A", font=font_lbl)
    y_cur = ry + 48
    for txt, ok in zip(hover_texts, in_range):
        badge_col = "#10B981" if ok else "#DC2626"
        status_str = "IN" if ok else "OUT"
        draw.rounded_rectangle((rx, y_cur, rx + 50, y_cur + 26), radius=5, fill=badge_col)
        draw.text((rx + 8, y_cur + 3), status_str, fill="#FFFFFF", font=font_sm)
        # Split long text onto 2 compact lines if needed
        parts = txt.split(" (")
        draw.text((rx + 62, y_cur + 2), parts[0], fill="#0F172A", font=font_sm)
        if len(parts) > 1:
            draw.text((rx + 62, y_cur + 24), "(" + parts[1], fill="#64748B", font=font_sm)
        y_cur += 72

    return _save_pil_png(img)


def _render_pillow_boiled_egg(
    admet_report: Optional[Union[ADMETReport, Mapping[str, Any]]],
) -> io.BytesIO:
    """Render high-DPI BOILED-Egg (HIA White, BBB Yolk, P-gp marker) PNG via pure Pillow."""
    W, H = 1100, 760
    img = Image.new("RGB", (W, H), "#FFFFFF")
    draw = ImageDraw.Draw(img, "RGBA")

    font_title = _load_pil_font(30, bold=True)
    font_sub = _load_pil_font(18, bold=False)
    font_lbl = _load_pil_font(20, bold=True)
    font_tick = _load_pil_font(16, bold=False)

    draw.text((40, 24), "BOILED-Egg Passive Absorption & BBB Permeation", fill="#0F172A", font=font_title)
    draw.text((40, 64), "Daina & Zoete (2016) WLOGP vs TPSA | Blue = PGP+, Red = PGP-, Gray = Unknown", fill="#475569", font=font_sub)

    boiled = _get_field(admet_report, "boiled_egg", {}) or {}
    physchem = _get_field(admet_report, "physchem", {}) or {}
    tpsa = boiled.get("tpsa", physchem.get("tpsa"))
    wlogp = boiled.get("wlogp", physchem.get("wlogp"))

    x_min, x_max = -10.0, max(180.0, (float(tpsa) + 25.0) if tpsa is not None else 180.0)
    y_min = min(-4.0, (float(wlogp) - 1.5) if wlogp is not None else -4.0)
    y_max = max(8.0, (float(wlogp) + 1.5) if wlogp is not None else 8.0)

    left, top, right, bottom = 110, 120, 1030, 630
    draw.rectangle((left, top, right, bottom), fill="#E2E8F0", outline="#64748B", width=2)

    def _to_px(x_val: float, y_val: float) -> Tuple[float, float]:
        px = left + ((x_val - x_min) / max(1e-6, x_max - x_min)) * (right - left)
        py = bottom - ((y_val - y_min) / max(1e-6, y_max - y_min)) * (bottom - top)
        return px, py

    # Grid lines & ticks
    x_step = 30.0 if x_max <= 220.0 else 50.0
    xv = 0.0
    while xv <= x_max:
        px, _ = _to_px(xv, y_min)
        draw.line([(px, top), (px, bottom)], fill="#CBD5E1", width=1)
        draw.text((px - 14, bottom + 10), f"{int(xv)}", fill="#334155", font=font_tick)
        xv += x_step

    yv = math.ceil(y_min)
    while yv <= y_max:
        _, py = _to_px(x_min, float(yv))
        draw.line([(left, py), (right, py)], fill="#CBD5E1", width=1)
        draw.text((left - 44, py - 10), f"{int(yv)}", fill="#334155", font=font_tick)
        yv += 2

    # White HIA ellipse
    wx, wy = _ellipse_points(_BOILED_EGG_WHITE)
    w_pts = [_to_px(float(x), float(y)) for x, y in zip(wx, wy)]
    draw.polygon(w_pts, fill="#FFFFFF", outline="#475569", width=3)

    # Yolk BBB ellipse
    yx, yy = _ellipse_points(_BOILED_EGG_YOLK)
    y_pts = [_to_px(float(x), float(y)) for x, y in zip(yx, yy)]
    draw.polygon(y_pts, fill="#FDE047", outline="#CA8A04", width=3)

    # Region labels
    lx_y, ly_y = _to_px(38.0, 3.2)
    draw.text((lx_y - 42, ly_y - 12), "BBB Yolk", fill="#854D0E", font=font_lbl)
    lx_w, ly_w = _to_px(108.0, 1.5)
    draw.text((lx_w - 45, ly_w - 12), "HIA White", fill="#334155", font=font_lbl)

    # Molecule point
    legend_text = "Query molecule coordinates unavailable"
    if tpsa is not None and wlogp is not None:
        tpsa_f, wlogp_f = float(tpsa), float(wlogp)
        mx, my = _to_px(tpsa_f, wlogp_f)
        pgp_sub = boiled.get("pgp_substrate")
        if pgp_sub is True:
            pt_col, pgp_lbl = "#2563EB", "PGP+"
        elif pgp_sub is False:
            pt_col, pgp_lbl = "#DC2626", "PGP-"
        else:
            pt_col, pgp_lbl = "#64748B", "P-gp Unknown"
        draw.ellipse((mx - 13, my - 13, mx + 13, my + 13), fill=pt_col, outline="#0F172A", width=3)
        region = str(boiled.get("region", "Unknown"))
        legend_text = f"Molecule: TPSA={tpsa_f:.1f} A^2, WLOGP={wlogp_f:.2f} | Region: {region} | {pgp_lbl}"

    # Axis titles & bottom caption
    draw.text(((left + right) // 2 - 60, bottom + 40), "TPSA (A^2)", fill="#0F172A", font=font_lbl)
    draw.text((16, (top + bottom) // 2 - 14), "WLOGP", fill="#0F172A", font=font_lbl)
    draw.rounded_rectangle((left, H - 62, right, H - 20), radius=8, fill="#F1F5F9", outline="#CBD5E1", width=2)
    draw.text((left + 16, H - 52), legend_text, fill="#0F172A", font=font_sub)

    return _save_pil_png(img)


def _render_pillow_tox21_safety_overview(
    report: Union[Tab4Report, Mapping[str, Any]],
) -> io.BytesIO:
    """Render high-DPI Tox21 12-Assay + Core Toxicity Risk Summary PNG via pure Pillow."""
    W, H = 1100, 780
    img = Image.new("RGB", (W, H), "#FFFFFF")
    draw = ImageDraw.Draw(img, "RGBA")

    font_title = _load_pil_font(28, bold=True)
    font_sub = _load_pil_font(17, bold=False)
    font_lbl = _load_pil_font(18, bold=True)
    font_sm = _load_pil_font(16, bold=False)

    draw.text((36, 22), "Tox21 12-Pathway AOP & Core Safety Risk Overview", fill="#0F172A", font=font_title)
    draw.text(
        (36, 58),
        "Caveat: MIE/Tox21 activation alone does NOT guarantee an in vivo apical adverse outcome.",
        fill="#B45309",
        font=font_sub,
    )

    aop_report = _get_field(report, "aop_tox21_report", None)
    endpoints = _get_field(aop_report, "tox21_endpoints", {}) or {}

    # Left panel: 12 Tox21 horizontal bars
    bar_left = 205
    bar_right = 670
    bar_top = 110
    bar_h = 34
    bar_gap = 12
    bar_w = bar_right - bar_left

    all_assays = list(TOX21_NR_ASSAYS) + list(TOX21_SR_ASSAYS)
    # 0.5 threshold line
    x_thr = bar_left + int(0.5 * bar_w)
    bottom_y = bar_top + len(all_assays) * (bar_h + bar_gap) + 6
    draw.line([(x_thr, bar_top - 10), (x_thr, bottom_y)], fill="#EF4444", width=2)
    draw.text((x_thr - 28, bar_top - 32), "p=0.50", fill="#DC2626", font=font_sm)

    y_cur = bar_top
    for idx, assay in enumerate(all_assays):
        group = "NR" if idx < len(TOX21_NR_ASSAYS) else "SR"
        if idx == len(TOX21_NR_ASSAYS):
            draw.line([(36, y_cur - 5), (bar_right + 45, y_cur - 5)], fill="#94A3B8", width=2)

        ep = endpoints.get(assay)
        prob = _get_field(ep, "probability", None)
        pred = _get_field(ep, "prediction", None)

        draw.text((36, y_cur + 6), f"[{group}] {assay}", fill="#1E293B", font=font_sm)
        draw.rectangle((bar_left, y_cur, bar_right, y_cur + bar_h), fill="#F1F5F9", outline="#CBD5E1", width=1)

        if prob is not None:
            p_val = max(0.0, min(1.0, float(prob)))
            is_act = bool(pred == 1 or p_val >= 0.5)
            fill_col = (
                ("#EA580C" if is_act else "#60A5FA")
                if group == "NR"
                else ("#DC2626" if is_act else "#A78BFA")
            )
            fill_x = bar_left + int(p_val * bar_w)
            draw.rectangle((bar_left, y_cur, max(bar_left + 3, fill_x), y_cur + bar_h), fill=fill_col)
            draw.text((bar_right + 10, y_cur + 6), f"{p_val:.2f}", fill="#0F172A", font=font_sm)
        else:
            draw.text((bar_right + 10, y_cur + 6), "N/A", fill="#94A3B8", font=font_sm)

        y_cur += bar_h + bar_gap

    # Right panel: Core Toxicity & Off-Target Risk Badges
    rx = 740
    draw.rounded_rectangle((rx - 16, 100, W - 24, bottom_y), radius=12, fill="#F8FAFC", outline="#CBD5E1", width=2)
    draw.text((rx, 114), "Core Safety Risk Triage", fill="#0F172A", font=font_lbl)

    herg = _get_field(report, "herg_report", None)
    dili = _get_field(report, "dili_report", None)
    ames = _get_field(report, "ames_report", None)
    acute = _get_field(report, "acute_toxicity_report", None)
    clintox = _get_field(report, "clintox_report", None)
    offt = _get_field(report, "off_target_report", None)
    tier = str(_get_field(report, "overall_safety_tier", "Unknown"))

    def _risk_color(level: str) -> str:
        low = str(level).lower()
        if "high" in low or "promiscuous" in low or "positive" in low:
            return "#DC2626"
        if "moderate" in low or "medium" in low or "caution" in low or "discordant" in low:
            return "#D97706"
        if "low" in low or "favorable" in low or "selective" in low or "negative" in low:
            return "#10B981"
        return "#64748B"

    cards = [
        ("Overall Tier", tier, _risk_color(tier)),
        (
            "hERG Cardiotox",
            f"{_get_field(herg, 'risk_level', 'N/A')}"
            + (f" (p={_get_field(herg, 'probability'):.2f})" if _get_field(herg, "probability") is not None else ""),
            _risk_color(str(_get_field(herg, "risk_level", "Unknown"))),
        ),
        (
            "DILI Hepatotox",
            f"{_get_field(dili, 'risk_level', 'N/A')}"
            + (f" (p={_get_field(dili, 'probability'):.2f})" if _get_field(dili, "probability") is not None else ""),
            _risk_color(str(_get_field(dili, "risk_level", "Unknown"))),
        ),
        (
            "AMES (ICH M7)",
            str(_get_field(ames, "ich_m7_consensus", "N/A"))[:28],
            _risk_color(str(_get_field(ames, "risk_level", "Unknown"))),
        ),
        (
            "Acute Oral LD50",
            (
                f"GHS {_get_field(acute, 'ghs_class')} ({_get_field(acute, 'predicted_ld50_mg_kg'):.0f} mg/kg)"
                if _get_field(acute, "predicted_ld50_mg_kg") is not None
                else "N/A"
            ),
            _risk_color(str(_get_field(acute, "risk_level", "Unknown"))),
        ),
        (
            "ClinTox",
            f"{_get_field(clintox, 'risk_level', 'N/A')}"
            + (
                f" (p={_get_field(clintox, 'clintox_probability'):.2f})"
                if _get_field(clintox, "clintox_probability") is not None
                else ""
            ),
            _risk_color(str(_get_field(clintox, "risk_level", "Unknown"))),
        ),
        (
            "Safety44 Panel",
            (
                f"{_get_field(offt, 'promiscuity_tier', 'N/A')} ({float(_get_field(offt, 'promiscuity_index_pct', 0.0)):.1f}%)"
                if offt is not None
                else "N/A"
            ),
            _risk_color(str(_get_field(offt, "promiscuity_tier", "Unknown"))),
        ),
    ]

    cy = 158
    for title_c, val_c, col_c in cards:
        draw.rounded_rectangle((rx, cy, W - 40, cy + 64), radius=8, fill="#FFFFFF", outline="#E2E8F0", width=2)
        draw.rectangle((rx, cy, rx + 8, cy + 64), fill=col_c)
        draw.text((rx + 18, cy + 8), title_c, fill="#64748B", font=font_sm)
        draw.text((rx + 18, cy + 32), val_c, fill="#0F172A", font=font_lbl)
        cy += 74

    return _save_pil_png(img)


def build_pdf_summary_charts(
    report: Union[Tab4Report, Mapping[str, Any]],
) -> Dict[str, io.BytesIO]:
    """Render high-DPI pure-Pillow PNG summary charts for ``build_safety_pdf``.

    Returns a mapping of chart title -> rewound ``io.BytesIO`` PNG stream verifiable
    with ``PIL.Image.open()``. Uses pure Pillow (zero matplotlib dependency).
    """
    admet_report = _get_field(report, "admet_report", None)
    charts: Dict[str, io.BytesIO] = {}

    if admet_report is not None and (_get_field(admet_report, "physchem", None)):
        charts["Bioavailability Radar (SwissADME)"] = _render_pillow_bioavailability_radar(admet_report)
        charts["BOILED-Egg (HIA & BBB Permeation)"] = _render_pillow_boiled_egg(admet_report)

    charts["Tox21 12-Pathway & Safety Risk Overview"] = _render_pillow_tox21_safety_overview(report)
    return charts


__all__ = [
    "POCKET_CLASS_COLORS",
    "build_pocket_3d_html",
    "build_bioavailability_radar_figure",
    "build_boiled_egg_figure",
    "build_tox21_bar_figure",
    "build_safety44_heatmap_figure",
    "generate_2d_mol_svg",
    "build_pdf_summary_charts",
]
