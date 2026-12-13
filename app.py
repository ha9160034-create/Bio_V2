"""
Bio-Impact Analyzer - Main Application Entrypoint
=================================================
A comprehensive computational platform for:
1. Structural analysis, sequence alignment, SASA profiling, and 3D visualization.
2. Molecular docking simulation using AutoDock Vina, pocket mapping, and interaction profiling.
3. Molecular dynamics simulation (GROMACS) and trajectory/MM-PB(GB)SA analysis.
4. Functional pocket classification, QSAR/ADMET, comprehensive toxicity, and off-target safety profiling.
"""

import streamlit as st
from analysis.ui import render_analysis_tab, initialize_session_state
from docking.ui import render_docking_tab
from md.ui import render_md_tab
from safety.ui import render_safety_tab

def main():
    st.set_page_config(
        page_title="Bio-Impact Analyzer",
        page_icon="🧬",
        layout="wide"
    )
    initialize_session_state()
    st.title("🧬 Bio-Impact Analyzer")

    tab1, tab2, tab3, tab4 = st.tabs([
        "🧬 Tab 1: Structural & Mutational Analysis (PDB — Protein Data Bank)",
        "💊 Tab 2: Molecular Docking Simulation (AutoDock Vina)",
        "🔬 Tab 3: Molecular Dynamics Simulation (MD — GROMACS Pipeline)",
        "🛡️ Tab 4: Functional Pocket, QSAR & Comprehensive Safety",
    ])

    with tab1:
        render_analysis_tab()

    with tab2:
        render_docking_tab()

    with tab3:
        render_md_tab()

    with tab4:
        render_safety_tab()

if __name__ == "__main__":
    main()
