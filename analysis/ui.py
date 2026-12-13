# Streamlit User Interface for Structural Analysis and Mutation Comparison
import hashlib
import streamlit as st
import streamlit.components.v1 as components
import pandas as pd

from components.mol3d_viewer import render_3d_viewer, render_screenshot_gallery
from reporting.pdf_generator import build_analysis_pdf
from analysis.constants import AA_3TO1
from analysis.fetch import fetch_deposited_pdb, fetch_biological_assembly, load_mutation_db
from analysis.structure import (
    process_protein_structure,
    structure_to_pdb_str,
    get_all_chains,
    get_protein_sequence,
    sequence_to_fasta,
    calculate_all_distances,
    calculate_sasa_map,
    calculate_structure_rmsd,
)
from analysis.alignment import get_alignment, analyze_impact, calculate_sequence_identity
from analysis.visualization import render_protein_3d, build_sasa_figure

def initialize_session_state():
    """Initialize Streamlit session state variables to preserve data across interactions."""
    defaults = {
        'h_pdb': None, 'm_pdb': None,
        'h_assembly_pdb': None, 'm_assembly_pdb': None,
        'h_id': '', 'm_id': '',
        'h_results': None, 'm_results': None,
        'h_selected_chain': None, 'm_selected_chain': None,
        'h_id_in_val': '', 'm_id_in_val': '',
        'analysis_screenshots': [],
        'safety_screenshots': [],
        'current_tab4_result': None,
    }
    for key, val in defaults.items():
        if key not in st.session_state:
            st.session_state[key] = val

def invalidate_dependent_results(reason: str) -> None:
    """Clear displayed/in-memory protein-derived results, never saved run folders."""
    keys = {
        "h_results", "m_results", "h_selected_chain", "m_selected_chain",
        "last_coordinate_mode",
        "current_docking_result", "dock_single_input_fingerprint",
        "matched_comparison_result", "dock_comp_input_fingerprint",
        "exploratory_cross_result",
        "screening_results", "dock_screen_input_fingerprint",
        "comp_h_chain_sel", "comp_m_chain_sel",
        "cross_r1_chain_sel", "cross_r2_chain_sel",
        "comp_pocket_input", "comp_pocket_val",
        "comp_override_m_pocket_input", "comp_override_reason_input",
        "cross_r1_pocket_input", "cross_r2_pocket_input",
        "chk_comp_override_pocket",
        "comp_ref_lig_resname", "comp_ref_lig_chain", "comp_ref_lig_seq",
        "analysis_screenshots",
        "safety_screenshots", "current_tab4_result", "tab4_input_fingerprint",
    }
    for key in keys:
        st.session_state.pop(key, None)
    st.session_state["last_result_invalidation_reason"] = reason

def clear_protein(prefix: str, label: str) -> None:
    for key in {
        f"{prefix}_pdb", f"{prefix}_assembly_pdb", f"{prefix}_id",
        f"{prefix}_id_in_val", f"{prefix}_id_widget",
        f"{prefix}_upload_sha256", f"{prefix}_selected_chain",
        f"{prefix}_results",
    }:
        st.session_state.pop(key, None)
    invalidate_dependent_results(f"{label} protein cleared.")

def reset_protein_state(prefix: str, preserve_keys: list = None):
    """Clear legacy session state variables for a specific protein to start a clean analysis and prevent data conflicts."""
    preserve = set(preserve_keys or [])
    default_preserved = {
        f"{prefix}_pdb", f"{prefix}_assembly_pdb", f"{prefix}_id",
        f"{prefix}_src", f"{prefix}_id_in_val", f"{prefix}_id_widget", f"{prefix}_up",
        f"{prefix}_upload_sha256",
    }
    keep = preserve.union(default_preserved)
    for k in list(st.session_state.keys()):
        if k.startswith(f"{prefix}_") and k not in keep:
            st.session_state.pop(k, None)

def protein_ui_panel(p):
    """Render the UI panel for uploading protein files or entering PDB IDs and viewing options."""
    with p["col"]:
        icon = '🟢' if p['prefix'] == 'h' else '🔴'
        st.header(f"{icon} {p['label']}")
        source = st.radio("Source:", ["PDB ID", "Upload File"], key=f"{p['prefix']}_src", horizontal=True)

        if source == "PDB ID":
            pdb_input = st.text_input(
                "PDB ID",
                value=st.session_state[f"{p['prefix']}_id_in_val"],
                key=f"{p['prefix']}_id_widget"
            ).strip().upper()
            st.session_state[f"{p['prefix']}_id_in_val"] = pdb_input

            col_btn1, col_btn2 = st.columns([1.5, 1.0])
            with col_btn1:
                if st.button(f"Load {p['label']}", key=f"btn_{p['prefix']}", use_container_width=True):
                    with st.spinner('Loading...'):
                        # Smart lookup: when a mutant structure is loaded, automatically fetch its paired Wild-Type reference
                        if p['prefix'] == 'm':
                            mdb = load_mutation_db()
                            if pdb_input in mdb:
                                h_id = mdb[pdb_input]
                                st.session_state['h_id_in_val'] = h_id
                                st.session_state['h_id_widget'] = h_id
                                h_data = fetch_deposited_pdb(h_id)
                                if h_data:
                                    st.session_state["h_pdb"] = h_data
                                    st.session_state["h_assembly_pdb"] = fetch_biological_assembly(h_id, assembly_id=1)
                                    st.session_state["h_id"] = h_id
                                    st.session_state.pop("h_upload_sha256", None)
                                    reset_protein_state('h')
                                    st.info(f"✅ Wild-Type automatically loaded: {h_id}")
                        deposited_data = fetch_deposited_pdb(pdb_input)
                        assembly_data = fetch_biological_assembly(pdb_input, assembly_id=1)
                        if deposited_data:
                            st.session_state[f"{p['prefix']}_pdb"] = deposited_data
                            st.session_state[f"{p['prefix']}_assembly_pdb"] = assembly_data
                            st.session_state[f"{p['prefix']}_id"] = pdb_input
                            st.session_state.pop(f"{p['prefix']}_upload_sha256", None)
                            reset_protein_state(p['prefix'])
                            invalidate_dependent_results(f"{p['label']} replaced with PDB {pdb_input}.")
                            st.rerun()
                        else:
                            st.error(f"Structure not found for PDB ID: {pdb_input}")
            with col_btn2:
                if st.button(f"Clear {p['label']}", key=f"btn_clear_{p['prefix']}", use_container_width=True):
                    clear_protein(p['prefix'], p['label'])
                    st.rerun()
        else:
            file = st.file_uploader(f"Upload {p['label']} File (.pdb):", type=["pdb"], key=f"{p['prefix']}_up")
            if file:
                content_bytes = file.getvalue()
                new_sha = hashlib.sha256(content_bytes).hexdigest()
                prev_sha = st.session_state.get(f"{p['prefix']}_upload_sha256")
                if new_sha != prev_sha:
                    st.session_state[f"{p['prefix']}_upload_sha256"] = new_sha
                    st.session_state[f"{p['prefix']}_pdb"] = content_bytes.decode("utf-8", errors="replace")
                    st.session_state[f"{p['prefix']}_assembly_pdb"] = None
                    st.session_state[f"{p['prefix']}_id"] = file.name
                    reset_protein_state(p['prefix'])
                    invalidate_dependent_results(f"Uploaded file for {p['label']} changed to '{file.name}'.")
                    st.rerun()

            if st.button(f"Clear {p['label']}", key=f"btn_clear_up_{p['prefix']}", use_container_width=True):
                clear_protein(p['prefix'], p['label'])
                st.rerun()

def render_analysis_tab():
    """Render the complete Structural Analysis & Mutation Comparison tab."""
    st.session_state.pop("last_result_invalidation_reason", None)

    # ── Sidebar Settings ──
    st.sidebar.header("⚙️ Analysis & Settings")
    with st.sidebar.expander("🎨 Display Options", expanded=True):
        search_radius = st.slider("🔍 Contact Search Radius (Å)", 3.0, 12.0, 5.0)
        view_style = st.selectbox("Representation Style", ["cartoon", "stick", "sphere"])
        show_ligands = st.checkbox("Show Ligands", value=True)
        if show_ligands:
            ligand_style = st.selectbox(
                "Ligand Representation Style:",
                ["Sticks & Spheres", "Sticks Only", "Spheres Only"],
                index=0
            )
        else:
            ligand_style = "Hide"
        show_surface = st.checkbox("Show Molecular Surface", value=False)
        surface_type = st.selectbox(
            "Molecular Surface Type:",
            ["MS (Molecular Surface)", "SAS (Solvent-Accessible Surface)", "VDW (Van der Waals Surface)"],
            index=0
        )
        surface_opacity = st.slider("Surface Opacity", 0.0, 1.0, 0.3)
    
    with st.sidebar.expander("🧬 Coordinate Mode & Biological Assembly Options", expanded=True):
        assembly_mode_display = st.radio(
            "Coordinate Mode:",
            [
                "Biological Assembly 1 (RCSB PDB)",
                "Deposited Asymmetric Unit"
            ],
            index=0,
            help=(
                "Biological Assembly 1: Annotated oligomeric assembly (recommended for comparison).\n"
                "Deposited Asymmetric Unit: Original crystallographic coordinate file."
            )
        )
        use_biological_assembly = "Biological Assembly" in assembly_mode_display
        current_coordinate_mode = (
            "biological_assembly" if use_biological_assembly else "deposited_asymmetric_unit"
        )

        if st.session_state.get("last_coordinate_mode") != current_coordinate_mode:
            st.session_state["h_results"] = None
            st.session_state["m_results"] = None
            st.session_state["last_coordinate_mode"] = current_coordinate_mode

        show_mutations = st.checkbox("Highlight Mutations", value=True)
        zoom_mutations = st.checkbox("Focus Camera on Mutations", value=False)
        alignment_mode = st.selectbox("Sequence Alignment Mode", ["global", "local"])

    st.sidebar.info("Search covers all chains of the selected protein.")

    # ── Step 1: Protein Input Panels ──
    col1, col2 = st.columns(2)
    proteins = [
        {"label": "Mutant (MT)", "prefix": "m", "col": col2, "bg": "#1E0D0D"},
        {"label": "Wild-Type (WT)", "prefix": "h", "col": col1, "bg": "#0D1B1E"}
    ]

    for p in proteins:
        protein_ui_panel(p)

    st.divider()

    # ── Step 2: Structure Processing & Chain Selection ──
    v_col1, v_col2 = st.columns(2)
    structures = {}
    
    for p in proteins:
        current_col = v_col1 if p['prefix'] == 'h' else v_col2
        with current_col:
            prefix = p['prefix']
            deposited_pdb = st.session_state.get(f"{prefix}_pdb")
            assembly_pdb = st.session_state.get(f"{prefix}_assembly_pdb")

            if not deposited_pdb and not assembly_pdb:
                continue

            if use_biological_assembly and assembly_pdb:
                active_pdb = assembly_pdb
                active_source = "Functional Biological Assembly 1"
            elif use_biological_assembly and deposited_pdb:
                active_pdb = deposited_pdb
                active_source = "Deposited Asymmetric Unit (Biological Assembly Unavailable)"
                st.warning(
                    f"{p['label']}: Biological assembly unavailable for this entry; using deposited coordinates."
                )
            else:
                active_pdb = deposited_pdb
                active_source = "Deposited Asymmetric Unit"

            st.subheader(f"{p['label']} Structure")
            st.caption(f"📁 Active Coordinate Mode: **{active_source}**")
            struct = process_protein_structure(active_pdb, prefix)
            structures[prefix] = struct

            if struct:
                chains = get_all_chains(struct)
                if chains:
                    selected_chain = st.selectbox(f"Select Chain - {p['label']}", options=chains, key=f"{prefix}_chain_sel")
                    if st.session_state.get(f"{prefix}_selected_chain") != selected_chain:
                        st.session_state[f"{prefix}_results"] = None
                    st.session_state[f"{prefix}_selected_chain"] = selected_chain
                else:
                    st.warning("No chains were found in this structure.")

    # ── Step 3: Automatic Mutation Detection via Sequence Alignment ──
    highlight_map = {'h': None, 'm': None}
    h_chain = st.session_state.get('h_selected_chain')
    m_chain = st.session_state.get('m_selected_chain')
    
    alignment_data = None
    if structures.get('h') and structures.get('m') and h_chain and m_chain:
        healthy_sequence = get_protein_sequence(structures['h'], h_chain)
        mutant_sequence = get_protein_sequence(structures['m'], m_chain)
        
        if healthy_sequence and mutant_sequence:
            healthy_str = "".join([AA_3TO1.get(r['res_name'], 'X') for r in healthy_sequence])
            mutant_str = "".join([AA_3TO1.get(r['res_name'], 'X') for r in mutant_sequence])
            
            alignment_text, score, aligned_healthy, aligned_mutant = get_alignment(healthy_str, mutant_str, alignment_mode)
            identity_metrics = calculate_sequence_identity(aligned_healthy, aligned_mutant)
            identity_pct = identity_metrics["identity_pct"]
            alignment_data = {
                'text': alignment_text, 'score': score, 
                'aligned_healthy': aligned_healthy, 'aligned_mutant': aligned_mutant,
                'healthy_seq': healthy_sequence, 'mutant_seq': mutant_sequence,
                'healthy_str': healthy_str, 'mutant_str': mutant_str,
                'identity_pct': identity_pct,
                'identity_metrics': identity_metrics
            }
            
            mutations_healthy, mutations_mutant = [], []
            healthy_ptr, mutant_ptr = 0, 0
            
            for char_h, char_m in zip(aligned_healthy, aligned_mutant):
                h_res = healthy_sequence[healthy_ptr] if char_h != '-' else None
                m_res = mutant_sequence[mutant_ptr] if char_m != '-' else None
                
                if char_h != char_m:
                    if m_res:
                        mutations_mutant.append({'resi': str(m_res['res_num']), 'chain': str(m_chain)})
                    if h_res:
                        mutations_healthy.append({'resi': str(h_res['res_num']), 'chain': str(h_chain)})
                
                if char_h != '-':
                    healthy_ptr += 1
                if char_m != '-':
                    mutant_ptr += 1
                
            if identity_pct >= 40.0:
                highlight_map['m'] = mutations_mutant if mutations_mutant else None
                highlight_map['h'] = mutations_healthy if mutations_healthy else None
            else:
                highlight_map['m'] = None
                highlight_map['h'] = None

    # ── Step 4: Interactive 3D Visualization & Quantitative Analysis ──
    for p in proteins:
        current_col = v_col1 if p['prefix'] == 'h' else v_col2
        with current_col:
            prefix = p['prefix']
            struct = structures.get(prefix)
            selected_chain = st.session_state.get(f"{prefix}_selected_chain")

            if not struct or not selected_chain:
                continue

            highlight = highlight_map[prefix]
            focus_mut = None
            if highlight:
                mut_opts = ["All"] + [f"Residue {m['resi']} (Chain {m['chain']})" for m in highlight]
                sel_mut = st.selectbox(f"🔍 Focus on Mutation - {p['label']}", mut_opts, key=f"focus_{prefix}")
                if sel_mut != "All":
                    sel_idx = mut_opts.index(sel_mut) - 1
                    focus_mut = highlight[sel_idx]

            pdb_for_view = structure_to_pdb_str(struct)
            surf_code = surface_type.split()[0]
            view_html = render_protein_3d(
                pdb_for_view, bg_color=p['bg'], style_type=view_style,
                show_surface=show_surface, surface_opacity=surface_opacity,
                surface_type=surf_code,
                mutations=highlight if show_mutations else None,
                mut_color='#F44336' if prefix == 'm' else '#4CAF50',
                zoom_to_mutations=zoom_mutations, focus_mut=focus_mut,
                show_ligands=show_ligands, ligand_style=ligand_style
            )
            viewer_key = 'analysis_3d' if (prefix == 'h' or len(structures) <= 1) else f"analysis_3d_{prefix}"
            render_3d_viewer(
                view_html,
                height=450,
                key=viewer_key,
                screenshots_key='analysis_screenshots',
                show_gallery=False,
            )

            try:
                total_res = sum(1 for r in struct[0].get_residues() if r.id[0] == ' ')
            except Exception:
                total_res = 0
            metric_col1, metric_col2, metric_col3 = st.columns(3)
            metric_col1.metric("Chain Count", len(get_all_chains(struct)))
            metric_col2.metric("Total Residues", total_res)
            metric_col3.metric("Active Chain", selected_chain)

            fasta = sequence_to_fasta(struct, selected_chain, st.session_state.get(f"{prefix}_id", p['label']))
            if fasta:
                with st.expander(f"🧬 Download FASTA - {p['label']}"):
                    st.download_button(
                        "⬇️ Download FASTA", fasta,
                        f"{st.session_state.get(f'{prefix}_id', 'protein')}_{selected_chain}.fasta",
                        "text/plain", key=f"dl_f_{prefix}"
                    )

            st.divider()
            if st.button(f"🔬 Run Full Analysis — {p['label']}", key=f"analyze_btn_{prefix}", type="primary"):
                with st.spinner("Running analysis..."):
                    results = calculate_all_distances(struct, selected_chain, radius=search_radius)
                    st.session_state[f"{prefix}_results"] = results
            
            if st.session_state.get(f"{prefix}_results"):
                res = st.session_state[f"{prefix}_results"]
                with st.expander("📊 Structural Analysis Results"):
                    df = pd.DataFrame(res)
                    df_display = df.rename(columns={
                        'chain': 'Chain',
                        'res_num': 'Residue Number',
                        'res_name': 'Residue',
                        'one_letter': '1-Letter Code',
                        'class': 'Chemical Class',
                        'min_dist': 'Nearest Contact Distance (Å)',
                        'sasa': 'SASA (Å²)'
                    })
                    st.dataframe(df_display, use_container_width=True, hide_index=True)

    # Render unified screenshot gallery across full width below both protein columns
    render_screenshot_gallery("analysis_screenshots", key_prefix="analysis_unified_gallery")

    # ── Step 5: Direct Comparison Between Wild-Type and Mutant ──
    if structures.get('h') and structures.get('m') and h_chain and m_chain:
        st.divider()
        st.header("📋 Chain Comparison — WT vs. MT")
        
        if alignment_data:
            id_pct = alignment_data.get('identity_pct', 100.0)
            proceed_with_comparison = True
            if id_pct < 40.0:
                st.warning(
                    f"⚠️ Low sequence identity ({id_pct:.1f}% < 40%). "
                    "Comparing non-homologous chains may produce invalid WT vs. MT comparison."
                )
                proceed_with_comparison = st.checkbox(
                    "I confirm I want to proceed with comparison despite low sequence identity (< 40%)",
                    key="confirm_low_id_comparison"
                )

            if not proceed_with_comparison:
                st.info("Comparison is hidden until confirmed or homologous chains are selected.")
            else:
                healthy_sasa_map = calculate_sasa_map(structures['h'], h_chain)
                mutant_sasa_map = calculate_sasa_map(structures['m'], m_chain)

                rows = []
                healthy_pos, mutant_pos = 0, 0
                for char_h, char_m in zip(alignment_data['aligned_healthy'], alignment_data['aligned_mutant']):
                    h_res = alignment_data['healthy_seq'][healthy_pos] if char_h != '-' else None
                    m_res = alignment_data['mutant_seq'][mutant_pos] if char_m != '-' else None
                    
                    h_name = h_res['res_name'] if h_res else '-'
                    m_name = m_res['res_name'] if m_res else '-'
                    h_res_num = h_res['res_num'] if h_res else '-'
                    m_res_num = m_res['res_num'] if m_res else '-'
                    
                    res_num = m_res['res_num'] if m_res else (h_res['res_num'] if h_res else 0)
                    res_num_label = f"H:{h_res_num} | M:{m_res_num}" if (h_res and m_res) else (f"H:{h_res_num}" if h_res else f"M:{m_res_num}")
                    
                    sasa_healthy = healthy_sasa_map.get(h_res.get('res_id', str(h_res['res_num'])), 0) if h_res else 0
                    sasa_mutant = mutant_sasa_map.get(m_res.get('res_id', str(m_res['res_num'])), 0) if m_res else 0
                    
                    rows.append({
                        'res_num': res_num,
                        'res_num_h': h_res_num,
                        'res_num_m': m_res_num,
                        'res_num_label': str(res_num),
                        'WT_Res': h_name,
                        'MT_Res': m_name,
                        'SASA_H': sasa_healthy,
                        'SASA_M': sasa_mutant,
                        'SASA_Delta': round(sasa_mutant - sasa_healthy, 2),
                        'Status': '🔴 Mutation' if h_name != m_name else '🟢 Conserved',
                        'Impact': analyze_impact(h_name, m_name, sasa_healthy, sasa_mutant)
                    })
                    
                    if char_h != '-':
                        healthy_pos += 1
                    if char_m != '-':
                        mutant_pos += 1
                
                comparison_df = pd.DataFrame(rows)
                
                with st.expander("Advanced Comparison Table (Structural & Impact)"):
                    display_df = comparison_df.rename(columns={
                        'res_num_h': 'WT Residue #',
                        'res_num_m': 'MT Residue #',
                        'WT_Res': 'WT Residue',
                        'MT_Res': 'MT Residue',
                        'SASA_H': 'WT SASA (Å²)',
                        'SASA_M': 'MT SASA (Å²)',
                        'SASA_Delta': 'ΔSASA (Å²)',
                        'Status': 'Status',
                        'Impact': 'Biochemical & Structural Impact'
                    })[[
                        'WT Residue #',
                        'MT Residue #',
                        'WT Residue',
                        'MT Residue',
                        'WT SASA (Å²)',
                        'MT SASA (Å²)',
                        'ΔSASA (Å²)',
                        'Status',
                        'Biochemical & Structural Impact'
                    ]]
                    st.dataframe(
                        display_df.style.apply(
                            lambda r: ['background-color: #3e2723' if r['WT Residue'] != r['MT Residue'] else ''] * len(r),
                            axis=1
                        ),
                        use_container_width=True,
                        hide_index=True
                    )

                # ── Advanced SASA Comparison Chart ──
                st.subheader("📊 SASA Comparison")
                comparison_df['plot_index'] = range(1, len(comparison_df) + 1)
                sasa_figure = build_sasa_figure(comparison_df)
                st.plotly_chart(sasa_figure, use_container_width=True)

            # ── Sequence & Structural Alignment Results ──
            st.header(f"🧬 Sequence & Structural Alignment (Mode: {alignment_mode.capitalize()})")
            identity_metrics = calculate_sequence_identity(
                alignment_data['aligned_healthy'], alignment_data['aligned_mutant']
            )
            identity_pct = identity_metrics["identity_pct"]
            mutations_count = sum(a != b and a != '-' and b != '-' for a, b in zip(alignment_data['aligned_healthy'], alignment_data['aligned_mutant']))
            indels_count = identity_metrics["gaps"]

            ca_rmsd = calculate_structure_rmsd(
                structures.get('h'), h_chain, structures.get('m'), m_chain, alignment_data
            )

            if ca_rmsd is not None:
                score_c1, score_c2, score_c3, score_c4, score_c5 = st.columns(5)
                score_c1.metric("Alignment Score", round(alignment_data['score'], 1))
                score_c2.metric("Sequence Identity", f"{identity_pct:.1f}%")
                score_c3.metric("Mutations", f"{mutations_count}")
                score_c4.metric("Gaps & Indels", f"{indels_count}")
                score_c5.metric(
                    "Backbone Cα RMSD",
                    f"{ca_rmsd:.3f} Å"
                )
            else:
                score_c1, score_c2, score_c3, score_c4 = st.columns(4)
                score_c1.metric("Alignment Score", round(alignment_data['score'], 1))
                score_c2.metric("Sequence Identity", f"{identity_pct:.1f}%")
                score_c3.metric("Mutations", f"{mutations_count}")
                score_c4.metric("Gaps & Indels", f"{indels_count}")

            st.code(alignment_data['text'], language='text')

    # ── Step 6: Comprehensive PDF Report Generation ──
    has_results = bool(
        alignment_data
        or st.session_state.get('h_results')
        or st.session_state.get('m_results')
    )
    if has_results:
        st.divider()
        report_data = {
            "wt_id": st.session_state.get("h_id") or "WT",
            "wt_chain": h_chain or "A",
            "mt_id": st.session_state.get("m_id") or "MT",
            "mt_chain": m_chain or "A",
            "coordinate_mode": current_coordinate_mode,
            "alignment": {
                "score": alignment_data.get("score") if alignment_data else None,
                "identity_pct": identity_pct if alignment_data else None,
                "mutations": mutations_count if alignment_data else None,
                "gaps": indels_count if alignment_data else None,
                "ca_rmsd": ca_rmsd if alignment_data else None,
                "text": alignment_data.get("text", "") if alignment_data else "",
            } if alignment_data else None,
            "comparison_rows": rows if (alignment_data and 'rows' in locals() and rows) else None,
            "results": st.session_state.get("h_results") or st.session_state.get("m_results"),
        }
        screenshots = st.session_state.get("analysis_screenshots", [])
        try:
            pdf_bytes = build_analysis_pdf(report_data, screenshots=screenshots)
            h_name = str(st.session_state.get('h_id') or 'WT').replace(" ", "_")
            m_name = str(st.session_state.get('m_id') or 'MT').replace(" ", "_")
            st.download_button(
                '📄 Download PDF Report',
                data=pdf_bytes,
                file_name=f"analysis_report_{h_name}_{m_name}.pdf",
                mime='application/pdf',
                key='dl_analysis_pdf',
            )
        except Exception as e:
            st.warning(f"Could not generate PDF report: {e}")
