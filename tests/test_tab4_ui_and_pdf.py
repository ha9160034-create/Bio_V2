"""Comprehensive offline verification tests for Tab 4 Phase 4:
Unified pipeline orchestration (safety/pipeline.py), 3D/Plotly/SVG/Pillow visualizations
(safety/visualization.py), PDF report generation (reporting/pdf_generator.py -> build_safety_pdf),
Streamlit Tab 4 AppTest UI wiring (safety/ui.py, app.py, analysis/ui.py), and preservation checks.
"""

from __future__ import annotations

import ast
import base64
import importlib.metadata
import io
import re
import subprocess
import tempfile
import time
import unittest
from pathlib import Path
from typing import Dict, List
from unittest.mock import patch

import plotly.graph_objects as go
from PIL import Image
from pypdf import PdfReader
from streamlit.testing.v1 import AppTest

REPO_ROOT = Path(__file__).resolve().parents[1]
DOCK_1M17_DIR = REPO_ROOT / "docking_runs" / "dock_1M17_20261107_182009_93c6a4"
MD_1NS_DIR = REPO_ROOT / "md_runs" / "md_20261119_colab_1ns"
MODELS_DIR = REPO_ROOT / "models" / "tab4"

ERLOTINIB_SMILES = "COCCOC1=C(C=C2C(=C1)C(=NC=N2)NC3=CC=CC(=C3)C#C)OCCOC"


def _make_sample_png_b64(width: int = 160, height: int = 100, color: str = "teal") -> str:
    img = Image.new("RGB", (width, height), color=color)
    buf = io.BytesIO()
    img.save(buf, format="PNG")
    raw = base64.b64encode(buf.getvalue()).decode("ascii")
    return f"data:image/png;base64,{raw}"


def _extract_pdf_text(pdf_bytes: bytes) -> str:
    reader = PdfReader(io.BytesIO(pdf_bytes))
    return "\n".join((page.extract_text() or "") for page in reader.pages)


def _collect_apptest_text(app: AppTest) -> str:
    parts: List[str] = []
    for attr in ("markdown", "title", "header", "subheader", "caption", "text", "warning", "info", "error", "success"):
        elems = getattr(app, attr, [])
        for el in elems:
            val = getattr(el, "value", "")
            if val:
                parts.append(str(val))
    for metric in getattr(app, "metric", []):
        parts.append(f"{getattr(metric, 'label', '')} {getattr(metric, 'value', '')} {getattr(metric, 'delta', '')}")
    return "\n".join(parts)


# ── 1. Traceability & Environment Preservation Audit ─────────────────────────


class TestPhase4TraceabilityAndPreservation(unittest.TestCase):
    """Verify AST wiki/*.md docstrings for Phase 4 modules and preserved RDKit/NumPy pins."""

    def test_phase4_modules_have_wiki_docstring_citations(self):
        target_files = [
            REPO_ROOT / "safety" / "pipeline.py",
            REPO_ROOT / "safety" / "visualization.py",
            REPO_ROOT / "safety" / "ui.py",
        ]
        wiki_pattern = re.compile(r"wiki/[a-zA-Z0-9_\-]+\.md")

        for py_file in target_files:
            with self.subTest(file=str(py_file.relative_to(REPO_ROOT))):
                self.assertTrue(py_file.is_file(), f"Missing Phase 4 module: {py_file}")
                tree = ast.parse(py_file.read_text(encoding="utf-8"), filename=str(py_file))
                docstring = ast.get_docstring(tree)
                self.assertIsNotNone(docstring, f"Missing top module docstring in {py_file}")
                citations = wiki_pattern.findall(docstring or "")
                self.assertGreater(len(citations), 0, f"No wiki/*.md citations in {py_file}")
                for rel_wiki in citations:
                    self.assertTrue(
                        (REPO_ROOT / rel_wiki).is_file(),
                        f"{py_file} cites missing wiki page: {rel_wiki}",
                    )

        # Also check build_safety_pdf function docstring in reporting/pdf_generator.py
        pdf_gen_path = REPO_ROOT / "reporting" / "pdf_generator.py"
        pdf_tree = ast.parse(pdf_gen_path.read_text(encoding="utf-8"), filename=str(pdf_gen_path))
        build_safety_fn = next(
            (n for n in ast.walk(pdf_tree) if isinstance(n, ast.FunctionDef) and n.name == "build_safety_pdf"),
            None,
        )
        self.assertIsNotNone(build_safety_fn, "build_safety_pdf missing from reporting/pdf_generator.py")
        fn_doc = ast.get_docstring(build_safety_fn) or ""
        self.assertGreater(len(wiki_pattern.findall(fn_doc)), 0, "build_safety_pdf docstring must cite wiki/*.md pages")

    def test_rdkit_numpy_preserved_and_constraints_untouched(self):
        from packaging.version import Version

        self.assertEqual(Version(importlib.metadata.version("rdkit")), Version("2026.3.5"))
        self.assertEqual(Version(importlib.metadata.version("numpy")), Version("2.2.6"))
        proc = subprocess.run(
            ["git", "diff", "constraints.txt"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0)
        self.assertEqual(proc.stdout.strip(), "", f"constraints.txt modified:\n{proc.stdout}")


# ── 2. Pipeline Orchestration (safety/pipeline.py) ───────────────────────────


class TestSafetyPipelineOrchestration(unittest.TestCase):
    """Verify run scanning, 1M17 context building, full Tab4Report generation, latency, and fallback."""

    def test_scan_saved_docking_and_md_runs_and_artifact_status(self):
        from safety.pipeline import (
            check_model_artifacts_status,
            load_training_manifest,
            scan_saved_docking_runs,
            scan_saved_md_runs,
        )

        dock_runs = scan_saved_docking_runs()
        self.assertGreater(len(dock_runs), 0)
        self.assertTrue(
            any("1M17" in str(r.get("pdb_id", "")).upper() or "1M17" in str(r.get("run_id", "")).upper() for r in dock_runs),
            f"Expected 1M17 run in scan_saved_docking_runs, got: {dock_runs}",
        )

        md_runs = scan_saved_md_runs()
        self.assertGreater(len(md_runs), 0)
        self.assertTrue(
            any("md_20261119_colab_1ns" in str(r.get("run_id", "")) for r in md_runs),
            f"Expected md_20261119_colab_1ns in scan_saved_md_runs, got: {md_runs}",
        )

        status = check_model_artifacts_status()
        self.assertTrue(status["all_present"], f"Missing model artifacts: {status['missing']}")
        self.assertEqual(len(status["missing"]), 0)
        self.assertGreaterEqual(len(status["available"]), 19)

        manifest = load_training_manifest()
        self.assertIsInstance(manifest, dict)
        self.assertIn("endpoints", manifest)
        self.assertIn("offtarget", manifest)

        with tempfile.TemporaryDirectory() as empty_dir:
            empty_status = check_model_artifacts_status(models_dir=empty_dir)
            self.assertFalse(empty_status["all_present"])
            self.assertGreaterEqual(len(empty_status["missing"]), 19)
            self.assertEqual(load_training_manifest(models_dir=empty_dir), {})

    def test_1m17_end_to_end_tab4_analysis_and_warm_latency(self):
        from safety.pipeline import build_context_from_docking_run, run_tab4_analysis
        from safety.schemas import Tab4Report

        self.assertTrue(DOCK_1M17_DIR.is_dir(), f"Missing fixture dir: {DOCK_1M17_DIR}")
        ctx = build_context_from_docking_run(
            str(DOCK_1M17_DIR),
            daily_dose_mg=150.0,
            free_cmax_uM=0.1,
            is_covalent_intended=False,
        )
        self.assertEqual(ctx.pdb_id.upper(), "1M17")
        self.assertTrue(bool(ctx.receptor_pdb_text))
        self.assertTrue(bool(ctx.raw_smiles))

        # First call (warms joblib caches) + full pocket & ligand validation
        report = run_tab4_analysis(ctx, enable_online_annotation=False, run_enm=True, run_pockets=True)
        self.assertIsInstance(report, Tab4Report)
        self.assertIsNotNone(report.curated_molecule)
        self.assertTrue(report.curated_molecule.inchikey.startswith("AAKJLRGGTJKAMG"))

        # Pocket classification assertions
        self.assertIsNotNone(report.pocket_report)
        self.assertEqual(report.pocket_report.docked_pocket_class, "Orthosteric (Active Site)")
        docked = next(
            (p for p in report.pocket_report.pockets if p.pocket_id == report.pocket_report.docked_pocket_id),
            None,
        )
        self.assertIsNotNone(docked)
        self.assertGreaterEqual(docked.residue_count, 14)

        # All ADMET, Toxicity, Off-Target sub-reports populated
        self.assertIsNotNone(report.admet_report)
        self.assertIsNotNone(report.herg_report)
        self.assertIsNotNone(report.dili_report)
        self.assertIsNotNone(report.ames_report)
        self.assertIsNotNone(report.acute_toxicity_report)
        self.assertIsNotNone(report.aop_tox21_report)
        self.assertIsNotNone(report.clintox_report)
        self.assertIsNotNone(report.off_target_report)
        self.assertIn(
            report.overall_safety_tier,
            ("Favorable", "Moderate Caution", "High Risk / Alert", "Insufficient Data"),
        )
        self.assertGreater(len(report.executive_summary), 0)

        # Warm offline ligand-analysis latency gate (< 2.0s)
        t0 = time.perf_counter()
        warm_lig_report = run_tab4_analysis(ctx, enable_online_annotation=False, run_enm=False, run_pockets=False)
        warm_lig_s = time.perf_counter() - t0
        self.assertIsInstance(warm_lig_report, Tab4Report)
        self.assertLess(
            warm_lig_s,
            2.0,
            f"Warm offline ligand analysis took {warm_lig_s:.3f}s (limit < 2.0s)",
        )

    def test_graceful_degradation_with_empty_models_dir(self):
        from safety.pipeline import build_context_from_docking_run, run_tab4_analysis
        from safety.schemas import Tab4Report

        ctx = build_context_from_docking_run(str(DOCK_1M17_DIR))
        with tempfile.TemporaryDirectory() as empty_dir:
            report = run_tab4_analysis(
                ctx,
                models_dir=empty_dir,
                enable_online_annotation=False,
                run_enm=False,
                run_pockets=True,
            )
            self.assertIsInstance(report, Tab4Report)
            self.assertIsNotNone(report.pocket_report)
            self.assertEqual(report.pocket_report.docked_pocket_class, "Orthosteric (Active Site)")
            self.assertIsNotNone(report.admet_report)
            self.assertIsNotNone(report.admet_report.esol_log_s)


# ── 3. Visualizations & PDF Report ───────────────────────────────────────────


class TestTab4VisualizationsAndPDF(unittest.TestCase):
    """Verify safety/visualization.py figures/3D HTML/SVG/Pillow PNGs and reporting.pdf_generator.build_safety_pdf."""

    @classmethod
    def setUpClass(cls):
        from safety.pipeline import build_context_from_docking_run, run_tab4_analysis

        cls.ctx = build_context_from_docking_run(
            str(DOCK_1M17_DIR),
            daily_dose_mg=150.0,
            free_cmax_uM=0.1,
            is_covalent_intended=False,
        )
        cls.report = run_tab4_analysis(cls.ctx, enable_online_annotation=False, run_enm=True, run_pockets=True)

    def test_visualizations_3d_plotly_svg_and_pillow_charts(self):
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

        # Exact POCKET_CLASS_COLORS hex codes
        self.assertEqual(POCKET_CLASS_COLORS["Orthosteric (Active Site)"], "#10B981")
        self.assertEqual(POCKET_CLASS_COLORS["Allosteric (Regulatory Site)"], "#3B82F6")
        self.assertEqual(POCKET_CLASS_COLORS["Cryptic (MD-Induced)"], "#A855F7")
        self.assertEqual(POCKET_CLASS_COLORS["Inert / Low-Druggability Cavity"], "#94A3B8")

        # 3D py3Dmol HTML
        html = build_pocket_3d_html(
            receptor_pdb_text=self.ctx.receptor_pdb_text,
            pockets=self.report.pocket_report.pockets,
            pose_pdbqt=self.ctx.docked_pose_pdbqt,
            ref_ligand_pdb=self.ctx.ref_ligand_pdb,
            selected_pocket_id=self.report.pocket_report.docked_pocket_id,
        )
        self.assertIsInstance(html, str)
        self.assertIn("3dmol", html.lower())
        self.assertIn("#10B981", html)

        # Plotly figures
        fig_radar = build_bioavailability_radar_figure(self.report.admet_report)
        fig_egg = build_boiled_egg_figure(self.report.admet_report)
        fig_tox21 = build_tox21_bar_figure(self.report.aop_tox21_report)
        fig_s44 = build_safety44_heatmap_figure(self.report.off_target_report)
        for name, fig in [
            ("radar", fig_radar),
            ("boiled_egg", fig_egg),
            ("tox21", fig_tox21),
            ("safety44", fig_s44),
        ]:
            with self.subTest(figure=name):
                self.assertIsInstance(fig, go.Figure)

        # 2D SVG
        svg_ok = generate_2d_mol_svg(ERLOTINIB_SMILES)
        self.assertIn("<svg", svg_ok.lower())
        svg_bad = generate_2d_mol_svg("NOT_A_VALID_SMILES###")
        self.assertEqual(svg_bad, "")

        # Pillow PNG summary charts
        charts = build_pdf_summary_charts(self.report)
        self.assertIsInstance(charts, dict)
        self.assertGreaterEqual(len(charts), 2)
        for chart_name, stream in charts.items():
            with self.subTest(chart=chart_name):
                self.assertIsInstance(stream, io.BytesIO)
                stream.seek(0)
                img = Image.open(stream)
                self.assertEqual(img.format, "PNG")
                self.assertGreater(img.width, 100)
                self.assertGreater(img.height, 80)

    def test_build_safety_pdf_empty_and_with_charts_and_screenshots(self):
        from reporting.pdf_generator import build_safety_pdf
        from safety.pipeline import load_training_manifest
        from safety.visualization import build_pdf_summary_charts

        payload = self.report.to_dict()
        payload["training_manifest"] = load_training_manifest()

        # 1) Without plots/screenshots
        pdf_plain = build_safety_pdf(payload, plots=None, screenshots=[])
        self.assertIsInstance(pdf_plain, bytes)
        self.assertTrue(pdf_plain.startswith(b"%PDF-"))
        self.assertGreater(len(pdf_plain), 2000)

        # 2) With Pillow charts + sample base64 PNG screenshot
        charts = build_pdf_summary_charts(self.report)
        screenshots = [_make_sample_png_b64()]
        pdf_full = build_safety_pdf(payload, plots=charts, screenshots=screenshots)
        self.assertIsInstance(pdf_full, bytes)
        self.assertTrue(pdf_full.startswith(b"%PDF-"))
        self.assertGreater(len(pdf_full), len(pdf_plain))

        # Parse with pypdf and verify key scientific content & guardrails
        reader = PdfReader(io.BytesIO(pdf_full))
        self.assertGreaterEqual(len(reader.pages), 2, "Expected multi-page Tab 4 PDF report")
        text = _extract_pdf_text(pdf_full)
        text_lower = text.lower()

        # Verify no raw ": None" placeholders leaked into PDF text
        self.assertIsNone(
            re.search(r":\s*None\b", text),
            "Raw 'None' placeholder leaked into Tab 4 PDF text",
        )

        # Verify required scientific content & guardrails
        for token in (
            "orthosteric",
            "aakjlrggtjkamg",
            "dual-axis",
            "herg",
            "dili",
            "clastogen",
            "ghs",
            "tox21",
            "clintox",
            "proctor",
            "safety44",
            "0.33",
            "sider",
        ):
            with self.subTest(pdf_token=token):
                self.assertIn(token, text_lower, f"Expected '{token}' in extracted Tab 4 PDF text")

        self.assertTrue(
            "cold-start" in text_lower or "csk-ddi" in text_lower,
            "Expected CSK-DDI / cold-start warning in extracted Tab 4 PDF text",
        )


# ── 4. Streamlit AppTest & Session-State Invalidation ────────────────────────


def _run_render_safety_tab_app():
    from safety.ui import render_safety_tab

    render_safety_tab()


class TestTab4StreamlitAppTestAndInvalidation(unittest.TestCase):
    """Verify full app.py 4-tab AppTest, render_safety_tab with/without models, and state invalidation."""

    def test_app_py_renders_all_4_tabs_without_exception(self):
        app = AppTest.from_file(str(REPO_ROOT / "app.py"))
        app.run(timeout=60)
        self.assertFalse(app.exception, [str(e.value) for e in app.exception])
        self.assertGreaterEqual(len(app.tabs), 4, f"Expected >= 4 top-level tabs in app.py, got {len(app.tabs)}")

    def test_render_safety_tab_with_preloaded_report_and_provenance(self):
        from safety.pipeline import build_context_from_docking_run, run_tab4_analysis

        ctx = build_context_from_docking_run(
            str(DOCK_1M17_DIR),
            daily_dose_mg=150.0,
            free_cmax_uM=0.1,
            is_covalent_intended=False,
        )
        report = run_tab4_analysis(ctx, enable_online_annotation=False, run_enm=True, run_pockets=True)

        app = AppTest.from_function(_run_render_safety_tab_app)
        app.session_state["current_tab4_result"] = report
        app.session_state["safety_screenshots"] = []
        app.run(timeout=60)

        self.assertFalse(app.exception, [str(e.value) for e in app.exception])
        all_text = _collect_apptest_text(app).lower()
        self.assertIn("orthosteric", all_text)
        self.assertIn("proctor", all_text)
        self.assertTrue("frontier" in all_text or "half-life" in all_text or "clearance" in all_text)
        self.assertGreaterEqual(len(app.tabs), 4, f"Expected 4 Tab 4 sub-tabs, got {len(app.tabs)}")

        # Also test interactive CTA execution via Saved Docking Run
        app_cta = AppTest.from_function(_run_render_safety_tab_app)
        app_cta.run(timeout=60)
        self.assertFalse(app_cta.exception, [str(e.value) for e in app_cta.exception])
        run_btn = next((b for b in app_cta.button if "run comprehensive" in str(b.label).lower()), None)
        self.assertIsNotNone(run_btn, f"Expected primary Run CTA button, found {[b.label for b in app_cta.button]}")
        run_btn.click().run(timeout=60)
        self.assertFalse(app_cta.exception, [str(e.value) for e in app_cta.exception])
        self.assertIsNotNone(app_cta.session_state["current_tab4_result"])

    def test_render_safety_tab_missing_models_banner(self):
        import safety.pipeline as sp
        import safety.ui as sui

        with tempfile.TemporaryDirectory() as empty_dir:
            empty_path = Path(empty_dir)
            app = AppTest.from_function(_run_render_safety_tab_app)
            with patch.object(sp, "DEFAULT_MODELS_DIR", empty_path), \
                 patch.object(sui, "DEFAULT_MODELS_DIR", empty_path, create=True):
                app.run(timeout=60)

            self.assertFalse(app.exception, [str(e.value) for e in app.exception])
            warn_text = "\n".join(str(w.value) for w in app.warning)
            self.assertIn(
                "train_tab4_models.py",
                warn_text,
                f"Expected missing-models banner referencing train_tab4_models.py, got warnings: {warn_text}",
            )

    def test_invalidate_dependent_results_clears_tab4_state(self):
        import streamlit as st
        from analysis.ui import initialize_session_state, invalidate_dependent_results

        mock_state: Dict[str, object] = {
            "current_tab4_result": {"dummy": True},
            "safety_screenshots": ["data:image/png;base64,abc"],
            "tab4_input_fingerprint": "fp123",
        }
        with patch.object(st, "session_state", mock_state):
            invalidate_dependent_results("test protein change")
            self.assertNotIn("current_tab4_result", mock_state)
            self.assertNotIn("safety_screenshots", mock_state)
            self.assertNotIn("tab4_input_fingerprint", mock_state)

        # Also verify initialize_session_state seeds the Tab 4 keys
        fresh_state: Dict[str, object] = {}
        with patch.object(st, "session_state", fresh_state):
            initialize_session_state()
            self.assertIn("safety_screenshots", fresh_state)
            self.assertIn("current_tab4_result", fresh_state)


if __name__ == "__main__":
    unittest.main()
