"""End-to-end Phase 5 verification tests for Bio-Impact Analyzer Tab 4 on real EGFR
systems: WT EGFR (1M17) + Erlotinib, T790M Mutant EGFR (2JIT) + Erlotinib,
optional Tab 3 MD trajectory linkage (md_20261119_colab_1ns), pypdf + PyMuPDF
PDF rendering validation, full Tab 4 AST wiki/*.md traceability audit, and pin preservation.
"""

from __future__ import annotations

import ast
import importlib.metadata
import io
import json
import re
import subprocess
import tempfile
import unittest
from pathlib import Path
from typing import Any, Dict, List

import pymupdf
from pypdf import PdfReader

REPO_ROOT = Path(__file__).resolve().parents[1]
VALIDATION_ARTIFACTS_DIR = REPO_ROOT / "artifacts" / "tab4_validation"
VALIDATE_SCRIPT = REPO_ROOT / "scripts" / "validate_tab4_egfr.py"


def _verify_pdf_bytes_and_render(pdf_path: Path, test_case: unittest.TestCase) -> Dict[str, Any]:
    """Verify PDF bytes via both pypdf (text/guardrails) and PyMuPDF (pixmap rendering)."""
    test_case.assertTrue(pdf_path.is_file(), f"Missing PDF artifact: {pdf_path}")
    raw = pdf_path.read_bytes()
    test_case.assertTrue(raw.startswith(b"%PDF-"), f"Invalid PDF header in {pdf_path}")

    # 1. pypdf text extraction & guardrail checks
    reader = PdfReader(io.BytesIO(raw))
    n_pages = len(reader.pages)
    test_case.assertGreaterEqual(n_pages, 4, f"Expected >= 4 pages in {pdf_path}, got {n_pages}")
    full_text = "\n".join((p.extract_text() or "") for p in reader.pages)
    test_case.assertIsNone(
        re.search(r":\s*None\b", full_text),
        f"Raw ': None' placeholder leaked into {pdf_path}",
    )
    text_lower = full_text.lower()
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
        test_case.assertIn(token, text_lower, f"Missing guardrail/token '{token}' in {pdf_path}")
    test_case.assertTrue(
        "cold-start" in text_lower or "csk-ddi" in text_lower,
        f"Missing CSK-DDI / cold-start caveat in {pdf_path}",
    )

    # 2. PyMuPDF (fitz) page-by-page rasterization check
    doc = pymupdf.open(stream=raw, filetype="pdf")
    try:
        test_case.assertEqual(len(doc), n_pages)
        for idx, page in enumerate(doc):
            pix = page.get_pixmap(dpi=72)
            test_case.assertGreater(pix.width, 0, f"Zero-width pixmap on page {idx + 1} of {pdf_path}")
            test_case.assertGreater(pix.height, 0, f"Zero-height pixmap on page {idx + 1} of {pdf_path}")
    finally:
        doc.close()

    return {"pages": n_pages, "bytes": len(raw)}


class TestPhase5FullTraceabilityAndPreservation(unittest.TestCase):
    """Full AST wiki/*.md traceability audit across all Tab 4 packages + scripts, and pin preservation."""

    def test_all_tab4_packages_and_scripts_have_wiki_docstring_citations(self):
        target_files: List[Path] = []
        for pkg in ("safety", "pockets", "qsar", "admet", "toxicity", "offtarget"):
            pkg_dir = REPO_ROOT / pkg
            self.assertTrue(pkg_dir.is_dir(), f"Missing Tab 4 package directory: {pkg_dir}")
            target_files.extend(sorted(pkg_dir.rglob("*.py")))

        for script_rel in ("scripts/train_tab4_models.py", "scripts/validate_tab4_egfr.py"):
            script_path = REPO_ROOT / script_rel
            self.assertTrue(script_path.is_file(), f"Missing Tab 4 script: {script_path}")
            target_files.append(script_path)

        wiki_pattern = re.compile(r"wiki/[a-zA-Z0-9_\-]+\.md")
        for py_file in target_files:
            with self.subTest(file=str(py_file.relative_to(REPO_ROOT))):
                tree = ast.parse(py_file.read_text(encoding="utf-8"), filename=str(py_file))
                doc = ast.get_docstring(tree)
                self.assertIsNotNone(doc, f"Missing top module docstring in {py_file}")
                citations = wiki_pattern.findall(doc or "")
                self.assertGreater(len(citations), 0, f"No wiki/*.md citation in {py_file}")
                for rel_wiki in citations:
                    self.assertTrue(
                        (REPO_ROOT / rel_wiki).is_file(),
                        f"{py_file} cites non-existent wiki page: {rel_wiki}",
                    )

        self.assertGreaterEqual(len(target_files), 28)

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


class TestPhase5E2EEGFRValidation(unittest.TestCase):
    """End-to-end offline EGFR validation (1M17 WT, 2JIT T790M, MD linkage, pypdf+PyMuPDF PDFs)."""

    def test_run_egfr_validation_end_to_end_in_temp_dir(self):
        from scripts.validate_tab4_egfr import run_egfr_validation

        with tempfile.TemporaryDirectory() as tmpdir:
            out_dir = Path(tmpdir)
            summary = run_egfr_validation(output_dir=out_dir)
            self.assertIsInstance(summary, dict)
            self.assertTrue(summary.get("all_passed", True), f"Validation did not pass: {summary}")

            # Verify JSON summary written in out_dir
            summary_json_path = out_dir / "egfr_validation_summary.json"
            self.assertTrue(summary_json_path.is_file(), "Missing egfr_validation_summary.json in output_dir")
            parsed_summary = json.loads(summary_json_path.read_text(encoding="utf-8"))
            self.assertIsInstance(parsed_summary, dict)

            # Verify 1M17 WT EGFR metrics
            s1 = summary["system_1_1m17_wt"]
            self.assertEqual(s1["pocket"]["functional_class"], "Orthosteric (Active Site)")
            self.assertGreaterEqual(int(s1["pocket"]["residue_count"]), 14)
            self.assertEqual(s1["pocket"]["residue_tier"], ">=14 Reliable")
            self.assertGreater(float(s1["pocket"]["druggability_score"]), 0.5)
            self.assertLess(float(s1["ligand_warm_runtime_ms"]), 2000.0)
            self.assertEqual(s1["modules"]["curation"]["inchikey"], "AAKJLRGGTJKAMG-UHFFFAOYSA-N")
            self.assertEqual(int(s1["modules"]["admet"]["tier2_endpoint_count"]), 11)
            self.assertTrue(s1["modules"]["toxicity"]["herg"]["safety_margin_adequate"])
            self.assertTrue(s1["modules"]["toxicity"]["dili"]["rule_of_two_triggered"])
            self.assertTrue(s1["modules"]["toxicity"]["dili"]["sensitivity_caveat_present"])
            self.assertTrue(s1["modules"]["toxicity"]["ames"]["clastogenicity_caveat_present"])
            self.assertEqual(int(s1["modules"]["toxicity"]["acute"]["analog_count"]), 3)
            self.assertEqual(int(s1["modules"]["toxicity"]["tox21"]["endpoint_count"]), 12)
            self.assertTrue(s1["modules"]["toxicity"]["tox21"]["non_apical_caveat_present"])
            self.assertTrue(s1["modules"]["toxicity"]["clintox"]["proctor_caveat_present"])
            self.assertEqual(int(s1["modules"]["offtarget_ddi"]["targets_screened"]), 44)
            self.assertTrue(s1["modules"]["offtarget_ddi"]["disclaimers_verified"])

            # Verify 2JIT T790M mutant EGFR metrics
            s2 = summary["system_2_2jit_t790m"]
            self.assertEqual(s2["pocket"]["functional_class"], "Orthosteric (Active Site)")
            self.assertGreaterEqual(int(s2["pocket"]["residue_count"]), 14)
            self.assertEqual(s2["pocket"]["residue_tier"], ">=14 Reliable")
            self.assertGreater(float(s2["pocket"]["druggability_score"]), 0.5)
            self.assertLess(float(s2["ligand_warm_runtime_ms"]), 2000.0)

            # Verify MD linkage & <200 frames guardrail
            s3 = summary["system_3_md_linkage"]
            self.assertEqual(int(s3["total_frames_in_pdb"]), 201)
            self.assertEqual(int(s3["full_md_frames_analyzed"]), 201)
            self.assertTrue(
                bool(s3["sub200_guardrail_check"]["insufficient_sampling_caveat_triggered"]),
                f"Expected <200 frames warning verified in MD section: {s3}",
            )

            # Verify both generated PDFs with pypdf + PyMuPDF
            _verify_pdf_bytes_and_render(out_dir / "egfr_1m17_erlotinib_safety_report.pdf", self)
            _verify_pdf_bytes_and_render(out_dir / "egfr_2jit_erlotinib_safety_report.pdf", self)

    def test_no_circular_import_when_importing_pockets_before_safety(self):
        """Regression guard for #47/#49: importing pockets.* before safety.pipeline must not raise ImportError."""
        import sys

        proc = subprocess.run(
            [
                sys.executable,
                "-c",
                "import pockets.cryptic, pockets.classifier, safety.pipeline; "
                "from safety import run_tab4_analysis, Tab4Report; "
                "assert callable(run_tab4_analysis)",
            ],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, f"Circular import regression:\n{proc.stderr}")

    def test_cli_generated_validation_artifacts_exist_and_are_valid(self):
        pdf_1m17 = VALIDATION_ARTIFACTS_DIR / "egfr_1m17_erlotinib_safety_report.pdf"
        pdf_2jit = VALIDATION_ARTIFACTS_DIR / "egfr_2jit_erlotinib_safety_report.pdf"
        summary_json = VALIDATION_ARTIFACTS_DIR / "egfr_validation_summary.json"

        self.assertTrue(summary_json.is_file(), f"Missing CLI summary JSON: {summary_json}")
        data = json.loads(summary_json.read_text(encoding="utf-8"))
        self.assertIsInstance(data, dict)
        self.assertTrue(data.get("all_passed", True))

        _verify_pdf_bytes_and_render(pdf_1m17, self)
        _verify_pdf_bytes_and_render(pdf_2jit, self)


if __name__ == "__main__":
    unittest.main()
