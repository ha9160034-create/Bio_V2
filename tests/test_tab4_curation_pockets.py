"""Comprehensive offline verification tests for Tab 4 Phase 1:
Environment preservation, wiki traceability, ChEMBL structure curation
(qsar/curation.py), and Functional Pocket Classification (pockets/).
"""

from __future__ import annotations

import ast
import importlib
import importlib.metadata
import math
import os
import re
import subprocess
import sys
import tempfile
import time
import unittest
from pathlib import Path
from typing import List

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
DOCK_1M17_DIR = REPO_ROOT / "docking_runs" / "dock_1M17_20261107_182009_93c6a4"
PDB_2JIT_PATH = REPO_ROOT / "docking_runs" / "_2JIT_source.pdb"
MD_TRAJ_PATH = REPO_ROOT / "md_runs" / "md_20261119_colab_1ns" / "trajectory_pbc_fit.pdb"

# Erlotinib free base and HCl salt
ERLOTINIB_FREE_BASE = "COCCOC1=C(C=C2C(=C1)C(=NC=N2)NC3=CC=CC(=C3)C#C)OCCOC"
ERLOTINIB_HCL = f"{ERLOTINIB_FREE_BASE}.Cl"


# ── 1. Environment & Preservation Check ──────────────────────────────────────


class TestEnvironmentAndPreservation(unittest.TestCase):
    """Verify pinned RDKit/NumPy preservation, untouched constraints.txt, and Tab 4 imports."""

    def test_rdkit_and_numpy_versions_preserved(self):
        """rdkit==2026.3.5 and numpy==2.2.6 must remain intact in .venv."""
        import numpy as np
        import rdkit
        from packaging.version import Version

        rdkit_meta = importlib.metadata.version("rdkit")
        numpy_meta = importlib.metadata.version("numpy")

        self.assertEqual(
            Version(rdkit_meta),
            Version("2026.3.5"),
            f"Expected rdkit==2026.3.5, found metadata={rdkit_meta}, __version__={rdkit.__version__}",
        )
        self.assertEqual(
            Version(numpy_meta),
            Version("2.2.6"),
            f"Expected numpy==2.2.6, found metadata={numpy_meta}, __version__={np.__version__}",
        )
        self.assertEqual(np.__version__, "2.2.6")

    def test_constraints_txt_untouched(self):
        """constraints.txt must have zero uncommitted git diff."""
        proc = subprocess.run(
            ["git", "diff", "constraints.txt"],
            cwd=str(REPO_ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, f"git diff failed: {proc.stderr}")
        self.assertEqual(
            proc.stdout.strip(),
            "",
            f"constraints.txt was modified:\n{proc.stdout}",
        )

    def test_required_tab4_runtime_packages_importable(self):
        """scikit-learn, joblib, xgboost, and chembl_structure_pipeline must be importable."""
        for mod_name in ("sklearn", "joblib", "xgboost", "chembl_structure_pipeline"):
            with self.subTest(module=mod_name):
                mod = importlib.import_module(mod_name)
                self.assertIsNotNone(mod)


# ── 2. Traceability Audit ────────────────────────────────────────────────────


class TestWikiTraceabilityAudit(unittest.TestCase):
    """Verify every new Python module in safety/, qsar/, pockets/ cites wiki/*.md in its top docstring."""

    def test_all_new_modules_have_wiki_docstring_citations(self):
        target_dirs = [REPO_ROOT / "safety", REPO_ROOT / "qsar", REPO_ROOT / "pockets"]
        wiki_pattern = re.compile(r"wiki/[a-zA-Z0-9_\-]+\.md")
        checked_files: List[Path] = []

        for pkg_dir in target_dirs:
            self.assertTrue(pkg_dir.is_dir(), f"Expected package directory missing: {pkg_dir}")
            for py_file in sorted(pkg_dir.rglob("*.py")):
                checked_files.append(py_file)
                source = py_file.read_text(encoding="utf-8")
                tree = ast.parse(source, filename=str(py_file))
                docstring = ast.get_docstring(tree)
                self.assertIsNotNone(
                    docstring,
                    f"Missing top module docstring in {py_file.relative_to(REPO_ROOT)}",
                )
                citations = wiki_pattern.findall(docstring or "")
                self.assertGreater(
                    len(citations),
                    0,
                    f"Top docstring in {py_file.relative_to(REPO_ROOT)} does not cite any wiki/*.md page.",
                )
                for rel_wiki in citations:
                    wiki_path = REPO_ROOT / rel_wiki
                    self.assertTrue(
                        wiki_path.is_file(),
                        f"{py_file.relative_to(REPO_ROOT)} cites non-existent wiki page: {rel_wiki}",
                    )

        self.assertGreaterEqual(len(checked_files), 8, "Expected at least 8 Python modules across safety/qsar/pockets")


# ── 3. Schemas & Structure Curation (qsar/curation.py) ───────────────────────


class TestSchemasAndStructureCuration(unittest.TestCase):
    """Verify safety.schemas dataclasses and 3-Stage ChEMBL Structure Curation + Fourches deduplication."""

    def test_schemas_dataclasses_and_to_dict(self):
        from safety.schemas import (
            CuratedMolecule,
            PocketAnalysisReport,
            PocketCandidate,
            PocketDescriptor,
            Tab4InputContext,
        )

        ctx = Tab4InputContext(pdb_id="1M17", raw_smiles=ERLOTINIB_HCL)
        self.assertIsInstance(ctx.to_dict(), dict)
        self.assertEqual(ctx.to_dict()["pdb_id"], "1M17")

        cm = CuratedMolecule(raw_smiles=ERLOTINIB_HCL)
        self.assertIsInstance(cm.to_dict(), dict)

        pd_desc = PocketDescriptor(volume_a3=420.0)
        self.assertIsInstance(pd_desc.to_dict(), dict)

        pc = PocketCandidate(
            pocket_id="P1",
            rank=1,
            engine_used="PurePython-AlphaSphere",
            center=(0.0, 0.0, 0.0),
            residues=["A:721"],
            descriptors=pd_desc,
        )
        self.assertIsInstance(pc.to_dict(), dict)

        rep = PocketAnalysisReport(pdb_id="1M17", engine_used="PurePython-AlphaSphere")
        self.assertIsInstance(rep.to_dict(), dict)

    def test_salt_stripping_erlotinib_hcl_matches_free_base(self):
        """Erlotinib HCl -> neutral Erlotinib parent with identical InChIKey and salts_stripped=True."""
        from qsar.curation import curate_smiles

        res_free = curate_smiles(ERLOTINIB_FREE_BASE)
        res_hcl = curate_smiles(ERLOTINIB_HCL)

        self.assertTrue(res_free.is_valid, f"Free base invalid: {res_free}")
        self.assertTrue(res_hcl.is_valid, f"Erlotinib HCl invalid: {res_hcl}")
        self.assertEqual(res_hcl.pipeline_backend, "chembl_structure_pipeline")
        self.assertTrue(res_hcl.salts_stripped, "Expected salts_stripped=True for Erlotinib HCl")
        self.assertFalse(res_hcl.exclude_flag)
        self.assertNotIn(".", res_hcl.standardized_smiles)
        self.assertNotIn("Cl", res_hcl.standardized_smiles)
        self.assertEqual(res_hcl.inchikey, res_free.inchikey)
        self.assertEqual(len(res_hcl.inchikey_connectivity), 14)
        self.assertEqual(res_hcl.inchikey_connectivity, res_free.inchikey[:14])

    def test_organometallic_and_boron_exclusion(self):
        """Cisplatin (Pt) and >7 boron compounds must be excluded (exclude_flag=True, is_valid=False)."""
        from qsar.curation import curate_smiles

        for label, smi in [
            ("cisplatin_ionic", "N.N.[Cl-].[Cl-].[Pt+2]"),
            ("platinum_atom", "[Pt]"),
            ("ferrocene_like", "c1cccc1[Fe]c2cccc2"),
            ("polyborane_8B", "BBBBBBBB"),
        ]:
            with self.subTest(compound=label, smiles=smi):
                res = curate_smiles(smi)
                self.assertTrue(res.exclude_flag, f"Expected exclude_flag=True for {label}: {res}")
                self.assertFalse(res.is_valid, f"Expected is_valid=False for {label}: {res}")
                self.assertTrue(bool(res.exclude_reason), f"Expected non-empty exclude_reason for {label}")

    def test_invalid_smiles_and_score_7_rejection(self):
        """Invalid SMILES and Checker Score 7 molblocks must be rejected (is_valid=False)."""
        from qsar.curation import curate_molblock, curate_smiles

        res_bad = curate_smiles("NOT_A_VALID_SMILES###")
        self.assertFalse(res_bad.is_valid)

        # Wildcard element '*' triggers Checker Score 7 (fatal)
        res_star = curate_smiles("*CC(=O)O")
        self.assertFalse(res_star.is_valid)

        # Completely malformed molblock
        res_bad_mb = curate_molblock("INVALID MOLBLOCK CONTENT", raw_smiles="invalid")
        self.assertFalse(res_bad_mb.is_valid)

    def test_tautomer_and_chirality_preservation(self):
        """R/S stereocenters (e.g. R- vs S-thalidomide) must be preserved without destructive tautomerization."""
        from rdkit import Chem
        from qsar.curation import curate_smiles

        r_thalidomide = "O=C1CC[C@H](C(=O)N1)N2C(=O)c3ccccc3C2=O"
        s_thalidomide = "O=C1CC[C@@H](C(=O)N1)N2C(=O)c3ccccc3C2=O"

        res_r = curate_smiles(r_thalidomide)
        res_s = curate_smiles(s_thalidomide)

        self.assertTrue(res_r.is_valid, f"R-thalidomide invalid: {res_r}")
        self.assertTrue(res_s.is_valid, f"S-thalidomide invalid: {res_s}")
        self.assertNotEqual(
            res_r.inchikey,
            res_s.inchikey,
            "R- and S-thalidomide stereochemistry was destroyed during curation!",
        )
        self.assertEqual(res_r.inchikey_connectivity, res_s.inchikey_connectivity)

        mol_r = Chem.MolFromSmiles(res_r.standardized_smiles)
        mol_s = Chem.MolFromSmiles(res_s.standardized_smiles)
        chiral_r = Chem.FindMolChiralCenters(mol_r, includeUnassigned=True)
        chiral_s = Chem.FindMolChiralCenters(mol_s, includeUnassigned=True)
        self.assertEqual(len(chiral_r), 1)
        self.assertEqual(len(chiral_s), 1)
        self.assertNotEqual(chiral_r[0][1], chiral_s[0][1])
        self.assertIn(chiral_r[0][1], ("R", "S"))
        self.assertIn(chiral_s[0][1], ("R", "S"))

    def test_fourches_deduplication_regression_and_classification(self):
        """Salt + free base duplicates collapse on post-desalt InChIKey (median for reg; majority/drop-ties for clf)."""
        from qsar.curation import deduplicate_dataset

        # Regression: Erlotinib free base + Erlotinib HCl + Erlotinib mesylate -> 1 row with median
        reg_df = pd.DataFrame(
            {
                "smiles": [
                    ERLOTINIB_FREE_BASE,
                    ERLOTINIB_HCL,
                    f"{ERLOTINIB_FREE_BASE}.CS(=O)(=O)O",
                    "CC(=O)Oc1ccccc1C(=O)O",  # Aspirin
                    "N.N.[Cl-].[Cl-].[Pt+2]",  # Excluded organometallic
                ],
                "y": [7.0, 9.0, 8.0, 5.5, 6.0],
            }
        )
        dedup_reg, reg_stats = deduplicate_dataset(
            reg_df, smiles_col="smiles", target_col="y", task_type="regression"
        )
        self.assertEqual(len(dedup_reg), 2, f"Expected 2 unique parents, got:\n{dedup_reg}")
        self.assertIn("inchikey", dedup_reg.columns)
        self.assertIn("standardized_smiles", dedup_reg.columns)
        self.assertIsInstance(reg_stats, dict)

        # Check Erlotinib median is 8.0
        erlot_row = dedup_reg[dedup_reg["standardized_smiles"].str.contains("C#C")]
        self.assertEqual(len(erlot_row), 1)
        self.assertAlmostEqual(float(erlot_row["y"].iloc[0]), 8.0, places=5)

        # Classification: majority vote (2x1 vs 1x0 -> 1), exact tie (1x1 vs 1x0 -> dropped)
        aspirin = "CC(=O)Oc1ccccc1C(=O)O"
        aspirin_na = "CC(=O)Oc1ccccc1C(=O)[O-].[Na+]"
        clf_df = pd.DataFrame(
            {
                "smiles": [
                    ERLOTINIB_FREE_BASE,
                    ERLOTINIB_HCL,
                    f"{ERLOTINIB_FREE_BASE}.CS(=O)(=O)O",
                    aspirin,
                    aspirin_na,
                ],
                "y": [1, 1, 0, 1, 0],
            }
        )
        dedup_clf, clf_stats = deduplicate_dataset(
            clf_df, smiles_col="smiles", target_col="y", task_type="classification"
        )
        # Aspirin tie (1 vs 0) must be dropped, leaving only Erlotinib with majority label 1
        self.assertEqual(len(dedup_clf), 1, f"Expected tie dropped leaving 1 row, got:\n{dedup_clf}")
        self.assertEqual(int(dedup_clf["y"].iloc[0]), 1)
        self.assertIsInstance(clf_stats, dict)

    def test_chembl_bioactivity_filtering_guardrails(self):
        """Mixing IC50 + Ki raises ValueError; filters ASSAY_TYPE, confidence_score, exact relation, prodrugs, variants."""
        from qsar.curation import filter_chembl_activities

        sample_df = pd.DataFrame(
            {
                "standard_type": ["IC50", "IC50", "IC50", "IC50", "IC50", "IC50", "IC50"],
                "assay_type": ["B", "F", "B", "B", "B", "B", "B"],
                "target_type": ["SINGLE PROTEIN"] * 7,
                "confidence_score": [9, 9, 5, 9, 9, 9, 9],
                "standard_relation": ["=", "=", "=", ">", "=", "=", "="],
                "pchembl_value": [8.1, 7.5, 7.2, 6.0, 7.9, 8.3, float("nan")],
                "prodrug": [0, 0, 0, 0, 1, 0, 0],
                "variant_id": [None, None, None, None, None, "T790M", None],
            }
        )

        # Mixing IC50 and Ki in allowed_standard_types MUST raise ValueError
        with self.assertRaises(ValueError):
            filter_chembl_activities(sample_df, allowed_standard_types=("IC50", "Ki"))

        with self.assertRaises(ValueError):
            filter_chembl_activities(sample_df, allowed_standard_types=("IC50", "Kd"))

        # Valid filtering should retain ONLY row 0 (B, conf 9, '=', valid pchembl, non-prodrug, WT)
        filtered, stats = filter_chembl_activities(
            sample_df,
            allowed_standard_types=("IC50",),
            allowed_assay_types=("B",),
            min_confidence_score=8,
            require_exact_relation=True,
            exclude_prodrugs=True,
            allow_variants=False,
        )
        self.assertEqual(len(filtered), 1, f"Expected exactly 1 clean row, got:\n{filtered}")
        self.assertAlmostEqual(float(filtered["pchembl_value"].iloc[0]), 8.1, places=5)
        self.assertIsInstance(stats, dict)

        # Allowing variants should also keep row 5 (T790M)
        filtered_with_var, _ = filter_chembl_activities(
            sample_df,
            allowed_standard_types=("IC50",),
            allowed_assay_types=("B",),
            min_confidence_score=8,
            require_exact_relation=True,
            exclude_prodrugs=True,
            allow_variants=True,
        )
        self.assertEqual(len(filtered_with_var), 2)


# ── 4. Functional Pocket Classification (pockets/) ───────────────────────────


class TestFunctionalPocketClassification(unittest.TestCase):
    """Verify Module A pocket detection, PockDrug guardrails, AlloPred ENM, and cryptic MD tracking."""

    def test_1m17_wt_egfr_orthosteric_classification(self):
        """1M17 WT EGFR + Erlotinib docked pose -> Orthosteric (Active Site), >=14 Reliable, druggability > 0.5, <2.5s."""
        from pockets.classifier import classify_protein_pockets
        from safety.schemas import Tab4InputContext

        receptor_path = DOCK_1M17_DIR / "receptor_clean.pdb"
        ref_lig_path = DOCK_1M17_DIR / "reference_ligand.pdb"
        docked_pose_path = DOCK_1M17_DIR / "out_seed_42.pdbqt"

        self.assertTrue(receptor_path.is_file(), f"Missing fixture: {receptor_path}")
        self.assertTrue(ref_lig_path.is_file(), f"Missing fixture: {ref_lig_path}")
        self.assertTrue(docked_pose_path.is_file(), f"Missing fixture: {docked_pose_path}")

        ctx = Tab4InputContext(
            pdb_id="1M17",
            receptor_pdb_text=receptor_path.read_text(encoding="utf-8"),
            receptor_pdb_path=str(receptor_path),
            chain_id="A",
            docked_pose_pdbqt=docked_pose_path.read_text(encoding="utf-8"),
            ref_ligand_pdb=ref_lig_path.read_text(encoding="utf-8"),
            ligand_name="Erlotinib",
            raw_smiles=ERLOTINIB_FREE_BASE,
        )

        t0 = time.perf_counter()
        report = classify_protein_pockets(ctx, enable_online_annotation=False, run_enm=True)
        elapsed_s = time.perf_counter() - t0

        self.assertLess(elapsed_s, 2.5, f"1M17 classification exceeded 2.5s budget: {elapsed_s:.3f}s")
        self.assertTrue(bool(report.engine_used), "engine_used must be populated")
        self.assertGreater(len(report.pockets), 0, "Expected at least one detected pocket on 1M17")
        self.assertIsNotNone(report.docked_pocket_id, "Expected docked pocket to be matched on 1M17")
        self.assertEqual(report.docked_pocket_class, "Orthosteric (Active Site)")

        docked = next((p for p in report.pockets if p.pocket_id == report.docked_pocket_id), None)
        self.assertIsNotNone(docked)
        self.assertTrue(docked.is_docked_pocket)
        self.assertEqual(docked.functional_class, "Orthosteric (Active Site)")
        self.assertGreaterEqual(docked.residue_count, 14)
        self.assertEqual(docked.residue_tier, ">=14 Reliable")
        self.assertGreater(docked.druggability_score, 0.5)

    def test_2jit_t790m_mutant_egfr_orthosteric_classification(self):
        """2JIT T790M mutant EGFR -> ATP cleft detected and classified as Orthosteric (Active Site) with >=14 residues."""
        from pockets.classifier import classify_protein_pockets
        from safety.schemas import Tab4InputContext

        self.assertTrue(PDB_2JIT_PATH.is_file(), f"Missing fixture: {PDB_2JIT_PATH}")

        ctx = Tab4InputContext(
            pdb_id="2JIT",
            receptor_pdb_text=PDB_2JIT_PATH.read_text(encoding="utf-8"),
            receptor_pdb_path=str(PDB_2JIT_PATH),
            chain_id="A",
        )

        report = classify_protein_pockets(ctx, enable_online_annotation=False, run_enm=True)
        self.assertGreater(len(report.pockets), 0)

        ortho_pockets = [
            p for p in report.pockets if p.functional_class == "Orthosteric (Active Site)"
        ]
        self.assertGreater(
            len(ortho_pockets),
            0,
            f"No Orthosteric (Active Site) pocket detected on 2JIT. Got: "
            f"{[(p.pocket_id, p.functional_class, p.residue_count, p.druggability_score) for p in report.pockets[:5]]}",
        )
        self.assertTrue(
            any(p.residue_count >= 14 for p in ortho_pockets),
            f"Expected at least one Orthosteric pocket on 2JIT with >=14 residues; got {[p.residue_count for p in ortho_pockets]}",
        )

    def test_pockdrug_residue_count_guardrails(self):
        """Synthetic <10, 10-13, and >=14 residue counts map to exact PockDrug tiers and <10 decoy classification."""
        from pockets.classifier import assign_pocket_functional_class
        from pockets.descriptors import classify_residue_tier

        for count in (6, 9):
            tier, warns = classify_residue_tier(count)
            self.assertEqual(tier, "<10 Decoy/Inert")
            self.assertGreater(len(warns), 0, f"Expected warning for {count} residues (<10)")

        for count in (10, 13):
            tier, warns = classify_residue_tier(count)
            self.assertEqual(tier, "10-13 Caution")
            self.assertGreater(len(warns), 0, f"Expected caution warning for {count} residues (10-13)")

        for count in (14, 25):
            tier, warns = classify_residue_tier(count)
            self.assertEqual(tier, ">=14 Reliable")
            self.assertEqual(warns, [])

        # Verify classifier hard-enforces "Inert / Low-Druggability Cavity" for synthetic <10-residue pocket
        # even if druggability_score and catalytic overlaps look high.
        fclass, conf, notes = assign_pocket_functional_class(
            residue_count=7,
            druggability_score=0.90,
            ad_inlier=True,
            mcsa_overlap=["A:813"],
            uniprot_overlap=["A:721", "A:769", "A:831"],
            co_crystal_overlap=["A:721", "A:769", "A:831", "A:832"],
            catalytic_propensity_mean=2.5,
            allosteric_score=0.8,
            asd_annotation_source="",
            enm_coupling_e200=None,
            enm_is_top_coupled=False,
            is_md_emergent_cryptic=False,
            md_occupancy_frac=None,
            md_volume_max_a3=None,
            static_volume_a3=120.0,
            rank=1,
            has_any_db_annotation=True,
        )
        self.assertEqual(fclass, "Inert / Low-Druggability Cavity")
        self.assertEqual(conf, "Low")
        self.assertTrue(any("<10" in n for n in notes))

    def test_allopred_enm_perturbation_on_1m17(self):
        """AlloPred ENM perturbation runs cleanly on 1M17 and produces finite E_200 / E_all values."""
        from pockets.classifier import classify_protein_pockets
        from safety.schemas import Tab4InputContext

        receptor_path = DOCK_1M17_DIR / "receptor_clean.pdb"
        ref_lig_path = DOCK_1M17_DIR / "reference_ligand.pdb"
        docked_pose_path = DOCK_1M17_DIR / "out_seed_42.pdbqt"

        ctx = Tab4InputContext(
            pdb_id="1M17",
            receptor_pdb_text=receptor_path.read_text(encoding="utf-8"),
            receptor_pdb_path=str(receptor_path),
            chain_id="A",
            docked_pose_pdbqt=docked_pose_path.read_text(encoding="utf-8"),
            ref_ligand_pdb=ref_lig_path.read_text(encoding="utf-8"),
        )
        report = classify_protein_pockets(ctx, enable_online_annotation=False, run_enm=True)

        non_ortho_with_enm = [
            p for p in report.pockets if p.enm_coupling_e200 is not None or p.enm_coupling_eall is not None
        ]
        self.assertGreater(
            len(non_ortho_with_enm),
            0,
            "Expected AlloPred ENM coupling metrics (enm_coupling_e200 / enm_coupling_eall) to be populated on 1M17",
        )
        for p in non_ortho_with_enm:
            if p.enm_coupling_e200 is not None:
                self.assertTrue(math.isfinite(p.enm_coupling_e200))
            if p.enm_coupling_eall is not None:
                self.assertTrue(math.isfinite(p.enm_coupling_eall))

    def test_cryptic_md_tracker_and_200_frame_warning(self):
        """Cryptic MD tracker runs on trajectory_pbc_fit.pdb and warns when frame count < 200."""
        from pockets.classifier import classify_protein_pockets
        from pockets.cryptic import analyze_md_trajectory_pockets
        from pockets.detectors import detect_pockets
        from safety.schemas import Tab4InputContext

        self.assertTrue(MD_TRAJ_PATH.is_file(), f"Missing MD fixture: {MD_TRAJ_PATH}")

        receptor_path = DOCK_1M17_DIR / "receptor_clean.pdb"
        receptor_text = receptor_path.read_text(encoding="utf-8")

        # 1) Direct call on the real trajectory_pbc_fit.pdb (201 frames total) subsampled to 12 frames (<200)
        raw_pockets, _, _, _, _ = detect_pockets(
            pdb_text=receptor_text,
            pdb_path=str(receptor_path),
            chain_id="A",
            prefer_external=False,
        )
        summary = analyze_md_trajectory_pockets(
            trajectory_pdb_path=str(MD_TRAJ_PATH),
            static_pockets=raw_pockets[:3],
            chain_id="A",
            max_frames_to_analyze=12,
        )
        self.assertEqual(summary.total_frames_in_file, 201)
        self.assertEqual(summary.md_frames_analyzed, 12)
        self.assertGreater(len(summary.static_pocket_metrics), 0)
        self.assertRegex(
            " | ".join(summary.warnings),
            r"200",
            f"Expected mandatory '< 200 frames' insufficient-sampling warning, got: {summary.warnings}",
        )

        # 2) End-to-end classify_protein_pockets with a short 8-frame slice
        short_lines: List[str] = []
        model_count = 0
        with MD_TRAJ_PATH.open("r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("MODEL"):
                    model_count += 1
                    if model_count > 8:
                        break
                short_lines.append(line)

        self.assertGreaterEqual(model_count, 5, "Expected multiple MODEL frames in trajectory_pbc_fit.pdb")

        with tempfile.NamedTemporaryFile(mode="w", suffix=".pdb", delete=False, encoding="utf-8") as tmp:
            tmp.writelines(short_lines)
            short_traj_path = tmp.name

        try:
            ctx = Tab4InputContext(
                pdb_id="1M17",
                receptor_pdb_text=receptor_text,
                receptor_pdb_path=str(receptor_path),
                chain_id="A",
                md_trajectory_pdb_path=short_traj_path,
            )
            report = classify_protein_pockets(ctx, enable_online_annotation=False, run_enm=False)
            self.assertGreater(report.md_frames_analyzed, 0)
            self.assertLess(report.md_frames_analyzed, 200)
            joined_warnings = " | ".join(report.warnings)
            self.assertRegex(
                joined_warnings,
                r"200",
                f"Expected mandatory '< 200 frames' insufficient-sampling warning, got warnings: {report.warnings}",
            )
        finally:
            if os.path.exists(short_traj_path):
                os.remove(short_traj_path)

    def test_gridbox_over_27000_warning(self):
        """GridBox volume > 27,000 A^3 must surface an explicit warning."""
        from docking.models import GridBox
        from pockets.classifier import classify_protein_pockets
        from safety.schemas import Tab4InputContext

        receptor_path = DOCK_1M17_DIR / "receptor_clean.pdb"
        oversized_box = GridBox(
            center_x=22.0,
            center_y=0.0,
            center_z=53.0,
            size_x=35.0,
            size_y=35.0,
            size_z=35.0,  # 42,875 A^3 > 27,000 A^3
        )
        ctx = Tab4InputContext(
            pdb_id="1M17",
            receptor_pdb_text=receptor_path.read_text(encoding="utf-8"),
            receptor_pdb_path=str(receptor_path),
            chain_id="A",
            grid_box=oversized_box,
        )
        report = classify_protein_pockets(ctx, enable_online_annotation=False, run_enm=False)
        joined_warnings = " | ".join(report.warnings)
        self.assertRegex(
            joined_warnings,
            r"27,?000",
            f"Expected GridBox > 27,000 A^3 warning, got warnings: {report.warnings}",
        )


if __name__ == "__main__":
    unittest.main()
