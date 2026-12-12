"""Comprehensive offline verification tests for Tab 4 Phase 2:
QSAR Features/Splits/Dual-Axis AD (qsar/), ADMET Tier-1/Tier-2 (admet/),
Comprehensive Toxicity (toxicity/), trained TDC artifacts (models/tab4/),
training manifest provenance, and warm inference latency gate.
"""

from __future__ import annotations

import ast
import importlib.metadata
import json
import math
import re
import subprocess
import tempfile
import time
import unittest
import warnings
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
from rdkit import Chem

REPO_ROOT = Path(__file__).resolve().parents[1]
MODELS_DIR = REPO_ROOT / "models" / "tab4"
ADMET_MODELS_DIR = MODELS_DIR / "admet"
TOX_MODELS_DIR = MODELS_DIR / "toxicity"
MANIFEST_PATH = MODELS_DIR / "training_manifest.json"

ERLOTINIB_SMILES = "COCCOC1=C(C=C2C(=C1)C(=NC=N2)NC3=CC=CC(=C3)C#C)OCCOC"
OSIMERTINIB_SMILES = "COc1cc(N(C)CCN(C)C)c(NC(=O)C=C)cc1Nc2nccc(n2)c3cn(C)c4ccccc34"
ASPIRIN_SMILES = "CC(=O)Oc1ccccc1C(=O)O"
CAFFEINE_SMILES = "Cn1cnc2c1c(=O)n(C)c(=O)n2C"
NITROBENZENE_SMILES = "O=[N+]([O-])c1ccccc1"
STERIC_NITROBENZENE_SMILES = "CC(C)(C)c1cccc(C(C)(C)C)c1[N+](=O)[O-]"  # 2,6-di-tert-butyl-nitrobenzene
# Exotic fluorinated polyether macrocycle guaranteed to be Out-of-Domain (maxTC << 0.30)
EXOTIC_OOD_SMILES = "FC(F)(F)C1(F)OC(F)(F)C(F)(C(F)(F)F)OC(F)(F)C(F)(F)OC(F)(F)C(F)(C(F)(F)F)O1"


# ── 1. Traceability & Environment Preservation Audit ─────────────────────────


class TestPhase2TraceabilityAndEnvironment(unittest.TestCase):
    """Verify wiki/*.md traceability across Phase 2 modules and preserved RDKit/NumPy pins."""

    def test_all_phase2_modules_have_wiki_docstring_citations(self):
        target_files: List[Path] = []
        for pkg in ("qsar", "admet", "toxicity"):
            pkg_dir = REPO_ROOT / pkg
            self.assertTrue(pkg_dir.is_dir(), f"Missing package directory: {pkg_dir}")
            target_files.extend(sorted(pkg_dir.rglob("*.py")))

        train_script = REPO_ROOT / "scripts" / "train_tab4_models.py"
        self.assertTrue(train_script.is_file(), f"Missing training script: {train_script}")
        target_files.append(train_script)

        wiki_pattern = re.compile(r"wiki/[a-zA-Z0-9_\-]+\.md")
        for py_file in target_files:
            with self.subTest(file=str(py_file.relative_to(REPO_ROOT))):
                source = py_file.read_text(encoding="utf-8")
                tree = ast.parse(source, filename=str(py_file))
                docstring = ast.get_docstring(tree)
                self.assertIsNotNone(docstring, f"Missing top module docstring in {py_file}")
                citations = wiki_pattern.findall(docstring or "")
                self.assertGreater(len(citations), 0, f"No wiki/*.md citation in {py_file}")
                for rel_wiki in citations:
                    self.assertTrue(
                        (REPO_ROOT / rel_wiki).is_file(),
                        f"{py_file} cites missing wiki page: {rel_wiki}",
                    )

        self.assertGreaterEqual(len(target_files), 12)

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


# ── 2. QSAR Features, Splits & Dual-Axis AD ──────────────────────────────────


class TestQSARFeaturesSplitsAndAD(unittest.TestCase):
    """Verify qsar/features.py, qsar/splitting.py, and qsar/applicability_domain.py."""

    def test_features_morgan_generator_and_descriptors_and_guardrails(self):
        from qsar.features import (
            DESCRIPTOR_NAMES,
            check_topliss_costello,
            compute_morgan_bitvect,
            compute_morgan_fp,
            compute_rdkit_2d_descriptors,
            featurize_molecule,
            featurize_smiles_list,
            prune_collinear_descriptors,
        )

        self.assertGreaterEqual(len(DESCRIPTOR_NAMES), 150)
        mol = Chem.MolFromSmiles(ERLOTINIB_SMILES)
        self.assertIsNotNone(mol)

        # Zero RDKit deprecation warnings from GetMorganGenerator
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            fp1 = compute_morgan_fp(mol, radius=2, nbits=2048)
            fp2 = compute_morgan_fp(mol, radius=2, nbits=2048)
            bv = compute_morgan_bitvect(mol, radius=2, nbits=2048)

        dep_warns = [w for w in caught if issubclass(w.category, DeprecationWarning)]
        self.assertEqual(len(dep_warns), 0, f"Unexpected deprecation warnings: {dep_warns}")

        self.assertEqual(fp1.shape, (2048,))
        self.assertEqual(fp1.dtype, np.uint8)
        self.assertTrue(np.array_equal(fp1, fp2))
        self.assertTrue(set(np.unique(fp1)).issubset({0, 1}))
        self.assertGreater(int(fp1.sum()), 20)
        self.assertEqual(bv.GetNumBits(), 2048)

        desc = compute_rdkit_2d_descriptors(mol)
        self.assertEqual(desc.shape, (len(DESCRIPTOR_NAMES),))
        self.assertEqual(desc.dtype, np.float32)
        finite_frac = float(np.isfinite(desc).mean())
        self.assertGreater(finite_frac, 0.95)

        comb, bits, raw = featurize_molecule(mol)
        self.assertEqual(comb.dtype, np.float32)
        self.assertEqual(bits.shape, (2048,))
        self.assertEqual(raw.shape, (len(DESCRIPTOR_NAMES),))

        X_all, bits_all, raw_all = featurize_smiles_list([ERLOTINIB_SMILES, ASPIRIN_SMILES, CAFFEINE_SMILES])
        self.assertEqual(X_all.shape[0], 3)
        self.assertEqual(bits_all.shape, (3, 2048))
        self.assertEqual(raw_all.shape, (3, len(DESCRIPTOR_NAMES)))

        # Collinearity pruning: col 1 = 2 * col 0 (r^2 = 1.0 > 0.8) must be pruned
        rng = np.random.default_rng(42)
        c0 = rng.normal(size=100)
        c1 = 2.0 * c0 + 1e-6
        c2 = rng.normal(size=100)
        X_col = np.column_stack([c0, c1, c2]).astype(np.float32)
        kept = prune_collinear_descriptors(X_col, threshold_r2=0.8)
        self.assertEqual(len(kept), 2, f"Expected 2 non-collinear columns kept, got {kept}")
        self.assertIn(2, kept)

        # Topliss-Costello >= 5:1 check
        ok_pass, ratio_pass = check_topliss_costello(n_samples=100, n_features=10, min_ratio=5.0)
        ok_fail, ratio_fail = check_topliss_costello(n_samples=40, n_features=10, min_ratio=5.0)
        self.assertTrue(ok_pass)
        self.assertAlmostEqual(ratio_pass, 10.0)
        self.assertFalse(ok_fail)
        self.assertAlmostEqual(ratio_fail, 4.0)

    def test_scaffold_frontier_temporal_splits_and_y_scrambling(self):
        from sklearn.linear_model import LogisticRegression
        from sklearn.metrics import roc_auc_score

        from qsar.features import featurize_smiles_list
        from qsar.splitting import (
            bemis_murcko_scaffold,
            scaffold_split,
            structural_frontier_split,
            temporal_split,
            y_scrambling_check,
        )

        # Build a synthetic dataset with >= 60 acyclic compounds (to test <= 50 cell partitioning)
        # plus 40 diverse cyclic drug-like scaffolds
        acyclic = [f"{'C' * (i % 10 + 3)}{'O' if i % 2 == 0 else 'N'}{'C' * ((i // 10) + 1)}" for i in range(65)]
        cyclic = [
            "c1ccccc1", "Cc1ccccc1", "CCc1ccccc1", "Oc1ccccc1", "Nc1ccccc1",
            "c1ccncc1", "Cc1ccncc1", "c1ccc2ccccc2c1", "Cc1ccc2ccccc2c1",
            "c1ccc2[nH]ccc2c1", "c1cncnc1", "c1ccoc1", "c1ccsc1", "C1CCCCC1",
            "CC1CCCCC1", "C1CCNCC1", "C1CCOCC1", "c1ccc(-c2ccccc2)cc1",
            "O=c1ccc2ccccc2o1", "c1ccc2ncccc2c1", "c1ccc2c(c1)ccc1ccccc12",
            "O=C(O)c1ccccc1O", "CC(=O)Oc1ccccc1C(=O)O", "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
            "CC(C)Cc1ccc(C(C)C(=O)O)cc1", "COc1ccc2[nH]c(S(=O)Cc3ncc(C)c(OC)c3C)nc2c1",
            "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1",
            ERLOTINIB_SMILES,
            "CC(=O)Nc1ccc(O)cc1", "CC(C)NCC(O)COc1cccc2ccccc12",
            "CN1C=NC2=C1C(=O)N(C(=O)N2C)C", "c1ccc(Cc2ccccc2)cc1",
            "c1ccc(Oc2ccccc2)cc1", "c1ccc(Nc2ccccc2)cc1", "O=C1CCCCN1",
            "O=C1CCC(=O)N1", "c1cn[nH]c1", "c1cocn1", "c1cscn1", "C1CC2CCC1C2",
        ]
        smiles = acyclic + cyclic
        n = len(smiles)
        _, _, raw_desc = featurize_smiles_list(smiles)
        # Impute NaNs with column median for split tests
        col_med = np.nanmedian(raw_desc, axis=0)
        col_med = np.where(np.isfinite(col_med), col_med, 0.0)
        desc = np.where(np.isfinite(raw_desc), raw_desc, col_med)

        self.assertEqual(bemis_murcko_scaffold("CCCCCO"), "")
        self.assertTrue(len(bemis_murcko_scaffold(ERLOTINIB_SMILES)) > 0)

        # Scaffold split
        tr, va, te = scaffold_split(smiles, desc_matrix=desc, frac=(0.7, 0.1, 0.2), max_acyclic_cell=50, seed=42)
        self.assertEqual(len(set(tr) | set(va) | set(te)), n)
        self.assertEqual(len(set(tr) & set(va)), 0)
        self.assertEqual(len(set(tr) & set(te)), 0)
        self.assertEqual(len(set(va) & set(te)), 0)
        self.assertGreater(len(tr), 0)
        self.assertGreater(len(va), 0)
        self.assertGreater(len(te), 0)

        # Structural frontier split (Zheng 2026)
        ftr, fva, fte = structural_frontier_split(
            smiles, desc_matrix=desc, frac=(0.7, 0.1, 0.2), k_neighbors=10, max_acyclic_cell=50, seed=42
        )
        self.assertEqual(len(set(ftr) | set(fva) | set(fte)), n)
        self.assertEqual(len(set(ftr) & set(fva)), 0)
        self.assertEqual(len(set(ftr) & set(fte)), 0)
        self.assertEqual(len(set(fva) & set(fte)), 0)

        # Verify frontier test set has strictly higher mean global remoteness than inner train set
        from sklearn.preprocessing import RobustScaler

        scaled = RobustScaler().fit_transform(desc)
        med_center = np.median(scaled, axis=0)
        dists = np.linalg.norm(scaled - med_center, axis=1)
        self.assertGreater(
            float(dists[fte].mean()),
            float(dists[ftr].mean()),
            "Frontier test set should be more remote in descriptor space than inner train set",
        )

        # Temporal split
        years = np.arange(2000, 2000 + n)
        ttr, tva, tte = temporal_split(years, frac=(0.7, 0.1, 0.2))
        self.assertEqual(len(set(ttr) | set(tva) | set(tte)), n)
        self.assertLessEqual(int(years[ttr].max()), int(years[tva].min()))
        self.assertLessEqual(int(years[tva].max()), int(years[tte].min()))

        # Y-scrambling check: informative synthetic problem should collapse near chance ~0.5 AUROC
        rng = np.random.default_rng(7)
        X_tr = rng.normal(size=(120, 6))
        y_tr = (X_tr[:, 0] + X_tr[:, 1] > 0).astype(int)
        X_va = rng.normal(size=(60, 6))
        y_va = (X_va[:, 0] + X_va[:, 1] > 0).astype(int)

        def _fit_score(Xtr, ytr, Xv, yv):
            clf = LogisticRegression(max_iter=200)
            clf.fit(Xtr, ytr)
            probs = clf.predict_proba(Xv)[:, 1]
            return float(roc_auc_score(yv, probs))

        ysc = y_scrambling_check(_fit_score, X_tr, y_tr, X_va, y_va, task_type="classification", n_iter=5, seed=42)
        self.assertIsInstance(ysc, dict)
        # Look for scrambled mean score near 0.5 (well below unscrambled ~0.95)
        scrambled_mean = None
        for key in ("scrambled_mean", "mean_scrambled_score", "scrambled_mean_score", "y_scrambled_mean"):
            if key in ysc:
                scrambled_mean = float(ysc[key])
                break
        self.assertIsNotNone(scrambled_mean, f"Missing scrambled mean key in y_scrambling_check output: {ysc}")
        self.assertLess(scrambled_mean, 0.70, f"Scrambled AUROC should collapse near 0.5, got {scrambled_mean}")

    def test_dual_axis_ad_in_domain_vs_out_of_domain(self):
        from qsar.applicability_domain import DualAxisAD
        from qsar.features import featurize_smiles_list
        from safety.schemas import DualAxisADResult

        train_smiles = [
            ERLOTINIB_SMILES,
            "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1",  # Gefitinib
            "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OC",
            "COCCOC1=C(C=C2C(=C1)C(=NC=N2)Nc3cccc(Br)c3)OCCOC",
            "c1ccc2ncnc(Nc3ccccc3)c2c1",
            ASPIRIN_SMILES,
            "CC(=O)Oc1ccc(F)cc1C(=O)O",
            "CC(=O)Oc1ccc(C)cc1C(=O)O",
            CAFFEINE_SMILES,
            "Cn1cnc2c1c(=O)[nH]c(=O)n2C",
            "CC(C)Cc1ccc(C(C)C(=O)O)cc1",
            "CC(=O)Nc1ccc(O)cc1",
            "COc1ccc(CC(=O)O)cc1",
            "O=C(O)c1ccccc1O",
            "CC(C)NCC(O)COc1cccc2ccccc12",
            "CN1CCC(CC1)c2ccccc2",
            "COc1ccc2cc(C(C)C(=O)O)ccc2c1",
            "Cc1ccc(C(=O)O)cc1",
            "Nc1ccc(S(=O)(=O)N)cc1",
            "Cc1onc(-c2ccccc2)c1C(=O)O",
        ]
        _, bits_tr, desc_tr = featurize_smiles_list(train_smiles)
        ad = DualAxisAD().fit(bits_tr, desc_tr, smiles=train_smiles)

        # In-domain query: Erlotinib analog very close to training set
        erlot_analog = "COCCOC1=C(C=C2C(=C1)C(=NC=N2)Nc3cccc(C#C)c3)OCC"
        _, q_in_bits, q_in_desc = featurize_smiles_list([erlot_analog])
        res_in = ad.assess(q_in_bits[0], q_in_desc[0])
        self.assertIsInstance(res_in, DualAxisADResult)
        self.assertEqual(res_in.ad_status, "In-Domain", f"Expected In-Domain for Erlotinib analog, got {res_in}")
        self.assertTrue(res_in.in_domain)
        self.assertGreater(res_in.max_tanimoto, 0.5)

        # Out-of-domain query: exotic perfluorinated polyether macrocycle
        _, q_ood_bits, q_ood_desc = featurize_smiles_list([EXOTIC_OOD_SMILES])
        res_ood = ad.assess(q_ood_bits[0], q_ood_desc[0])
        self.assertEqual(res_ood.ad_status, "Out-of-Domain", f"Expected Out-of-Domain for exotic scaffold, got {res_ood}")
        self.assertFalse(res_ood.in_domain)
        self.assertTrue(bool(res_ood.warning) or len(res_ood.warnings) > 0)


# ── 3. ADMET Tier-1 & Tier-2 ─────────────────────────────────────────────────


class TestADMETTier1AndTier2(unittest.TestCase):
    """Verify admet/rules.py Tier-1 calculations and admet/predictor.py Tier-2 real .joblib inference."""

    def test_tier1_erlotinib_and_osimertinib_covalent_guardrail(self):
        from admet.rules import evaluate_tier1_admet

        t1 = evaluate_tier1_admet(ERLOTINIB_SMILES, is_covalent_intended=False)
        self.assertIsInstance(t1, dict)

        # Physicochemical & Lipinski
        dl = t1.get("drug_likeness", {})
        self.assertIn("lipinski", dl)
        lip = dl["lipinski"]
        # Lipinski pass for Erlotinib (MW ~393, LogP ~3.4, HBD 1, HBA 7)
        if isinstance(lip, dict):
            self.assertTrue(lip.get("passed", lip.get("pass", False)))
        else:
            self.assertTrue(bool(lip))

        # QED, SA Score in [1, 10], ESOL logS & qualitative class
        qed = t1.get("qed", dl.get("qed", t1.get("physchem", {}).get("qed")))
        if isinstance(qed, dict):
            qed = qed.get("value", qed.get("score"))
        self.assertIsNotNone(qed)
        self.assertGreaterEqual(float(qed), 0.0)
        self.assertLessEqual(float(qed), 1.0)

        sa = t1.get("sa_score")
        self.assertIsNotNone(sa)
        self.assertGreaterEqual(float(sa), 1.0)
        self.assertLessEqual(float(sa), 10.0)

        esol_s = t1.get("esol_log_s")
        esol_cls = t1.get("esol_solubility_class", "")
        self.assertIsNotNone(esol_s)
        self.assertTrue(math.isfinite(float(esol_s)))
        self.assertTrue(bool(esol_cls))

        # BOILED-Egg
        egg = t1.get("boiled_egg", {})
        self.assertIn("wlogp", egg)
        self.assertIn("tpsa", egg)
        self.assertIn("region", egg)
        self.assertIn("hia_passive", egg)
        self.assertIn("bbb_permeant", egg)

        # Bioavailability radar
        radar = t1.get("bioavailability_radar", t1.get("physchem", {}).get("bioavailability_radar"))
        self.assertIsNotNone(radar)

        # Screening artifacts keys
        self.assertIn("pains_alerts", t1)
        self.assertIn("brenk_alerts", t1)
        self.assertIn("aggregator_risk", t1)

        # Osimertinib covalent-intended guardrail: acrylamide Michael acceptor should trigger triage note, not crash
        t1_cov = evaluate_tier1_admet(OSIMERTINIB_SMILES, is_covalent_intended=True)
        cov_text = json.dumps(t1_cov, default=str).lower()
        self.assertIn("covalent", cov_text)

    def test_tier2_predict_admet_real_models_and_graceful_fallback(self):
        from admet.predictor import clear_model_cache, predict_admet
        from safety.schemas import ADMETReport, DualAxisADResult

        report = predict_admet(ERLOTINIB_SMILES, models_dir=str(ADMET_MODELS_DIR))
        self.assertIsInstance(report, ADMETReport)
        self.assertTrue(bool(report.inchikey))

        expected_endpoints = [
            "caco2_wang",
            "hia_hou",
            "pgp_broccatelli",
            "bbb_martins",
            "vdss_lombardo",
            "cyp2c9_veith",
            "cyp2d6_veith",
            "cyp3a4_veith",
            "half_life_obach",
            "clearance_microsome_az",
            "clearance_hepatocyte_az",
        ]
        for ep in expected_endpoints:
            with self.subTest(admet_endpoint=ep):
                self.assertIn(ep, report.endpoints, f"Missing ADMET endpoint {ep} in {list(report.endpoints)}")
                pred = report.endpoints[ep]
                self.assertIsNotNone(pred.ad_result, f"Missing DualAxisADResult for {ep}")
                self.assertIsInstance(pred.ad_result, DualAxisADResult)
                self.assertNotEqual(pred.risk_level, "Unknown", f"Endpoint {ep} failed to load trained model: {pred.warnings}")
                self.assertIn("scaffold", pred.calibration_metrics, f"Missing scaffold metrics in {ep}")
                self.assertIn("frontier", pred.calibration_metrics, f"Missing frontier metrics in {ep}")

        # CYP profile populated
        for cyp in ("CYP2C9", "CYP2D6", "CYP3A4"):
            found = any(cyp.lower() in k.lower() for k in report.cyp_profile.keys())
            self.assertTrue(found, f"Missing {cyp} in cyp_profile: {list(report.cyp_profile)}")

        # Graceful degradation with empty temp models_dir
        with tempfile.TemporaryDirectory() as empty_dir:
            clear_model_cache()
            fallback_rep = predict_admet(ERLOTINIB_SMILES, models_dir=empty_dir)
            self.assertIsInstance(fallback_rep, ADMETReport)
            self.assertGreater(len(fallback_rep.endpoints), 0)
            for ep, pred in fallback_rep.endpoints.items():
                self.assertEqual(pred.risk_level, "Unknown")
                self.assertTrue(len(pred.warnings) > 0, f"Expected missing-model warning for {ep}")
        clear_model_cache()


# ── 4. Comprehensive Toxicity (toxicity/) ────────────────────────────────────


class TestComprehensiveToxicity(unittest.TestCase):
    """Verify hERG, DILI, AMES/toxicophores, Acute LD50/GHS, Tox21 AOP, ClinTox & Nephro/Neuro."""

    def test_herg_mbds_ise_margin_and_7cn1_trigger(self):
        from safety.schemas import HERGReport
        from toxicity.herg import predict_herg

        # Low free Cmax (0.001 uM) -> adequate >= 30x margin
        rep_safe_margin = predict_herg(ERLOTINIB_SMILES, free_cmax_uM=0.001, models_dir=str(TOX_MODELS_DIR))
        self.assertIsInstance(rep_safe_margin, HERGReport)
        self.assertIsNotNone(rep_safe_margin.probability)
        self.assertGreaterEqual(rep_safe_margin.probability, 0.0)
        self.assertLessEqual(rep_safe_margin.probability, 1.0)
        self.assertIsNotNone(rep_safe_margin.ise_adl_level)
        self.assertIsNotNone(rep_safe_margin.ise_cl_level)
        self.assertGreaterEqual(rep_safe_margin.ise_adl_level, 0)
        self.assertLessEqual(rep_safe_margin.ise_adl_level, 7)
        self.assertGreaterEqual(rep_safe_margin.ise_cl_level, 0)
        self.assertLessEqual(rep_safe_margin.ise_cl_level, 5)
        self.assertIsNotNone(rep_safe_margin.safety_margin_fold)
        self.assertTrue(rep_safe_margin.safety_margin_adequate)

        # High free Cmax (50.0 uM) -> fails >= 30x safety margin
        rep_bad_margin = predict_herg(ERLOTINIB_SMILES, free_cmax_uM=50.0, models_dir=str(TOX_MODELS_DIR))
        self.assertIsNotNone(rep_bad_margin.safety_margin_fold)
        self.assertFalse(rep_bad_margin.safety_margin_adequate)

        # Out-of-domain exotic scaffold (max_tanimoto < 0.5) -> triggers 7CN1 SB docking advisory
        rep_ood = predict_herg(EXOTIC_OOD_SMILES, models_dir=str(TOX_MODELS_DIR))
        self.assertIsNotNone(rep_ood.ad_result)
        self.assertLess(rep_ood.ad_result.max_tanimoto, 0.5)
        self.assertTrue(rep_ood.sb_docking_triggered, f"Expected sb_docking_triggered=True for OOD scaffold: {rep_ood}")
        combined_text = " ".join(rep_ood.warnings + rep_ood.mitigation_notes)
        self.assertIn("7CN1", combined_text)

    def test_dili_ro2_aop_subsignals_and_sensitivity_warning(self):
        from safety.schemas import DILIReport
        from toxicity.acute_aop_clinical import predict_aop_tox21
        from toxicity.dili import predict_dili

        aop_rep = predict_aop_tox21(ERLOTINIB_SMILES, models_dir=str(TOX_MODELS_DIR))

        # Erlotinib (logP ~3.4 >= 3.0) with dose 150 mg (>= 100 mg) -> RO2 triggered True
        rep_ro2_pos = predict_dili(
            ERLOTINIB_SMILES, daily_dose_mg=150.0, tox21_report=aop_rep, models_dir=str(TOX_MODELS_DIR)
        )
        self.assertIsInstance(rep_ro2_pos, DILIReport)
        self.assertIsNotNone(rep_ro2_pos.probability)
        self.assertTrue(rep_ro2_pos.rule_of_two_triggered)
        self.assertIsNotNone(rep_ro2_pos.bsep_inhibition)
        self.assertIsNotNone(rep_ro2_pos.nrf2_oxidative_stress)
        self.assertIsNotNone(rep_ro2_pos.mitochondrial_toxicity)

        # Mandatory 55-65% sensitivity / idiosyncratic DILI warning
        warn_text = " ".join(rep_ro2_pos.warnings + rep_ro2_pos.evidence_notes).lower()
        self.assertTrue(
            ("55" in warn_text and "65" in warn_text) or "idiosyncratic" in warn_text,
            f"Missing mandatory 55-65%/idiosyncratic DILI warning in: {warn_text}",
        )

        # Aspirin (logP ~1.3 < 3.0) with dose 10 mg (< 100 mg) -> RO2 triggered False
        rep_ro2_neg = predict_dili(ASPIRIN_SMILES, daily_dose_mg=10.0, models_dir=str(TOX_MODELS_DIR))
        self.assertFalse(rep_ro2_neg.rule_of_two_triggered)

    def test_ames_ich_m7_and_ortho_steric_detoxification_exception(self):
        from safety.schemas import AMESReport
        from toxicity.ames import predict_ames

        # Unhindered nitrobenzene -> triggers nitroaromatic mutagenic alert
        rep_nitro = predict_ames(NITROBENZENE_SMILES, models_dir=str(TOX_MODELS_DIR))
        self.assertIsInstance(rep_nitro, AMESReport)
        self.assertIsNotNone(rep_nitro.probability)
        self.assertTrue(
            any("nitro" in json.dumps(a).lower() for a in rep_nitro.toxicophore_alerts),
            f"Expected nitroaromatic alert for nitrobenzene, got {rep_nitro.toxicophore_alerts}",
        )

        # 2,6-di-tert-butyl-nitrobenzene -> triggers ortho-steric detoxification exception instead of active nitro alert!
        rep_steric = predict_ames(STERIC_NITROBENZENE_SMILES, models_dir=str(TOX_MODELS_DIR))
        self.assertGreater(
            len(rep_steric.steric_detoxification_exceptions),
            0,
            f"Expected ortho-steric detoxification exception for 2,6-di-tert-butyl-nitrobenzene, got {rep_steric}",
        )
        self.assertFalse(
            any("nitro" in json.dumps(a).lower() for a in rep_steric.toxicophore_alerts),
            f"Sterically hindered nitrobenzene should NOT keep active nitroaromatic alert: {rep_steric.toxicophore_alerts}",
        )

        # Mandatory clastogenicity / aneugenicity caveat
        caveat_text = " ".join(rep_nitro.warnings + rep_nitro.evidence_notes).lower()
        self.assertIn("clastogen", caveat_text)
        self.assertIn("aneugen", caveat_text)
        self.assertTrue(bool(rep_nitro.ich_m7_consensus))

    def test_acute_ld50_ghs_and_top3_analogs(self):
        from safety.schemas import AcuteToxicityReport
        from toxicity.acute_aop_clinical import predict_acute_toxicity

        rep = predict_acute_toxicity(ERLOTINIB_SMILES, models_dir=str(TOX_MODELS_DIR))
        self.assertIsInstance(rep, AcuteToxicityReport)
        self.assertIsNotNone(rep.predicted_ld50_mg_kg)
        self.assertTrue(math.isfinite(rep.predicted_ld50_mg_kg))
        self.assertGreater(rep.predicted_ld50_mg_kg, 0.0)
        self.assertIn(rep.ghs_class, (1, 2, 3, 4, 5, 6))
        self.assertEqual(rep.who_highly_toxic_flag, rep.predicted_ld50_mg_kg < 5.0)
        self.assertEqual(
            len(rep.top3_analogs),
            3,
            f"Expected 3 nearest training analogs for read-across, got {len(rep.top3_analogs)}",
        )

    def test_aop_tox21_all_12_pathways_and_caveat(self):
        from safety.schemas import AOPTox21Report
        from toxicity.acute_aop_clinical import predict_aop_tox21

        rep = predict_aop_tox21(ERLOTINIB_SMILES, models_dir=str(TOX_MODELS_DIR))
        self.assertIsInstance(rep, AOPTox21Report)
        expected_12 = {
            "NR-AR", "NR-AR-LBD", "NR-AhR", "NR-Aromatase", "NR-ER", "NR-ER-LBD", "NR-PPAR-gamma",
            "SR-ARE", "SR-ATAD5", "SR-HSE", "SR-MMP", "SR-p53",
        }
        self.assertEqual(
            set(rep.tox21_endpoints.keys()),
            expected_12,
            f"Expected all 12 Tox21 pathways, got {sorted(rep.tox21_endpoints.keys())}",
        )
        for name, pred in rep.tox21_endpoints.items():
            self.assertIsNotNone(pred.probability, f"Missing probability for Tox21 assay {name}")
        self.assertIn("in vivo", rep.caveat.lower())
        self.assertIn("apical", rep.caveat.lower())

    def test_clintox_and_nephro_neuro_mechanistic_screen(self):
        from safety.schemas import ClinToxReport
        from toxicity.acute_aop_clinical import predict_clintox, screen_nephro_neuro_mechanistic

        rep = predict_clintox(ERLOTINIB_SMILES, models_dir=str(TOX_MODELS_DIR))
        self.assertIsInstance(rep, ClinToxReport)
        self.assertIsNotNone(rep.clintox_probability)
        warn_text = " ".join(rep.warnings).lower()
        self.assertTrue(
            "proctor" in warn_text or "target" in warn_text or "qed" in warn_text,
            f"Missing QED/PrOCTOR target-biology caveat in ClinTox warnings: {rep.warnings}",
        )

        nn = screen_nephro_neuro_mechanistic(ERLOTINIB_SMILES)
        self.assertIsInstance(nn, dict)
        self.assertIn("evidence_level", nn)
        self.assertIn("mechanistic", str(nn["evidence_level"]).lower())


# ── 5. Training Manifest & Warm Inference Latency Gate ───────────────────────


class TestTrainingManifestAndLatencyGate(unittest.TestCase):
    """Verify models/tab4/training_manifest.json provenance and <2.0s warm inference latency."""

    def test_training_manifest_has_scaffold_and_frontier_metrics(self):
        self.assertTrue(MANIFEST_PATH.is_file(), f"Missing training manifest: {MANIFEST_PATH}")
        manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
        self.assertIsInstance(manifest, dict)

        endpoints_block = manifest.get("endpoints", manifest.get("models", {}))
        self.assertIsInstance(endpoints_block, dict)
        self.assertGreaterEqual(len(endpoints_block), 16, f"Expected >= 16 trained endpoints in manifest, got {len(endpoints_block)}")

        for ep_name, ep_info in endpoints_block.items():
            with self.subTest(endpoint=ep_name):
                metrics = ep_info.get("metrics", ep_info)
                # Tox21 may store nested per-assay metrics
                if ep_name == "tox21" and "assays" in ep_info:
                    assays = ep_info["assays"]
                    self.assertEqual(len(assays), 12)
                    for a_name, a_info in assays.items():
                        am = a_info.get("metrics", a_info)
                        self.assertIn("scaffold", am, f"Missing scaffold metrics for tox21/{a_name}")
                        self.assertIn("frontier", am, f"Missing frontier metrics for tox21/{a_name}")
                        for split_k in ("scaffold", "frontier"):
                            self.assertIn("prc_auc", am[split_k])
                            self.assertIn("mcc", am[split_k])
                            self.assertIn("balanced_accuracy", am[split_k])
                    continue

                self.assertIn("scaffold", metrics, f"Missing scaffold metrics for {ep_name}")
                self.assertIn("frontier", metrics, f"Missing frontier metrics for {ep_name}")
                task_type = ep_info.get("task_type", "")
                for split_k in ("scaffold", "frontier"):
                    sm = metrics[split_k]
                    if task_type == "regression":
                        for mk in ("mae", "rmse", "spearman"):
                            self.assertIn(mk, sm, f"Missing {mk} in {ep_name}.{split_k}")
                    else:
                        for mk in ("prc_auc", "mcc", "balanced_accuracy"):
                            self.assertIn(mk, sm, f"Missing {mk} in {ep_name}.{split_k}")

    def test_warm_offline_inference_latency_under_2s(self):
        from admet.predictor import predict_admet
        from qsar.curation import curate_smiles
        from toxicity.acute_aop_clinical import (
            predict_acute_toxicity,
            predict_aop_tox21,
            predict_clintox,
            screen_nephro_neuro_mechanistic,
        )
        from toxicity.ames import predict_ames
        from toxicity.dili import predict_dili
        from toxicity.herg import predict_herg

        curated = curate_smiles(ERLOTINIB_SMILES)

        # Warm-up pass to populate lru_cache model loaders
        _admet = predict_admet(curated, models_dir=str(ADMET_MODELS_DIR))
        _herg = predict_herg(curated, free_cmax_uM=0.1, models_dir=str(TOX_MODELS_DIR))
        _aop = predict_aop_tox21(curated, models_dir=str(TOX_MODELS_DIR))
        _dili = predict_dili(curated, daily_dose_mg=150.0, tox21_report=_aop, models_dir=str(TOX_MODELS_DIR))
        _ames = predict_ames(curated, models_dir=str(TOX_MODELS_DIR))
        _acute = predict_acute_toxicity(curated, models_dir=str(TOX_MODELS_DIR))
        _clin = predict_clintox(curated, models_dir=str(TOX_MODELS_DIR))
        _nn = screen_nephro_neuro_mechanistic(curated, admet_report=_admet, aop_report=_aop)

        # Timed warm inference pass across ALL Tier-1 + Tier-2 ADMET + Toxicity modules
        t0 = time.perf_counter()
        cur = curate_smiles(ERLOTINIB_SMILES)
        admet_r = predict_admet(cur, models_dir=str(ADMET_MODELS_DIR))
        herg_r = predict_herg(cur, free_cmax_uM=0.1, models_dir=str(TOX_MODELS_DIR))
        aop_r = predict_aop_tox21(cur, models_dir=str(TOX_MODELS_DIR))
        dili_r = predict_dili(cur, daily_dose_mg=150.0, tox21_report=aop_r, models_dir=str(TOX_MODELS_DIR))
        ames_r = predict_ames(cur, models_dir=str(TOX_MODELS_DIR))
        acute_r = predict_acute_toxicity(cur, models_dir=str(TOX_MODELS_DIR))
        clin_r = predict_clintox(cur, models_dir=str(TOX_MODELS_DIR))
        nn_r = screen_nephro_neuro_mechanistic(cur, admet_report=admet_r, aop_report=aop_r)
        elapsed_s = time.perf_counter() - t0

        self.assertIsNotNone(admet_r)
        self.assertIsNotNone(herg_r)
        self.assertIsNotNone(dili_r)
        self.assertIsNotNone(ames_r)
        self.assertIsNotNone(acute_r)
        self.assertIsNotNone(aop_r)
        self.assertIsNotNone(clin_r)
        self.assertIsNotNone(nn_r)
        self.assertLess(
            elapsed_s,
            2.0,
            f"Warm offline inference across all ADMET + Toxicity modules took {elapsed_s:.3f}s (limit < 2.0s)",
        )


if __name__ == "__main__":
    unittest.main()
