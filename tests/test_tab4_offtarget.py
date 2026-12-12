"""Comprehensive offline verification tests for Tab 4 Phase 3:
Safety44 secondary pharmacology registry (data/tab4/safety44_targets.json & offtarget/safety44.py),
Multi-fingerprint SEA + EVD numerical stability (offtarget/sea.py),
Offline SIDER 4 + Tier-1 PK/PD DDI + CSK-DDI cold-start guardrails (offtarget/sider_ddi.py),
trained off-target artifacts (models/tab4/offtarget/*.joblib), manifest preservation, and latency gate.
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
from typing import Dict, List

import joblib
import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

REPO_ROOT = Path(__file__).resolve().parents[1]
MODELS_DIR = REPO_ROOT / "models" / "tab4"
OFFTARGET_MODELS_DIR = MODELS_DIR / "offtarget"
ADMET_MODELS_DIR = MODELS_DIR / "admet"
TOX_MODELS_DIR = MODELS_DIR / "toxicity"
MANIFEST_PATH = MODELS_DIR / "training_manifest.json"
SAFETY44_JSON_PATH = REPO_ROOT / "data" / "tab4" / "safety44_targets.json"

ERLOTINIB_SMILES = "COCCOC1=C(C=C2C(=C1)C(=NC=N2)NC3=CC=CC(=C3)C#C)OCCOC"
PERFLUORO_NOVEL_SMILES = "FC(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)C(F)(F)F"
ASPIRIN_SMILES = "CC(=O)Oc1ccccc1C(=O)O"


# ── 1. Traceability & Environment Preservation Audit ─────────────────────────


class TestPhase3TraceabilityAndEnvironment(unittest.TestCase):
    """Verify AST wiki/*.md docstrings across offtarget/ & scripts/train_tab4_models.py, plus pins."""

    def test_offtarget_and_trainer_modules_have_wiki_docstrings(self):
        offtarget_dir = REPO_ROOT / "offtarget"
        self.assertTrue(offtarget_dir.is_dir(), f"Missing directory: {offtarget_dir}")
        target_files = sorted(offtarget_dir.rglob("*.py"))
        self.assertGreaterEqual(len(target_files), 4, f"Expected >= 4 files in offtarget/, got {target_files}")

        trainer_script = REPO_ROOT / "scripts" / "train_tab4_models.py"
        self.assertTrue(trainer_script.is_file(), f"Missing trainer script: {trainer_script}")
        target_files.append(trainer_script)

        wiki_pattern = re.compile(r"wiki/[a-zA-Z0-9_\-]+\.md")
        all_cited: set[str] = set()

        for py_file in target_files:
            with self.subTest(file=str(py_file.relative_to(REPO_ROOT))):
                source = py_file.read_text(encoding="utf-8")
                tree = ast.parse(source, filename=str(py_file))
                docstring = ast.get_docstring(tree)
                self.assertIsNotNone(docstring, f"Missing top module docstring in {py_file}")
                citations = wiki_pattern.findall(docstring or "")
                self.assertGreater(len(citations), 0, f"No wiki/*.md citations in {py_file}")
                for rel_wiki in citations:
                    self.assertTrue(
                        (REPO_ROOT / rel_wiki).is_file(),
                        f"{py_file} cites missing wiki page: {rel_wiki}",
                    )
                    all_cited.add(rel_wiki)

        # Verify key Phase 3 wiki pages are cited across the package + trainer
        for required_wiki in (
            "wiki/off-target-prediction-sea-and-safety44.md",
            "wiki/bowes-2012-safety44-profiling.md",
            "wiki/wang-2016-improving-sea-target-prediction.md",
            "wiki/drug-drug-interaction-prediction.md",
        ):
            self.assertIn(required_wiki, all_cited, f"Missing required Phase 3 citation: {required_wiki}")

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


# ── 2. Safety44 Registry & Tier Classifiers ──────────────────────────────────


class TestSafety44Registry(unittest.TestCase):
    """Verify exact 44 Bowes et al. (2012) targets, 5-class counts, verified ChEMBL/UniProt IDs, and tiers."""

    def test_safety44_exact_44_targets_and_five_classes(self):
        from offtarget.safety44 import get_safety44_by_gene, load_safety44_targets

        self.assertTrue(SAFETY44_JSON_PATH.is_file(), f"Missing {SAFETY44_JSON_PATH}")
        targets = load_safety44_targets()
        self.assertEqual(len(targets), 44, f"Expected exactly 44 Safety44 targets, got {len(targets)}")

        by_gene = get_safety44_by_gene()
        self.assertEqual(len(by_gene), 44)

        # Verify exact 5-class breakdown: 24 GPCRs, 8 Ion channels, 7 Enzymes & Kinase, 3 Transporters, 2 NRs
        class_counts: Dict[str, int] = {}
        for t in targets:
            cls_name = str(t.get("target_class", "")).strip()
            class_counts[cls_name] = class_counts.get(cls_name, 0) + 1

        self.assertEqual(len(class_counts), 5, f"Expected exactly 5 target classes, got {class_counts}")
        self.assertEqual(
            sorted(class_counts.values()),
            [2, 3, 7, 8, 24],
            f"Expected exact 5-class counts {{24, 8, 7, 3, 2}}, got {class_counts}",
        )

        # Verify key mandatory genes across all 5 classes
        for gene in ("KCNH2", "SCN5A", "CACNA1C", "LCK", "SLC6A2", "SLC6A3", "SLC6A4", "AR", "NR3C1", "MAOA", "HTR2B", "OPRM1"):
            self.assertIn(gene, by_gene, f"Missing required Safety44 gene: {gene}")

        # Verify every target has valid ChEMBL ID, UniProt ID, and clinical ADR safety_implication
        chembl_re = re.compile(r"^CHEMBL\d+$")
        uniprot_re = re.compile(r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$")
        for t in targets:
            gene = t.get("gene_symbol", "")
            with self.subTest(gene=gene):
                self.assertRegex(str(t.get("chembl_target_id", "")), chembl_re)
                self.assertRegex(str(t.get("uniprot_id", "")), uniprot_re)
                self.assertTrue(bool(str(t.get("safety_implication", "")).strip()))

    def test_promiscuity_and_max_tc_tier_guardrails(self):
        from offtarget.safety44 import classify_max_tc_tier, classify_promiscuity_tier

        self.assertEqual(classify_promiscuity_tier(0.0), "Selective")
        self.assertEqual(classify_promiscuity_tier(5.0), "Selective")
        self.assertEqual(classify_promiscuity_tier(5.1), "Medium")
        self.assertEqual(classify_promiscuity_tier(20.0), "Medium")
        self.assertEqual(classify_promiscuity_tier(25.0), "Promiscuous")

        self.assertEqual(classify_max_tc_tier(0.75), ("High", False))
        self.assertEqual(classify_max_tc_tier(0.50), ("Medium", False))
        self.assertEqual(classify_max_tc_tier(0.33), ("Medium", False))
        self.assertEqual(classify_max_tc_tier(0.25), ("Low", True))
        self.assertEqual(classify_max_tc_tier(0.0), ("Low", True))


# ── 3. Multi-FP SEA & EVD Numerical Stability ────────────────────────────────


class TestMultiFPSEAAndEVD(unittest.TestCase):
    """Verify EVD numerical stability, exact packed Tanimoto, maxTC<0.33 guardrail, and disclaimers."""

    def test_sea_evd_pvalue_numerical_stability_and_continuity(self):
        from offtarget.sea import sea_evd_pvalue

        p_neg = sea_evd_pvalue(-150.0)
        self.assertEqual(p_neg, 1.0)

        p5 = sea_evd_pvalue(5.0)
        p28 = sea_evd_pvalue(28.0)
        p35 = sea_evd_pvalue(35.0)
        p100 = sea_evd_pvalue(100.0)

        for label, val in [("z=5", p5), ("z=28", p28), ("z=35", p35), ("z=100", p100)]:
            with self.subTest(point=label):
                self.assertTrue(math.isfinite(val), f"Non-finite p-value at {label}: {val}")
                self.assertGreater(val, 0.0, f"Underflowed to 0 at {label}: {val}")
                self.assertLessEqual(val, 1.0, f"p-value > 1 at {label}: {val}")

        self.assertGreater(p5, p28)
        self.assertGreater(p28, p35)
        self.assertGreater(p35, p100)

        # Check smooth continuity across z=28 Taylor branch boundary
        p_below = sea_evd_pvalue(27.999)
        p_above = sea_evd_pvalue(28.001)
        rel_diff = abs(p_below - p_above) / max(p_below, 1e-300)
        self.assertLess(rel_diff, 0.01, f"Discontinuity at z=28: p(27.999)={p_below}, p(28.001)={p_above}")

    def test_packed_tanimoto_matches_rdkit_across_three_fingerprints(self):
        from offtarget.sea import compute_sea_fingerprints, packed_tanimoto

        mol_q = Chem.MolFromSmiles(ERLOTINIB_SMILES)
        mol_r1 = Chem.MolFromSmiles("COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1")  # Gefitinib
        mol_r2 = Chem.MolFromSmiles(ASPIRIN_SMILES)

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            fps_q = compute_sea_fingerprints(mol_q)
            fps_r1 = compute_sea_fingerprints(mol_r1)
            fps_r2 = compute_sea_fingerprints(mol_r2)

        dep_warns = [w for w in caught if issubclass(w.category, DeprecationWarning)]
        self.assertEqual(len(dep_warns), 0, f"Unexpected RDKit deprecation warnings: {dep_warns}")

        rdkit_gens = {
            "atom_pair": rdFingerprintGenerator.GetAtomPairGenerator(fpSize=2048),
            "topological_torsion": rdFingerprintGenerator.GetTopologicalTorsionGenerator(fpSize=2048),
            "morgan2": rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048),
        }

        for fp_name, gen in rdkit_gens.items():
            with self.subTest(fp=fp_name):
                self.assertIn(fp_name, fps_q)
                q_pack, q_pop = fps_q[fp_name]
                r1_pack, r1_pop = fps_r1[fp_name]
                r2_pack, r2_pop = fps_r2[fp_name]

                ref_mat = np.vstack([r1_pack, r2_pack])
                ref_pops = np.array([r1_pop, r2_pop], dtype=np.uint16)
                sims = packed_tanimoto(q_pack, q_pop, ref_mat, ref_pops)

                bv_q = gen.GetFingerprint(mol_q)
                expected_1 = DataStructs.TanimotoSimilarity(bv_q, gen.GetFingerprint(mol_r1))
                expected_2 = DataStructs.TanimotoSimilarity(bv_q, gen.GetFingerprint(mol_r2))
                self.assertAlmostEqual(float(sims[0]), expected_1, places=6)
                self.assertAlmostEqual(float(sims[1]), expected_2, places=6)

    def test_low_confidence_maxtc_below_033_and_disclaimers(self):
        from offtarget.sea import screen_safety44

        hits, meta = screen_safety44(PERFLUORO_NOVEL_SMILES, models_dir=str(OFFTARGET_MODELS_DIR))
        self.assertIsInstance(hits, list)
        self.assertIsInstance(meta, dict)

        # Any hits with maxTC < 0.33 MUST carry low_confidence_flag=True and confidence_tier=="Low"
        for h in hits:
            if h.max_tc_morgan2 < 0.33:
                self.assertTrue(h.low_confidence_flag, f"Expected low_confidence_flag=True when maxTC={h.max_tc_morgan2}")
                self.assertEqual(h.confidence_tier, "Low")

        max_tc_overall = float(meta.get("max_tc_overall", max((h.max_tc_morgan2 for h in hits), default=0.0)))
        self.assertLess(max_tc_overall, 0.33, f"Expected novel perfluoro compound maxTC < 0.33, got {max_tc_overall}")

        # Verify mandatory disclaimers (agonism vs antagonism, ~1.5% genome coverage)
        meta_text = json.dumps(meta, default=str).lower()
        self.assertTrue("agonis" in meta_text and "antagonis" in meta_text, f"Missing agonism/antagonism disclaimer: {meta}")
        self.assertIn("1.5%", meta_text, f"Missing ~1.5% genome coverage disclaimer: {meta}")


# ── 4. Offline SIDER 4 & Tier-1 PK/PD DDI ────────────────────────────────────


class TestSIDER4AndTier1DDI(unittest.TestCase):
    """Verify SIDER 4 artifact, SOC lookup, Tier-1 CYP/PD DDI alerts, CSK-DDI cold-start warning, & fallback."""

    def test_sider4_artifact_and_map_sider_adrs(self):
        from offtarget.sider_ddi import map_sider_adrs

        sider_path = OFFTARGET_MODELS_DIR / "sider4_index.joblib"
        self.assertTrue(sider_path.is_file(), f"Missing SIDER 4 artifact: {sider_path}")
        bundle = joblib.load(sider_path)
        self.assertEqual(len(bundle["soc_names"]), 27, f"Expected 27 MedDRA SOCs, got {len(bundle['soc_names'])}")
        self.assertGreaterEqual(int(bundle["n_drugs"]), 1000, f"Expected >= 1000 SIDER drugs, got {bundle['n_drugs']}")

        res = map_sider_adrs(ERLOTINIB_SMILES, models_dir=str(OFFTARGET_MODELS_DIR), top_k=5)
        self.assertIsInstance(res, dict)
        res_text = json.dumps(res, default=str).lower()
        # Mandatory SIDER 4 caveats: 61% missing frequency data & 19% placebo comparisons
        self.assertIn("61%", res_text, f"Missing 61% missing frequency caveat in SIDER output: {res}")
        self.assertIn("19%", res_text, f"Missing 19% placebo comparison caveat in SIDER output: {res}")

    def test_tier1_cyp_and_pd_ddi_and_csk_cold_start_warning(self):
        from offtarget.sider_ddi import enrich_clintox_with_sider, evaluate_tier1_ddi
        from safety.schemas import ADMETReport, ClinToxReport, EndpointPrediction, OffTargetHit

        # Synthetic positive CYP3A4, CYP2D6, CYP2C9 inhibition profile
        mock_admet = ADMETReport(
            cyp_profile={
                "cyp3a4_veith": EndpointPrediction(endpoint="cyp3a4_veith", prediction=1, probability=0.88, risk_level="High"),
                "cyp2d6_veith": EndpointPrediction(endpoint="cyp2d6_veith", prediction=1, probability=0.82, risk_level="High"),
                "cyp2c9_veith": EndpointPrediction(endpoint="cyp2c9_veith", prediction=1, probability=0.79, risk_level="High"),
            }
        )
        # Synthetic high-risk MAOA, SLC6A4, KCNH2 off-target hits
        mock_hits = [
            OffTargetHit(target_name="Monoamine oxidase A", gene_symbol="MAOA", is_safety44=True, max_tc_morgan2=0.72, confidence_tier="High", low_confidence_flag=False),
            OffTargetHit(target_name="Serotonin transporter", gene_symbol="SLC6A4", is_safety44=True, max_tc_morgan2=0.68, confidence_tier="High", low_confidence_flag=False),
            OffTargetHit(target_name="hERG potassium channel", gene_symbol="KCNH2", is_safety44=True, max_tc_morgan2=0.70, confidence_tier="High", low_confidence_flag=False),
        ]

        # Unseen novel scaffold (sider_max_tc = 0.20 < 0.85) -> must fire PK CYP, PD collisions, AND CSK-DDI cold-start warning!
        ddi = evaluate_tier1_ddi(
            PERFLUORO_NOVEL_SMILES,
            admet_report=mock_admet,
            safety44_hits=mock_hits,
            sider_max_tc=0.20,
        )
        cyp_alerts = ddi.get("cyp_ddi_alerts", [])
        pd_alerts = ddi.get("pd_ddi_collisions", [])
        cold_warn = str(ddi.get("ddi_cold_start_warning", ""))

        self.assertGreaterEqual(len(cyp_alerts), 3, f"Expected >= 3 CYP DDI alerts, got {cyp_alerts}")
        cyp_str = json.dumps(cyp_alerts).upper()
        for cyp in ("CYP3A4", "CYP2D6", "CYP2C9"):
            self.assertIn(cyp, cyp_str)

        self.assertGreaterEqual(len(pd_alerts), 3, f"Expected >= 3 PD DDI collision alerts, got {pd_alerts}")
        pd_str = json.dumps(pd_alerts).upper()
        for gene in ("MAOA", "SLC6A4", "KCNH2"):
            self.assertIn(gene, pd_str)

        self.assertIn("50.3%", cold_warn, f"Missing CSK-DDI S1 50.3% Macro-F1 cold-start warning: {cold_warn}")
        self.assertIn("23.8%", cold_warn, f"Missing CSK-DDI S2 23.8% Macro-F1 cold-start warning: {cold_warn}")

        # Verify enrich_clintox_with_sider helper
        ct = ClinToxReport(clintox_probability=0.15, risk_level="Low")
        sider_mock = {"nearest_drug": "erlotinib", "sider_adrs": [{"soc": "Skin and subcutaneous tissue disorders", "score": 0.9}], "warnings": []}
        enriched = enrich_clintox_with_sider(ct, sider_mock)
        self.assertIsInstance(enriched, ClinToxReport)

    def test_graceful_degradation_on_empty_models_dir(self):
        from offtarget.sea import clear_model_cache as clear_sea_cache
        from offtarget.sider_ddi import clear_model_cache as clear_sider_cache
        from offtarget.sider_ddi import predict_offtarget_and_ddi
        from safety.schemas import OffTargetReport

        with tempfile.TemporaryDirectory() as empty_dir:
            clear_sea_cache()
            clear_sider_cache()
            rep = predict_offtarget_and_ddi(ERLOTINIB_SMILES, models_dir=empty_dir)
            self.assertIsInstance(rep, OffTargetReport)
            self.assertGreater(len(rep.warnings), 0, "Expected graceful warning when off-target artifacts are missing")
        clear_sea_cache()
        clear_sider_cache()


# ── 5. Real Artifacts, Manifest Preservation & Latency Gate ──────────────────


class TestRealOffTargetArtifactsAndLatencyGate(unittest.TestCase):
    """Verify real safety44_reference.joblib, training_manifest.json preservation, and <0.5s / <2.0s latency."""

    def test_safety44_reference_bundle_and_manifest_preservation(self):
        ref_path = OFFTARGET_MODELS_DIR / "safety44_reference.joblib"
        self.assertTrue(ref_path.is_file(), f"Missing Safety44 reference artifact: {ref_path}")
        bundle = joblib.load(ref_path)

        # Verify all 3 FPs have fitted EVD parameters
        evd = bundle.get("evd_params", {})
        for fp_name in ("atom_pair", "topological_torsion", "morgan2"):
            self.assertIn(fp_name, evd, f"Missing EVD params for {fp_name}")
            for param in ("t_s", "mu", "phi", "eta"):
                self.assertIn(param, evd[fp_name])
                self.assertTrue(math.isfinite(float(evd[fp_name][param])))

        # Verify all 44 targets are populated with curated ChEMBL actives
        targets_map = bundle.get("targets", {})
        self.assertEqual(len(targets_map), 44, f"Expected 44 targets in safety44_reference.joblib, got {len(targets_map)}")
        empty_targets = [g for g, info in targets_map.items() if int(info.get("n_actives", 0)) <= 0]
        self.assertEqual(empty_targets, [], f"Safety44 targets with 0 actives: {empty_targets}")

        # Verify training_manifest.json preserves all 17 Phase 2 endpoints AND adds 'offtarget'
        self.assertTrue(MANIFEST_PATH.is_file())
        manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
        endpoints = manifest.get("endpoints", {})
        self.assertGreaterEqual(len(endpoints), 17, f"Phase 2 endpoints were not preserved! Found {len(endpoints)}")
        self.assertIn("offtarget", manifest, "Missing 'offtarget' section in training_manifest.json")
        self.assertIn("safety44", manifest["offtarget"])
        self.assertIn("sider4", manifest["offtarget"])

    def test_warm_erlotinib_offtarget_and_combined_latency_gate(self):
        from admet.predictor import predict_admet
        from offtarget.sider_ddi import predict_offtarget_and_ddi
        from qsar.curation import curate_smiles
        from safety.schemas import OffTargetReport
        from toxicity.acute_aop_clinical import (
            predict_acute_toxicity,
            predict_aop_tox21,
            predict_clintox,
            screen_nephro_neuro_mechanistic,
        )
        from toxicity.ames import predict_ames
        from toxicity.dili import predict_dili
        from toxicity.herg import predict_herg

        cur = curate_smiles(ERLOTINIB_SMILES)

        # Warm-up caches
        _a = predict_admet(cur, models_dir=str(ADMET_MODELS_DIR))
        _h = predict_herg(cur, free_cmax_uM=0.1, models_dir=str(TOX_MODELS_DIR))
        _aop = predict_aop_tox21(cur, models_dir=str(TOX_MODELS_DIR))
        _d = predict_dili(cur, daily_dose_mg=150.0, tox21_report=_aop, models_dir=str(TOX_MODELS_DIR))
        _am = predict_ames(cur, models_dir=str(TOX_MODELS_DIR))
        _ac = predict_acute_toxicity(cur, models_dir=str(TOX_MODELS_DIR))
        _cl = predict_clintox(cur, models_dir=str(TOX_MODELS_DIR))
        _ot = predict_offtarget_and_ddi(cur, admet_report=_a, herg_report=_h, models_dir=str(OFFTARGET_MODELS_DIR))

        # 1) Timed warm Off-Target + SIDER + DDI only (< 0.5s)
        t0 = time.perf_counter()
        ot = predict_offtarget_and_ddi(cur, admet_report=_a, herg_report=_h, models_dir=str(OFFTARGET_MODELS_DIR))
        ot_s = time.perf_counter() - t0
        self.assertIsInstance(ot, OffTargetReport)
        self.assertLess(ot_s, 0.5, f"Warm Erlotinib off-target inference took {ot_s:.3f}s (limit < 0.5s)")

        # 2) Timed combined warm Phase 2 + Phase 3 (< 2.0s)
        t1 = time.perf_counter()
        cur2 = curate_smiles(ERLOTINIB_SMILES)
        a2 = predict_admet(cur2, models_dir=str(ADMET_MODELS_DIR))
        h2 = predict_herg(cur2, free_cmax_uM=0.1, models_dir=str(TOX_MODELS_DIR))
        aop2 = predict_aop_tox21(cur2, models_dir=str(TOX_MODELS_DIR))
        _ = predict_dili(cur2, daily_dose_mg=150.0, tox21_report=aop2, models_dir=str(TOX_MODELS_DIR))
        _ = predict_ames(cur2, models_dir=str(TOX_MODELS_DIR))
        _ = predict_acute_toxicity(cur2, models_dir=str(TOX_MODELS_DIR))
        _ = predict_clintox(cur2, models_dir=str(TOX_MODELS_DIR))
        _ = screen_nephro_neuro_mechanistic(cur2, admet_report=a2, aop_report=aop2)
        _ = predict_offtarget_and_ddi(cur2, admet_report=a2, herg_report=h2, models_dir=str(OFFTARGET_MODELS_DIR))
        total_s = time.perf_counter() - t1
        self.assertLess(total_s, 2.0, f"Combined warm Phase 2+3 Erlotinib inference took {total_s:.3f}s (limit < 2.0s)")


if __name__ == "__main__":
    unittest.main()
