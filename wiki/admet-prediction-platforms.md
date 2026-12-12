# ADMET Prediction Platforms

**Summary**: Comparative technical guide to major public in silico ADMET prediction platforms—SwissADME, pkCSM, and ADMETlab 3.0 (plus admetSAR 2.0, FAF-Drugs4, vNN-ADMET, ADMETboost, and Interpretable-ADMET)—covering endpoint coverage, modeling architectures, physicochemical thresholds, uncertainty quantification, and offline `Bio_V2` architecture choices.
**Category**: QSAR-ADMET
**Sources**: srep42717.pdf; jm5b00104.pdf; gkae236.pdf; 2607.10729v1.pdf; medicinal-chemistry.pdf
**Last updated**: 2026-12-11

---

## Why Early ADMET Profiling Matters

Preclinical drug discovery suffers ~93% attrition, and >75% of clinical candidates fail—with ~40% of attrition caused by poor ADME/pharmacokinetics and up to 30% by toxicity (source: gkae236.pdf). Early in silico ADMET profiling filters liabilities (solubility, permeability, efflux, CYP-mediated drug–drug interactions, hERG cardiotoxicity, hepatotoxicity, mutagenicity) before costly synthesis and animal testing (source: srep42717.pdf; jm5b00104.pdf; gkae236.pdf).

## Head-to-Head Comparison of Major Public ADMET Platforms

| Feature | **ADMETlab 3.0** (2024) | **SwissADME** (2017) | **pkCSM** (2015) | **admetSAR 2.0** | **FAF-Drugs4** |
|---|---|---|---|---|---|
| **Total Endpoints / Rules** | **119** (21 physchem, 20 medchem, 34 ADME, 36 Tox, 8 toxicophore rules) | **31** (12 physchem, 10 medchem, 9 ADME, **0 Tox**) | **36** (6 physchem, 20 ADME, 10 Tox) | **52** (5 physchem, 35 ADME, 12 Tox) | **40** (20 physchem, 16 medchem, 4 toxicophore rules) |
| **Core ML Architecture** | Multi-task Chemprop **DMPNN + RDKit 2D descriptors (`DMPNN-Des`)** (77 models on >400k entries) | Balanced RBF-kernel **SVMs** on 50 global physchem descriptors (no FPs) + **BOILED-Egg** + GB/SA **iLOGP** | **Cutoff Scanning** shortest-path pharmacophore graph signatures + RDKit descriptors + Kazius SMARTS (30 models) | Fingerprint-based ML classifiers/regressors | Rule-based + physicochemical filtering |
| **PAINS / Structural Alerts** | Yes (Scopy + 6 frequent-hitter filters) | Yes (**481 PAINS** + **105 Brenk** alerts) | Kazius mutagenicity SMARTS (no PAINS filter) | No | Yes |
| **Uncertainty Estimation** | **Yes** (Evidential DL for regression; MC Dropout + Youden's index for classification — **API only**) | No | No | No | No |
| **Programmatic API** | **Yes** (Django Ninja REST API, $\le 5$ req/s, Molecule Wash + Batch CSV) | No (web only) | No (web batch upload only) | Limited | Web only |
| **Runtime (1,000 mols)** | **87 s** | 1,560 s | 1,845 s | 267 s | 967 s |
| **Primary Source** | (source: gkae236.pdf) | (source: srep42717.pdf; gkae236.pdf) | (source: jm5b00104.pdf; gkae236.pdf) | (source: gkae236.pdf) | (source: gkae236.pdf) |

## Key Endpoint Rules, Thresholds, and Modeling Trade-Offs

1. **Physicochemical & Drug-Likeness Thresholds (SwissADME / Medicinal Chemistry)**:
   - **Bioavailability Radar optimal zone**: $\text{MW } 150\text{--}500\text{ g/mol}$, $\text{TPSA } 20\text{--}130\text{ \AA}^2$, $\text{XLOGP3 } -0.7\text{ to }+5.0$ (or $+6.0$), $\text{ESOL } |\log S| \le 6$, $\text{Fraction } C_{sp^3} \ge 0.25$, $\text{rotatable bonds} \le 9$ (source: srep42717.pdf).
   - **Rule sets**: Lipinski ($\text{MLOGP} < 4.15$), Ghose, Veber, Egan, Muegge, Teague lead-likeness, and Abbott Bioavailability Score (11%/17%/56%/85% probability of $\ge 10\%$ rat oral bioavailability) (source: srep42717.pdf).
   - **Solubility classes ($\log S$)**: `insoluble < -10 < poorly < -6 < moderately < -4 < soluble < -2 < very < 0 < highly` (source: srep42717.pdf).
   - **Consensus $\log P$**: Averaging diverse predictors (iLOGP, XLOGP3, WLOGP, MLOGP, SILICOS-IT) improves accuracy over any single $\log P$ method (source: srep42717.pdf).
2. **Absorption & Distribution**:
   - **BOILED-Egg** (WLOGP vs. TPSA) cleanly separates passive HIA (10-fold CV ACC 92%, MCC 0.65) and passive BBB permeation (ACC 88%, MCC 0.75), overlaid with P-gp efflux (`PGP+`/`PGP-`), though it does not capture active transporters beyond P-gp (source: srep42717.pdf).
   - **Intestinal pH effect**: Passive GI absorption peaks in the small intestine (pH 6.0–8.3), favoring weakly basic drugs (un-ionized at intestinal pH) over weak acids, while esters risk acid hydrolysis in the stomach (pH 1.8–2.2); see [[medicinal-chemistry-textbook]] for physiological pH and Phase I/II metabolic reaction fundamentals (source: medicinal-chemistry.pdf).
3. **Metabolism (CYP450) & Toxicity**:
   - Five major CYP isoforms (**CYP1A2, CYP2C19, CYP2C9, CYP2D6, CYP3A4**) metabolize 50–90% of clinical drugs; SwissADME uses balanced descriptor-only SVMs (external AUC 0.81–0.91) to limit scaffold overfitting, pkCSM achieves AUC 0.84–0.88 on CYP inhibitors (lower on CYP3A4 substrates: 0.676), and ADMETlab 3.0 expands to 14 metabolism + 36 toxicity endpoints (including hERG, DILI, AMES, nephro-/neuro-/oto-/hemato-/geno-toxicity, and A549/HEK293/RPMI-8226 cytotoxicity; classification AUC 0.72–0.99) (source: srep42717.pdf; jm5b00104.pdf; gkae236.pdf).
4. **Architectural Lesson (`DMPNN-Des` vs. Descriptor-Only vs. Outliers)**:
   - Combining local graph message passing with global RDKit 2D descriptors (`DMPNN-Des` in ADMETlab 3.0) outperformed pure graph attention (MGA) on **47/59** classification tasks (source: gkae236.pdf).
   - **Validation caveats across platforms**: ADMETlab 3.0 reports **random 8:1:1 split** metrics (optimistic relative to scaffold/frontier splits); pkCSM emphasizes **"-10% outlier removed"** $R^2$ alongside full-dataset metrics (source: gkae236.pdf; jm5b00104.pdf; 2607.10729v1.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**:
  - **Tier 1 (100% Offline, Milliseconds/Molecule in Python)**: Implement physicochemical descriptors, Lipinski/Ghose/Veber/Egan/Muegge, BOILED-Egg (WLOGP + TPSA), ESOL/Ali solubility, PAINS (481 SMARTS) + Brenk (105 SMARTS), and Ertl SA Score directly in `rdkit` (source: srep42717.pdf).
  - **Tier 2 (100% Offline Local ML Models)**: Train multi-task `chemprop` (`DMPNN-Des` with evidential uncertainty / MC dropout) and `RDKit2D + Morgan` GBDT/RF ensembles on curated TDC/ChEMBL datasets (source: gkae236.pdf; 2102.09548v2.pdf).
  - **Tier 3 (Optional External API)**: Query **ADMETlab 3.0 REST API** ($\le 5$ req/s) when full 119-endpoint coverage + API uncertainty flags are desired (noting its CC BY-NC non-commercial license) (source: gkae236.pdf).
- **Scientific guardrails**:
  - **Predictors are never experimental ground truth**: Never train `Bio_V2` models on outputs from legacy ADMET tools (e.g., BIOVIA Pipeline Pilot fields in CMNPD) as if they were measured endpoints (source: 2607.10729v1.pdf).
  - Always surface **uncertainty / Applicability Domain flags** alongside every ADMET prediction, especially for natural products or beyond-Rule-of-5 molecules (PROTACs, macrocycles) (source: gkae236.pdf; 2607.10729v1.pdf).

## Related pages
- [[daina-2017-swissadme]]
- [[pires-2015-pkcsm]]
- [[admetlab-3-2024]]
- [[medicinal-chemistry-textbook]]
- [[chemical-screening-artifacts]]
- [[applicability-domain-and-splitting]]
- [[molecular-ml-benchmarks-tdc-moleculenet]]
