# Pocket Druggability

**Summary**: Pocket druggability quantifies whether a detected 3D protein cavity can bind an orally bioavailable, drug-like small molecule with high affinity—distinct from generic ligandability—and is best assessed via boundary-robust consensus models (PockDrug), positive–unlabeled (PU) learning with applicability-domain flags (PocketBagger), and orthogonal geometric + energetic/hotspot workflows.
**Category**: Pocket-Classification
**Sources**: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf; d6dd00147e.pdf; supplementary_pocketbagger_20260723_suppl.pdf; molecules-27-07103-v2.pdf; ijms-23-12462.pdf; Fpocket An open source platform for ligand pocket detection.pdf
**Last updated**: 2026-12-11

---

## Ligandability vs. druggability

- **Ligandability ("bind-ability")** is the general capacity of a cavity to bind *any* small molecule (including sugars, cofactors, ions, or high-polarity metabolites), which is what `fpocket` 1.0's PLS score and `P2Rank`'s ligandability score estimate (source: Fpocket An open source platform for ligand pocket detection.pdf; ijms-23-12462.pdf; d6dd00147e.pdf).
- **Structural druggability** is the stricter compatibility with binding a **drug-like small molecule** (e.g., `PocketBagger`'s positive-defining envelope: $\text{QED} \ge 0.5$, $200 \le \text{MW} \le 500\text{ Da}$, $-0.4 \le \text{aLogP} \le 5.6$, $\text{HBA} \le 10$, $\text{HBD} \le 5$, $\text{TPSA} \le 140\text{ \AA}^2$, $\text{ROTBONDS} \le 10$, $\ge 10$ heavy atoms) (source: d6dd00147e.pdf; supplementary_pocketbagger_20260723_suppl.pdf).
- Because up to **60% of clinical trial failures** stem from non-druggable targets, druggability triage is essential before committing to virtual screening or lead optimization (source: molecules-27-07103-v2.pdf).

## Core physicochemical determinants & size guardrails

Across `SiteMap`, `PockDrug`, `PocketBagger`, and structural surveys, druggability is governed by a hierarchy of geometric and chemical descriptors:
- **Primary geometric drivers**: **Enclosure / buriedness** (e.g., `bur_vertices`, `vol_ratio`), **pocket volume** (typically **200–800 Å³** for pharmacological ligands), **depth**, and **surface roughness** (`cons_rating`) discriminate non-druggable from difficult cavities (source: ijms-23-12462.pdf; molecules-27-07103-v2.pdf; d6dd00147e.pdf).
- **Secondary physicochemical drivers**: **Hydrophobicity / polar balance** (`hp_ratio`, `nrm_polar_ratio`), **aromaticity**, **hydroxyl composition**, and **H-bond donor/acceptor capacity** discriminate difficult from truly druggable pockets (source: molecules-27-07103-v2.pdf; Nucl.AcidsRes.-2015-Hussein-W436-421.pdf; d6dd00147e.pdf).
- **Validated residue-count guardrails (`PockDrug`)**:
  - **$\ge 14$ residues**: Reliable size for standard druggability scoring;
  - **10–13 residues**: Caution zone (~10% of druggable pockets; frequently small decoys);
  - **$< 10$ residues**: Non-druggable decoy cavities (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).

## Comparative overview of druggability models & thresholds

| Method / Tool | Paradigm | Decision Thresholds | Key Benchmark Performance | Main Strength & Limitation |
|---|---|---|---|---|
| **PocketBagger** (2026) | **PU-learning** (`BalancedBaggingClassifier` on 5.71M `SURFNET` pockets, 45,625 positives) + Isolation Forest AD | Conventional 0.5; high-stringency **Tukey fences ($k=1.5, 3.0$)** & **Elkan–Noto** class-prior cutoff | 30% cluster-aware Recall **0.804 ± 0.055**, Recall@$K_i$ **0.805 ± 0.059**; family holdouts: NHR **0.960**, Kinases **0.907**, GPCR **0.894** | Eliminates false-negative bias (only 6.6% of PDB pockets are liganded); provides AD outlier flag; depends on `SURFNET`/`canSAR` descriptors (source: d6dd00147e.pdf) |
| **PockDrug-Server** (2015) | **7-model consensus LDA** (hydrophobicity, volume, aromaticity/hydroxyl) | **$P > 0.5$** = druggable (NRDLD means: **0.87 ± 0.15** vs. **0.18 ± 0.15**) | NRDLD acc **>83–94.6%** (MCC 0.650–0.885); **Apo139** acc **91.4% (`fpocket`) / 93.5% (`DoGSite`)**, MCC 0.450/0.515 | Robust across pocket-boundary methods (`prox4`, `prox5.5`, `fpocket`, `DoGSite`); outputs ensemble SD; web-only (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf) |
| **SiteMap** (Schrödinger) | Geometry + hydrophilic/hydrophobic grid | **SiteScore > 0.8** (binding site); **Dscore > 0.83** (druggable) | **86%–96%** validation/test accuracy; used in 53.3% of 2016–2022 studies | Rich hydrophobic/hydrophilic maps; stronger on enzymes than receptors; commercial license (source: molecules-27-07103-v2.pdf) |
| **FTMap** | Energetic / hotspot (16 organic probes, CHARMM) | Consensus cluster **$S > 16$** + ≥1 secondary hotspot within **8 Å** | Correlates with experimental NMR fragment screening | Training-set-free; **fails on proteins >1,100 residues**; static receptor (source: molecules-27-07103-v2.pdf) |
| **fpocket score** / **DoGSiteScorer** | Single-detector geometry/ML | Native score cutoffs | **Apo139**: `fpocket` acc **47.5%** (MCC 0.198); `DoGSiteScorer` **79.1%** (MCC 0.328) | Fast and built-in, but fragile to apo pocket-boundary shifts (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf) |

## Methodological pitfalls: negative-label bias, data leakage, and static structures

1. **Positive–Unlabeled vs. naive binary labeling**: Only **6.6%** of PDB cavities contain a bound ligand; treating all unliganded pockets as confirmed negatives compresses probability distributions and penalizes novel druggable targets (like KRAS) (source: d6dd00147e.pdf).
2. **Homology leakage inflation**: Random train/test splits inflate `PocketBagger` Recall@$K_i$ from **0.805** (30% sequence-cluster-aware) to **0.948**; realistic generalization requires $\le 30\%$ sequence-identity group splits (source: d6dd00147e.pdf).
3. **Orthogonal consensus**: Liao et al. (2022) recommend pairing a geometry-based druggability predictor (`SiteMap` or `PockDrug`) with an energy/hotspot predictor (`FTMap`)—and warn that sequence-based druggability alone predicts **< 10%** of the human proteome as druggable (source: molecules-27-07103-v2.pdf).
4. **Static-structure blindness**: Static druggability models miss cryptic pockets that open dynamically; cosolvent MD (`MixMD`, `mLMMD`, `SWISH`) or MD pocket tracking (`mdpocket`) is required when static cavities score poorly (source: molecules-27-07103-v2.pdf; fpocket online tools for protein ensemble pocket detection and tracking.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: `PocketBagger` (Python `scikit-learn`/`imbalanced-learn`) and `fpocket`/`dpocket` descriptors run 100% offline; `canSAR.ai` provides weekly pre-computed `PocketBagger` scores via API for PDB targets. `SiteMap` is commercial and `PockDrug`/`FTMap` are external web servers.
- **Scientific guardrails**: (1) Enforce `PockDrug`'s **residue-count tiers** (<10 residues = decoy, 10–13 = caution, ≥14 = standard) and flag typical druggable volumes (**200–800 Å³**); (2) In any custom `Bio_V2` offline druggability model trained on `fpocket` descriptors, use **PU bagging (`BalancedBaggingClassifier`) + Isolation Forest applicability-domain outlier detection + 30% MMseqs2 cluster splits** rather than naive supervised binary classification; (3) Report both continuous probability and uncertainty (ensemble SD + AD inlier/outlier flag), and never equate structural druggability with functional/therapeutic efficacy (orthosteric vs. allosteric role must be classified separately).

## Related pages
- [[hussein-2015-pockdrug]]
- [[pocketbagger-2026-druggability]]
- [[active-sites-in-silico-review-2022]]
- [[fpocket-and-mdpocket]]
- [[p2rank-pocket-detection]]
- [[binding-site-detection]]
- [[allosteric-site-prediction]]
- [[mixed-solvent-molecular-dynamics]]
