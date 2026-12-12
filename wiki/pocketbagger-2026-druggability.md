# Gingrich et al. (2026) — PocketBagger: Generalizable Pocket Druggability Prediction via Positive–Unlabeled Learning

**Summary**: Introduces `PocketBagger`, the first positive–unlabeled (PU) bagging framework for structure-based pocket druggability prediction trained on 5.71M PDB `SURFNET` pockets (45,625 drug-like positives, 5.66M unlabeled) with 30% sequence-cluster-aware validation, an auxiliary Isolation Forest applicability-domain flag, and prevalence/Tukey-fence operating thresholds deployed weekly in `canSAR.ai`.
**Category**: Pocket-Classification
**Sources**: d6dd00147e.pdf, supplementary_pocketbagger_20260723_suppl.pdf
**Last updated**: 2026-12-11

---

## Citation & Overview

- **Authors**: Phillip W. Gingrich, Ansuman Biswas, Ioan L. Mica, Kevin M. Brammer, Zhigang Shu, David S. Maxwell, Kaitlyn P. Russell, and Bissan Al-Lazikani (corresponding author; UT MD Anderson Cancer Center, Houston, TX) (source: d6dd00147e.pdf).
- **Journal / Year**: *Digital Discovery* (RSC), 2026, 5, 5724–5736, doi:10.1039/d6dd00147e (published 28 October 2026, CC-BY-NC 4.0) (source: d6dd00147e.pdf).
- **Availability**: Open-source Python 3.12 code (`numpy`, `pandas`, `scikit-learn`, `imbalanced-learn`) at `https://github.com/a3d3a/PocketBagger` and FigShare (`doi:10.6084/m9.figshare.34700988`); predictions deployed and updated weekly in `canSAR.ai` (`https://cansar.ai`) (source: d6dd00147e.pdf).
- **Core Problem & Conceptual Distinction**:
  - Distinguishes **ligandability** (general capacity to bind a ligand) from **druggability** (compatibility with binding a drug-like small molecule consistent with Lipinski/Veber/Ghose envelopes) (source: d6dd00147e.pdf).
  - Across PDB structures in `canSAR`, only **6.6%** of pockets contain any ligand; treating unliganded pockets as confirmed "undruggable" negatives biases supervised models against truly novel druggable targets (historically exemplified by KRAS) (source: d6dd00147e.pdf).
  - `PocketBagger` resolves this by formulating druggability as **Positive–Unlabeled (PU) learning**: curated drug-like liganded pockets are positives, and all remaining cavities are treated as unlabeled rather than negative (source: d6dd00147e.pdf).

## Dataset Curation & Ligand/Pocket Definitions

### Curated Drug-Like Ligand Panel (Table S1)
- Starting from **49,698** unique HET records in the February 18, 2026 wwPDB Components file, ligands were standardized with `RDKit` (source: d6dd00147e.pdf; source: supplementary_pocketbagger_20260723_suppl.pdf).
- **Stringent "drug-like" filter** (**18,484** ligands): organic (carbon-containing), standard non-metal atoms only (`H, B, C, N, O, F, Si, P, S, Cl, Se, Br, I`), non-amino-acid/non-polymer, plus:
  - $\text{QED} \ge 0.5$, $200 \le \text{MW} \le 500\text{ Da}$, $-0.4 \le \text{aLogP} \le 5.6$, $\text{HBA} \le 10$, $\text{HBD} \le 5$, $\text{TPSA} \le 140\text{ \AA}^2$, $\text{ROTBONDS} \le 10$, $\text{HVY\_ATMS} \ge 10$ (source: d6dd00147e.pdf; source: supplementary_pocketbagger_20260723_suppl.pdf).
- **Near-boundary "reasonable" expansion**: An Isolation Forest trained on the stringent drug-like set in physicochemical descriptor space recovered **2,915** additional inlier ligands, yielding a final positive-defining panel of **21,399** ligands (source: d6dd00147e.pdf; source: supplementary_pocketbagger_20260723_suppl.pdf).

### Proteome-Scale Pocket Dataset & Sequence Clustering (Table S1)
- All PDB SEQRES chains were clustered at **30% sequence identity** using `MMseqs2` (retaining multiple chains per cluster to preserve conformational variability while keeping clusters disjoint across train/test splits) (source: d6dd00147e.pdf).
- **Final modeling dataset**: **5,709,689** `SURFNET`-derived `canSAR` pockets across **580,304** unique PDB protein chains spanning **24,101** sequence clusters — comprising **45,625 positive pockets** and **5,664,064 unlabeled pockets** (source: d6dd00147e.pdf; source: supplementary_pocketbagger_20260723_suppl.pdf).

### Pocket Descriptors (25 Features)
Retrieved from `canSAR`'s `SURFNET` pocket pipeline (source: supplementary_pocketbagger_20260723_suppl.pdf):
- **Geometry, enclosure & shape**: `POCKET_SIZE` (volume), `VOL_RATIO`, `BUR_VERTICES` (buried vertices), `ACC_VERTICES` (accessible vertices), `ACC_BUR_VERT_RATIO` (enclosure), `ACC_RATIO`, `MAX_DEPTH`, `LONG_AXIS`, `MEAN_AXIS`, `PCA_X`, `PCA_Y`, `PCA_Z`, `CONS_RATING` (surface roughness / average score on spheres within 5 Å of average position) (source: d6dd00147e.pdf; source: supplementary_pocketbagger_20260723_suppl.pdf).
- **Physicochemical & interaction potential**: `HP_RATIO` (hydrophobic/polar ratio), `NRM_HYD_RATIO`, `NRM_POLAR_RATIO`, `HB_ACCEPTOR`, `HB_DONOR`, `HB_BOTH`, `ANDREWS_ENERGY` (inverse Andrews energy), `HOT_FRACTION` (fraction of reactive groups in pocket) (source: supplementary_pocketbagger_20260723_suppl.pdf).
- **Secondary structure**: `HELIX`, `BETA_SHEET`, `LOOP`, `TURN` (% of pocket residues) (source: supplementary_pocketbagger_20260723_suppl.pdf).
- **Permutation feature importance (5-fold cluster-aware, average precision)**: Top drivers are geometric enclosure (`bur_vertices`), `vol_ratio`, pocket size/depth/axes (`pocket_size`, `max_depth`, `mean_axis`), and surface roughness (`cons_rating`), followed by second-order physicochemical discriminators (`nrm_polar_ratio`, `hp_ratio`, `hot_fraction`); hierarchical correlation clustering ($1 - R^2$ threshold 0.79, silhouette 0.35) groups descriptors into 11 coherent clusters (source: d6dd00147e.pdf).

## Model Architecture, Applicability Domain & Thresholding

- **PU Bagging (`BalancedBaggingClassifier`)**: Uses decision trees as base estimators; each bag retains all confirmed positives paired with an equally sized random subsample of unlabeled pockets as provisional negatives (source: d6dd00147e.pdf).
- **Hyperparameter tuning**: `BayesSearchCV` optimizes `max_depth` and `max_features` using **average precision** across 30%-sequence-cluster-disjoint validation folds with early stopping (full training pipeline: ~36 h wall time on Xeon Platinum 8380 / 1 TB RAM vs. ~5 days for the supervised baseline) (source: d6dd00147e.pdf).
- **Auxiliary Isolation Forest (Applicability Domain)**: Trained exclusively on training-set positives (weighted inversely by sequence-cluster positive count) with bootstrap Tukey-fence ($k = 1.5$) contamination estimation to classify test pockets as **inliers** vs. **outliers** relative to the positive training manifold — independent of the PocketBagger probability score (source: d6dd00147e.pdf).
- **Production thresholding guidance** (on cluster-aware out-of-fold scores; conventional recall cutoff = 0.5):
  1. **Upper Tukey fences** on the unlabeled OOF score distribution at $k = 1.5$ and $k = 3.0$ for high-stringency prioritization (source: d6dd00147e.pdf).
  2. **Elkan–Noto PU class-prior estimator** with isotonic calibration and inverse sequence-cluster weighting (mitigating SCAR violation from overrepresented families) to derive a prevalence-informed top-$p$ cutoff (source: d6dd00147e.pdf).
  3. **Depth-1 decision tree on Isolation Forest scores** separating positive-manifold regions from the unlabeled background (source: d6dd00147e.pdf).

## Quantitative Benchmarks

### 1. Nested Cross-Validation Across Leakage Regimes (Operating Threshold = 0.5, 5 Repeats)

| Split Regime | PocketBagger Recall | PocketBagger Recall@$K_i$ | Notes |
| :--- | :---: | :---: | :--- |
| **Random split** | $0.895 \pm 0.003$ | $0.948 \pm 0.002$ | Highest due to homology/chain leakage (source: d6dd00147e.pdf) |
| **Chain-aware** (PDB chain) | $0.895 \pm 0.005$ | $0.870 \pm 0.005$ | Structure-level ranking drops (source: d6dd00147e.pdf) |
| **Protein-aware** (UniProt ID) | $0.812 \pm 0.042$ | $0.815 \pm 0.033$ | Realistic novel-protein shift (source: d6dd00147e.pdf) |
| **Cluster-aware** (30% seq. id.) | **$0.804 \pm 0.055$** | **$0.805 \pm 0.059$** | Inliers: $0.808 \pm 0.054$; Outliers: $0.727 \pm 0.130$ (source: d6dd00147e.pdf) |
| **Label permutation null** | $0.450 \pm 0.200$ | $0.159 \pm 0.055$ | Conservative null baseline (source: d6dd00147e.pdf) |

- **PU vs. Supervised Baseline**: Disabling unlabeled undersampling (treating all unlabeled pockets as negatives with `class_weight='balanced'`) yielded similar ranking (`Recall@K_i` and AP) but a severely **compressed score distribution**, causing dramatically poorer recall at threshold 0.5 and narrow operational threshold range (source: d6dd00147e.pdf; source: supplementary_pocketbagger_20260723_suppl.pdf).
- **Cross-method context**: `PocketBagger`'s cluster-aware `Recall@K_i` ($0.805 \pm 0.059$) is comparable to reported top-$N$ recall for `GrASP` (0.813 on `HOLO4K`, 0.775 on `COACH420`) and `P2Rank` (0.812 on `HOLO4K`, 0.749 on `COACH420`), though protocols and splits are not strictly equivalent (source: d6dd00147e.pdf; source: supplementary_pocketbagger_20260723_suppl.pdf).

### 2. Targeted Protein-Family Holdouts (with All Overlapping 30% Sequence Clusters Removed)

| Held-Out Family | Overall Recall | Recall@$K_i$ | Inlier Recall | Outlier Recall ($n$ outliers) |
| :--- | :---: | :---: | :---: | :---: |
| **Protein Kinases** | 0.907 | 0.909 | ~0.91–0.96 | 0.380 ($n = 50$) |
| **Nuclear Hormone Receptors** | **0.960** | **0.938** | ~0.91–0.96 | 0.981 ($n = 52$) |
| **G Protein–Coupled Receptors (GPCRs)** | 0.894 | 0.838 | ~0.91–0.96 | — ($n = 83$) |

- Manual audit of the 31 missed kinase outliers showed **26/31** were tiny cavities mislabeled as positive due to crystallographic ligand-vicinity artifacts (e.g., `5S7U_A_8`, `6Z36_A_8`, `6SZM_A_8`) and **5/31** were `SURFNET` pocket-boundary errors (e.g., oversized `7PWD_A_1`), confirming that the Isolation Forest effectively flags anomalous/artifactual pockets (source: d6dd00147e.pdf; source: supplementary_pocketbagger_20260723_suppl.pdf).

### 3. Temporal & Sequence-Novelty Holdout vs. GrASP
- **Holdout set**: **26 unique PDB chains** (1 representative per cluster, **28 drug-like positive pockets**) released after July 26, 2023 (GrASP's GitHub weight release date) belonging to 30% sequence clusters never seen before that date; `PocketBagger` was retrained strictly on pre-July 26, 2023 structures (source: d6dd00147e.pdf).
- **Result**: `PocketBagger` maintained recall consistent with its cluster-aware CV estimate and achieved **higher recall than `GrASP`** under both conservative (ligand-anchored 4 Å atom mean probability $\ge 0.3$) and permissive (max probability $\ge 0.3$) criteria (authors frame this as a descriptive stress test given $n = 26$ chains and protocol differences) (source: d6dd00147e.pdf).

## Limitations

- **Upstream detector dependency**: The published implementation relies on `SURFNET` pocket descriptors from `canSAR`; erroneous pocket boundaries (over-merged or tiny artifact cavities) propagate into feature vectors (source: d6dd00147e.pdf).
- **Global sequence vs. local pocket similarity**: 30% sequence clustering prevents global homology leakage but does not guarantee local pocket-conformation independence (induced fit, loop flexibility, or convergent pockets across unrelated folds) (source: d6dd00147e.pdf).
- **PDB study bias & SCAR violation**: Experimental PDB structures are biased toward historically studied families; inverse cluster weighting mitigates but does not completely eliminate selection bias in Elkan–Noto class-prior estimation (source: d6dd00147e.pdf).
- **No functional/therapeutic annotation**: Predicts chemical compatibility with drug-like small molecules, without distinguishing orthosteric catalytic sites from allosteric sites or guaranteeing therapeutic modulation (source: d6dd00147e.pdf).

## Bio_V2 Implementation Notes

- **Runtime feasibility**: `PocketBagger` is pure Python (`scikit-learn` / `imbalanced-learn`), open source, and fast at inference time; however, its published feature pipeline consumes **25 `SURFNET`/`canSAR`-specific descriptors** (`BUR_VERTICES`, `CONS_RATING`, `ANDREWS_ENERGY`, `HOT_FRACTION`, etc.). In `Bio_V2`, we can either (a) query weekly pre-computed `canSAR.ai` scores via API for PDB structures, or (b) adopt the **PU-bagging + Isolation Forest AD + Tukey/Elkan–Noto thresholding architecture** natively in Python over `fpocket`/`dpocket` descriptors for novel/MD structures (source: d6dd00147e.pdf; source: supplementary_pocketbagger_20260723_suppl.pdf).
- **Scientific guardrails**:
  - **Adopt PU learning + AD flag for any custom Bio_V2 druggability model**: Never train a naive binary classifier labeling all unliganded PDB pockets as "undruggable"; always pair continuous druggability scores with an Isolation Forest applicability-domain flag to catch crystallographic artifacts and out-of-distribution cavities (source: d6dd00147e.pdf).
  - **Enforce 30% sequence-cluster splits**: Any internal benchmarking of `Bio_V2` pocket classifiers must use $\le 30\%$ sequence-identity group splits rather than random splits (which inflate Recall@$K_i$ from 0.805 to 0.948) (source: d6dd00147e.pdf).

## Related pages
- [[pocket-druggability]]
- [[hussein-2015-pockdrug]]
- [[leguilloux-2009-fpocket]]
- [[krivak-2018-p2rank]]
- [[p2rank-pocket-detection]]
- [[binding-site-detection]]
- [[benchmarking-datasets]]
- [[cryptic-and-allosteric-pockets]]
