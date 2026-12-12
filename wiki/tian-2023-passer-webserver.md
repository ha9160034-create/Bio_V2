# PASSer: Fast and Accurate Prediction of Protein Allosteric Sites (Web Server)

**Summary**: Summary of Tian, Xiao, Jiang & Tao (*Nucleic Acids Research* Web Server issue, 2023), describing the unified PASSer web platform hosting three pre-trained allosteric site prediction models (Ensemble XGBoost+GCNN, AutoGluon AutoML, and LightGBM LambdaMART learning-to-rank) alongside standardized open-source ASD/CASBench data preparation scripts.
**Category**: Pocket-Classification
**Sources**: `gkad303.pdf`
**Last updated**: 2026-12-11

---

## Citation & Overview

- **Authors**: Hao Tian, Sian Xiao, Xi Jiang, and Peng Tao (Department of Chemistry & Department of Statistical Science, Center for Research Computing, CD4, Southern Methodist University, Dallas, TX) (source: gkad303.pdf).
- **Publication**: *Nucleic Acids Research*, 2023, Vol. 51, Web Server issue, W427–W431 (`doi:10.1093/nar/gkad303`; published online April 27, 2023) (source: gkad303.pdf).
- **URL & Code Availability**:
  - Web server: `https://passer.smu.edu` (no login required; uploaded files deleted post-calculation; >49,000 visits across >70 countries and >6,200 completed jobs since 2020 launch) (source: gkad303.pdf).
  - Standardized training data preparation scripts: `https://github.com/smu-tao-group/PASSerRank` and Zenodo `doi:10.5281/zenodo.7818017` (source: gkad303.pdf).

## Architecture, Software Stack & Workflow

- **Platform**: Python backend with **Django v3.1.2**, hosted on SMU HPC clusters; interactive 3D structure/pocket visualization powered by **JSmol**; downloadable `.zip` package includes protein and pocket PDB files, **VMD** and **PyMOL** visualization scripts, and prediction tables for all detected pockets (source: gkad303.pdf).
- **Pocket detection**: Accepts RCSB PDB ID (auto-scraped) or user-uploaded PDB file with optional chain ID selection, then runs **FPocket** to detect candidate pockets and compute 19 physicochemical/geometric descriptors (source: gkad303.pdf).
- **Three Hosted ML Models & Dependencies** (source: gkad303.pdf):
  1. **Ensemble Learning (`PASSer`)**: Averages predicted probabilities from **XGBoost v1.3.3** (trained on 19 FPocket descriptors) and a **Graph Convolutional Neural Network (GCNN)** built with **DGL v0.4.3** (operating on an atomic connectivity graph for each pocket).
  2. **Automated Machine Learning (`PASSer2.0`)**: **AutoGluon v0.3.1** tabular stack of 14 base models (e.g., SVM, RF, XGBoost, neural networks) trained on FPocket descriptors; outputs probabilities.
  3. **Learning-to-Rank (`PASSerRank`)**: **LightGBM v3.3.4** with the boosted-tree **LambdaRank / LambdaMART** objective; ranks all pockets in a protein by allosteric relevance and outputs unbounded **rank scores** rather than probabilities.

## Standardized Data Preparation & Imbalance Handling

- **ASD Cleaning Pipeline** (from 1,949 ASD entries; automated in `PASSerRank` repo) (source: gkad303.pdf):
  1. Remove structures with resolution $> 3\text{ \AA}$.
  2. Remove structures with missing residues in the allosteric site.
  3. Remove redundant proteins with sequence identity $\ge 30\%$.
  4. Run FPocket and label the single pocket whose center of mass (CoM) has the smallest Euclidean distance to the modulator's CoM as positive (allosteric); remove proteins where this closest pocket is $> 10\text{ \AA}$ from the modulator.
  5. Result: **207 clean ASD proteins** for `PASSerRank` (compared with **90 ASD proteins** for Ensemble Learning and **204 ASD+ASBench proteins** for AutoML) (source: gkad303.pdf).
- **External Test Set (CASBench)**: Applying the same cleaning criteria to **CASBench** produced **1,049 proteins** for external evaluation of ASD-trained models (source: gkad303.pdf).
- **Splitting & Cross-Validation**:
  - Ensemble & AutoML: random **60% train / 20% validation / 20% test** split (source: gkad303.pdf).
  - Learning-to-Rank: random **80% train / 20% test** split with **5-fold cross-validation** on the training set (preferred over 60/20/20 due to small sample size) (source: gkad303.pdf).
- **Class Imbalance Strategies** (each protein has >10 pockets but typically only 1 positive pocket) (source: gkad303.pdf):
  - **GCNN**: random undersampling of negatives to a fixed 4:1 negative-to-positive ratio.
  - **AutoML**: top-6 FPocket score cutoff during training.
  - **XGBoost & Learning-to-Rank**: minority-class weighting via `scale_pos_weight` so all negative pockets are retained without discarding data or synthesizing unphysical oversampled pockets.

## Performance & Model Selection Guidance

*Note: The authors explicitly caution that reported metrics across the three models are not directly comparable because each was originally trained/evaluated on different dataset subsets* (source: gkad303.pdf).

| Model | Precision | Recall | F1 Score | Top-1 | Top-3 | Runtime (100–300 res) | Output Type | Recommended Use |
|---|---|---|---|---|---|---|---|---|
| **Ensemble learning** (`XGBoost + GCNN`) | 0.726 | **0.847** | **0.782** | 60.7% | **84.9%** | Fast (1–2 s) | Probability | Time-sensitive tasks & interpretable probabilities (source: gkad303.pdf) |
| **Automated ML** (`AutoGluon`) | **0.850** | 0.616 | 0.701 | **65.1%** | 82.7% | Slow (~20 s; loads 14 models) | Probability | High-precision interpretable probabilities (source: gkad303.pdf) |
| **Learning-to-rank** (`LightGBM LambdaMART`) | 0.662* | 0.662* | 0.662* | 59.5% | 83.6% | Fast (1–2 s, fastest) | Rank score | Time-sensitive tasks & standardized benchmarking (source: gkad303.pdf) |

*\*For Learning-to-rank, only the single highest-scoring pocket per protein is predicted positive when computing binary metrics, forcing FP = FN and therefore Precision = Recall = F1* (source: gkad303.pdf).

- **Case Study & Applications**:
  - On the LOV domain of *Phaeodactylum tricornutum* Aureochrome 1a (**PDB ID `5DKK`**, chain A), Ensemble Learning assigned the true allosteric pocket **89.65%** probability as Top-1 (source: gkad303.pdf).
  - Used in consensus workflows alongside **AllositePro** (SARS-CoV-2 NSP10/NSP16 methyltransferase allosteric site validation) and **CASTp** (APOL1 / *E. coli* $\beta$-glucuronidase studies) (source: gkad303.pdf).

## Bio_V2 Implementation Notes

- **Runtime feasibility**:
  - **Remote API**: `https://passer.smu.edu` provides fast (1–2 s for Ensemble / Learning-to-Rank; ~20 s for AutoML) no-login predictions and downloadable PDB/PyMOL/VMD artifacts (source: gkad303.pdf).
  - **Local offline replication**: The **Learning-to-Rank** (`LightGBM` + `LambdaRank`) and **XGBoost** branches can run completely offline in `Bio_V2` with `fpocket` + `lightgbm`/`xgboost`, using the open-source `PASSerRank` ASD/CASBench preprocessing pipeline (`<= 3 Å`, `<= 30%` seq ID, `< 10 Å` CoM cutoff) (source: gkad303.pdf).
- **Scientific guardrails**:
  - Use **`scale_pos_weight`** (rather than SMOTE/oversampling or aggressive pocket truncation) when training local gradient-boosted allosteric classifiers so all negative pockets contribute without generating unphysical synthetic descriptors (source: gkad303.pdf).
  - Never compare PASSer Ensemble, AutoML, and LambdaMART raw scores directly across models: Ensemble/AutoML output calibrated-style probabilities whereas LambdaMART outputs protein-relative **rank scores** (source: gkad303.pdf).
  - Because all three models rely on **FPocket** for candidate generation, validate high-priority targets with a consensus pocket detector (e.g., [[p2rank-pocket-detection]]) and/or dynamics-based validation ([[greener-2015-allopred]], [[molecular-dynamics-simulation]]) (source: gkad303.pdf).

## Related pages

- [[allosteric-site-prediction]]
- [[xiao-2022-passer2]]
- [[fpocket-and-mdpocket]]
- [[p2rank-pocket-detection]]
- [[asd2023-allosteric-database]]
- [[greener-2015-allopred]]
- [[cryptic-and-allosteric-pockets]]
- [[binding-site-detection]]
- [[benchmarking-datasets]]
