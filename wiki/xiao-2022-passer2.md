# PASSer2.0: Accurate Prediction of Protein Allosteric Sites Through Automated Machine Learning

**Summary**: Summary of Xiao, Tian & Tao (*Frontiers in Molecular Biosciences*, 2022), which defines an FPocket-based baseline for allosteric site prediction and introduces PASSer2.0 using AutoGluon automated machine learning on 19 FPocket pocket descriptors.
**Category**: Pocket-Classification
**Sources**: `fmolb-09-879251.pdf`
**Last updated**: 2026-12-11

---

## Citation & Overview

- **Authors**: Sian Xiao, Hao Tian, and Peng Tao (Department of Chemistry, Center for Research Computing, CD4, Southern Methodist University, Dallas, TX) (source: fmolb-09-879251.pdf).
- **Publication**: *Frontiers in Molecular Biosciences*, July 11, 2022, Vol. 9, Article 879251 (`doi:10.3389/fmolb.2022.879251`) (source: fmolb-09-879251.pdf).
- **Web Server & API**: Integrated into the Protein Allosteric Sites Server (`https://passer.smu.edu`) with a REST CLI endpoint (source: fmolb-09-879251.pdf):
  ```bash
  curl -X POST -d pdb=5dkk -d chain=A -d model=autoML https://passer.smu.edu/api
  ```
  which returns the top 3 pocket probabilities and their residues in JSON format (source: fmolb-09-879251.pdf).

## Dataset, Pocket Detection & Class Imbalance

- **Protein dataset**: Combined **90 filtered proteins from ASD** (resolution $\le 3\text{ \AA}$, no missing residues in the allosteric site, sequence identity $\le 30\%$) with **138 proteins from the ASBench core-diversity set**, yielding **204 unique proteins** after deduplication (source: fmolb-09-879251.pdf).
- **Split**: Randomly partitioned into **122 training** (60%), **41 validation** (20%), and **41 test** (20%) proteins (source: fmolb-09-879251.pdf).
- **Pocket features**: Detected with **FPocket**, producing **19 numerical descriptors** per pocket. Across the 204 proteins, FPocket detected **4 to 91 pockets per protein** (average **25 pockets/protein**, total **5,155 pockets**) (source: fmolb-09-879251.pdf).
- **Labeling**:
  - For the 90 ASD proteins: labeled `1` (positive) if containing at least one allosteric modulator-binding residue (133 positives out of 2,123 pockets) (source: fmolb-09-879251.pdf).
  - For the 138 ASBench proteins: labeled `1` only for the single pocket whose centroid is closest to the allosteric modulator (out of 3,708 pockets) (source: fmolb-09-879251.pdf).
  - Overall class imbalance: only **251 / 5,155 (4.87%)** pockets are positive (source: fmolb-09-879251.pdf).
- **Under-sampling via FPocket rank cutoff**: Oversampling was avoided to prevent overfitting and biologically invalid synthetic pockets. Instead, training pockets were under-sampled by keeping only the top-$N$ FPocket-scored pockets per training protein (testing cutoffs $N \in \{4, 5, 6, 7, 8\}$ over 10 independent runs each; nearly 90% of positive pockets appear within FPocket's top 8). A **cutoff of 6** achieved the optimal precision–recall balance (highest F1); validation and test sets were always evaluated on **all** detected pockets with a probability threshold of **0.5** (source: fmolb-09-879251.pdf).

## FPocket Baseline & AutoML Comparison

- **FPocket Baseline**: Predicts only the #1 FPocket-scored pocket per protein as allosteric and all others as negative. Across all 204 proteins, the #1 FPocket pocket is positive in **70.6%** of proteins (144 TP, 60 FP, 107 FN, 4,844 TN), and positive pockets appear in the top 3 for **84.3%** of test proteins (source: fmolb-09-879251.pdf).
- **AutoML Frameworks**: Compared **AutoKeras v1.0.16** (Bayesian optimization + network morphism) against **AutoGluon v0.2.0** (14 base models including Random Forest, XGBoost, and neural networks, combined via multi-layer stacking and $k$-fold bagging) (source: fmolb-09-879251.pdf).

| Model / Evaluation Set | Accuracy | Precision | Recall | F1 Score | Top-1 | Top-2 | Top-3 |
|---|---|---|---|---|---|---|---|
| **FPocket Baseline (all 204)** | 0.968 | 0.706 | 0.574 | 0.633 | 70.6% | — | 84.3% (test) |
| **FPocket Baseline (abstract/subset)** | 0.968 | 0.689 | 0.571 | 0.624 | — | — | — |
| **AutoKeras (validation, cutoff=6)** | 0.955 | 0.853 | 0.595 | 0.675 | — | — | — |
| **AutoGluon / PASSer2.0 (validation, cutoff=6)** | **0.976** | **0.919** | **0.656** | **0.754** | — | — | — |
| **AutoGluon / PASSer2.0 (test set, 41 proteins)** | — | **0.850** | **0.616** | **0.701** | **65.1%** | **77.8%** | **82.7%** |

(All metrics from source: fmolb-09-879251.pdf).

## External Validation on Novel Proteins

- Tested on **50 randomly selected proteins** from the ASBench core set excluded from the core-diversity set: true allosteric sites ranked **Top-1 in 22**, **Top-2 in 11**, and **Top-3 in 3** proteins, giving **72% (36/50) Top-3 accuracy** (source: fmolb-09-879251.pdf).
- Detailed 9-protein structural showcase (`2FPL`, `2R1R`, `3BCR`, `4PFK`, `1Q5O`, `3PEE`, `4HO6`, `1XMV`, `2OZ6`): Top-1 hit in 7/9 (probabilities 58.94%–96.12%); in the remaining two (`1XMV`, `2OZ6`), the predicted Top-1 pocket lay immediately adjacent to and partially merged with the labeled allosteric pocket ranked #2 (77.20% and 51.09%), illustrating a pocket-splitting boundary artifact from FPocket preprocessing rather than a true distant false positive (source: fmolb-09-879251.pdf).

## Bio_V2 Implementation Notes

- **Runtime feasibility**: Can be called remotely via the `PASSer` REST API (`POST https://passer.smu.edu/api` with `model=autoML`) or replicated **offline in Python** using `fpocket` (19 pocket descriptors) + `AutoGluon-Tabular` (or a lightweight `scikit-learn`/`XGBoost` ensemble trained with top-6 pocket under-sampling) (source: fmolb-09-879251.pdf).
- **Scientific guardrails**:
  - **FPocket ceiling & boundary artifacts**: PASSer2.0 depends entirely on FPocket's 19 static descriptors—if FPocket splits one biological allosteric cavity into two adjacent sub-pockets (as seen in `1XMV` and `2OZ6`) or misses a cryptic/shallow pocket, PASSer2.0 cannot recover it; always inspect the **Top-3** pockets rather than Top-1 alone (source: fmolb-09-879251.pdf).
  - **Baseline sanity check**: Any custom allosteric classifier built in `Bio_V2` must beat the simple FPocket #1 baseline (`F1 = 0.633`, `Precision = 0.706`, `Recall = 0.574`) on non-redundant splits ($\le 30\%$ sequence identity) (source: fmolb-09-879251.pdf).
  - **No active-site or dynamics awareness**: Unlike [[greener-2015-allopred]], PASSer2.0 does not require active-site coordinates, which makes it broadly applicable, but it cannot verify allosteric signal propagation to an orthosteric site (source: fmolb-09-879251.pdf).

## Related pages

- [[allosteric-site-prediction]]
- [[fpocket-and-mdpocket]]
- [[tian-2023-passer-webserver]]
- [[greener-2015-allopred]]
- [[pocket-druggability]]
- [[binding-site-detection]]
- [[cryptic-and-allosteric-pockets]]
- [[benchmarking-datasets]]
