# Falcón-Cano et al. (2025) — hERG Toxicity Prediction Using XGBoost and Isometric Stratified Ensemble Mapping

**Summary**: A large-scale, imbalance-aware QSAR framework trained on 291,219 curated hERG compounds that pairs a 29-model balanced XGBoost ensemble with recursive variable selection (RVS/RVE) and 2D Isometric Stratified Ensemble (ISE) mapping for joint applicability domain and prediction confidence triage.
**Category**: Toxicity-OffTarget
**Sources**: hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf
**Last updated**: 2026-12-11

---

## Dataset, curation, and severe class imbalance

Falcón-Cano et al. (2025) built an imbalanced-HTS-realistic hERG (Kv11.1) blocker classifier using the largest public integrated hERG dataset originally compiled by Sato et al. (2018) and partitioned by Ogura et al. (2019) from ChEMBL, PubChem, GOSTAR, and hERG Central (source: hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf).

- **Activity definition**: hERG inhibitors defined as $\text{IC}_{50} \le 10\,\mu\text{M}$ (or $\ge 50\%$ inhibition at $10\,\mu\text{M}$ when $\text{IC}_{50}$ is absent); all others labeled non-inhibitors (source: hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf).
- **Curation pipeline** (KNIME v4.7.8 + RDKit): Removal of valence errors and d-block organometallics, salt/hydrate stripping (retaining largest fragment), tautomer/charge neutralization using Kamel et al. RxN rules, 2D-only deduplication via stereochemistry-stripped InChIKeys, and removal of compounds with conflicting class labels (source: hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf).
- **Dataset composition after curation**:

| Dataset | Output Molecules | Inhibitors | Non-Inhibitors | Imbalance Ratio (IR) | Murcko Scaffolds |
|---|---|---|---|---|---|
| **Modeling set** (90% train / 10% internal test) | 203,425 | 6,915 | 196,510 | 28.42:1 | 71,831 |
| **External Test I (ET I, Ogura split)** | 87,306 | 2,964 | 84,342 | 28.46:1 | 42,630 |
| **Prospective EV I** (PubChem AID 588834 v2.1, U2OS FluxOR) | 3,457 | 296 | 3,157 | 10.68:1 | 1,355 |
| **Prospective EV II** (Tox21 qHTS, U2OS thallium flux) | 6,509 | 255 | 6,254 | 24.53:1 | 1,883 |

(source: hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf)

- **Inter-/intra-dataset label agreement**: Duplicate overlap analysis across datasets showed **>90%** classification agreement despite heterogeneous assay platforms (source: hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf).

## Modeling architecture: MBDS, RVS/RVE, and ISE mapping

1. **Multiple Balanced Data Sampling (MBDS)**: Because 96.6% of training compounds are non-inhibitors ($\text{IR} \approx 29$), the majority class was split into **29 non-overlapping subsets**, each paired with all inhibitors to train **29 balanced XGBoost base classifiers** (`booster='gbtree'`, `learning_rate=0.3`, `max_depth=10`, `num_boost_round=101`, `scale_pos_weight=1.0`) (source: hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf).
2. **Two-stage variable selection**:
   - **Recursive Decorrelated Variable Selection (RVS)**: From **4,298** initial 2D descriptors/fingerprints (RDKit MOE/Kappa/Morgan/FeatMorgan/MACCS + alvaDesc families), artificial shuffled decoy columns were appended; descriptors with Decision Tree occurrence ratio $> 1.5\times$ over decoys and pairwise Pearson $|r| \le 0.6$ appearing in all 3 random seeds and $\ge 9/29$ base models yielded **22 descriptors (`Selected Variables I`)** (source: hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf).
   - **Recursive Variable Elimination (RVE)**: Iterative pruning with Friedman and Dunn–Bonferroni tests identified a minimal **8-variable interpretable set** (source: hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf).
3. **Isometric Stratified Ensemble (ISE) map**: A 2D discrete grid combining:
   - **Consensus Level (CL, 0–5)**: Winning-class mean ensemble probability linearly binned across $[0.5, 1.0]$.
   - **Applicability Domain Level (ADL, 0–7)**: Normalized Euclidean distance from each query to its nearest neighbor in the full training set (source: hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf).
   - High-reliability strata selected on the internal test set—`(ADL, CL) = (0, 4), (0, 5), (1, 5)`—are extrapolated to external sets for high-confidence triage (source: hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf).

## External and prospective benchmark results

| Dataset | Model | Vars | Cov (%) | SE | SP | ACC | MCC | F1 |
|---|---|---|---|---|---|---|---|---|
| **ET I** (87,306) | `(RVS+XGB)_a` | 4,298 | 100 | 0.85 | 0.92 | 0.92 | 0.46 | 0.42 |
| **ET I** (87,306) | `(RVS+XGB)_b` | 22 | 100 | 0.83 | 0.90 | 0.90 | 0.41 | 0.36 |
| **ET I** (87,306) | `(RVS+XGB)_c` | 8 | 100 | 0.80 | 0.85 | 0.85 | 0.32 | 0.27 |
| **ET I** (87,306) | **`(RVS+XGB)_b + ISE`** | **22** | **64** | **0.88** | **0.98** | **0.98** | **0.72** | **0.71** |
| **EV I** (3,457) | `(RVS+XGB)_b` | 22 | 100 | 0.74 | 0.94 | 0.93 | 0.60 | 0.63 |
| **EV I** (3,457) | **`(RVS+XGB)_b + ISE`** | **22** | **69** | **0.82** | **0.98** | **0.97** | **0.80** | **0.81** |
| **EV II** (6,509) | `(RVS+XGB)_b` | 22 | 100 | 0.77 | 0.94 | 0.94 | 0.50 | 0.49 |
| **EV II** (6,509) | **`(RVS+XGB)_b + ISE`** | **22** | **71** | **0.97** | **0.97** | **0.97** | **0.67** | **0.67** |

(source: hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf)

- On **balanced** ET I subsets (5,976 molecules), the 22-variable ensemble reached **MCC = 0.74** and **Cohen's Kappa = 0.74**, illustrating how severe class imbalance depresses raw MCC (0.41) despite high SE (0.83) and SP (0.90) (source: hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf).
- Compared to Ogura et al. SVM (**SE = 0.67, SP = 0.99**) and Feng et al. NLP (**SE = 0.51, SP = 0.99**), MBDS XGBoost substantially reduces false negatives (SE = 0.83), which is critical in early safety screening; models trained on small ChEMBL-biased balanced sets (DeepHIT, Delre et al.) generalize poorly to imbalanced HTS distributions (source: hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf).

## Mechanistic interpretation of the 8 core descriptors

| Rank | Descriptor | Source | Median (Inhibitor vs. Non-Inhibitor) | Mechanistic Role |
|---|---|---|---|---|
| 1 | `peoe_VSA8` | RDKit | 30.714 vs. 17.92 | Partial-charge-localized vdW surface area; electrostatics for pore binding |
| 2 | `ESOL` | alvaDesc | −4.672 vs. −3.829 | Lower aqueous solubility (higher lipophilicity) favors hERG blockade |
| 3 | `SdssC` | alvaDesc | 0 vs. −0.217 | E-state sum of `=C<` $sp^2$ carbons; peripheral accessibility for Tyr652 interactions |
| 4 | `MaxssO` | alvaDesc | 4.880 vs. 4.780 | Maximum E-state of `-O-` ether/ester oxygens |
| 5 | `nRNR2` | alvaDesc | 1 vs. 0 | Aliphatic tertiary amines; protonated N forms H-bond with **Thr623** carbonyl |
| 6 | `MATS1i` | alvaDesc | −0.139 vs. −0.108 | Lag-1 Moran autocorrelation weighted by ionization potential; adjacent N/O lowers hERG risk |
| 7 | `nRNHR` | alvaDesc | 0 (0–2) vs. 0 (0–4) | Aliphatic secondary amines ($p < 0.001$) |
| 8 | `nRNH2` | alvaDesc | 0 (0–2) vs. 0 (0–5) | Aliphatic primary amines ($p < 0.001$) |

(source: hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf)

## Bio_V2 Implementation Notes
- **Runtime feasibility**: The 29-model MBDS XGBoost + ISE-map pattern can be replicated fully offline in Python (`RDKit`, `xgboost`, `scikit-learn`) if alvaDesc descriptors are substituted with open-source RDKit/Mordred equivalents; the original model is hosted as a web server (`https://www.hypercubane.re/`) with licensed code (source: hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf).
- **Scientific guardrails**: (1) Because 2D-only descriptors strip stereochemistry, stereoisomeric differences in hERG potency are ignored. (2) Always evaluate hERG classifiers on **imbalanced** test sets using MCC, F1, and SE/SP rather than ACC/AUROC alone, and expose both ensemble probability (CL) and nearest-neighbor distance (ADL) to flag out-of-domain queries (source: hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf).

## Related pages
- [[herg-cardiotoxicity]]
- [[vittorio-herg-ensemble-profiling]]
- [[applicability-domain-and-splitting]]
- [[chemical-structure-curation-rdkit]]
- [[qsar-modeling-and-oecd-principles]]
