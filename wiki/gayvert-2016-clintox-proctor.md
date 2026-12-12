# Gayvert et al. (2016) — PrOCTOR: Predicting Clinical Trial Toxicity from Drug and Target Properties

**Summary**: Introduces PrOCTOR, a Random Forest classifier integrating 48 chemical, drug-likeness, and target-biology features (GTEx tissue expression, gene-network connectivity, ExAC loss-of-function frequency) to distinguish FDA-approved drugs from compounds that failed clinical trials for toxicity (FTT), establishing the foundational ClinTox paradigm.
**Category**: Toxicity-OffTarget
**Sources**: A data-driven approach to predicting successes and failures of clinical trials.pdf
**Last updated**: 2026-12-11

---

## Motivation and failure of structure-only drug-likeness rules

Gayvert et al. (2016) curated **108 clinical trials** of any phase annotated as `"Terminated"`, `"Suspended"`, or `"Withdrawn"` for toxicity reasons from ClinicalTrials.gov (`AACT`) and compared those failed-for-toxicity (FTT) drugs against **1,013 FDA-approved drugs** from DrugBank 4.0 (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).

- **Classical drug-likeness rules fail to separate clinical safety**:
  - **Lipinski's Rule of 5 (Ro5)**: Passed by **80.6%** of FDA-approved drugs and **73%** of FTT drugs (on the modeling subset: TPR = 0.8030, TNR = 0.27) (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).
  - **Ghose's rule**: Passed by **64.9%** of approved and **54%** of FTT drugs (TPR = 0.6468, TNR = 0.46) (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).
  - **Veber's rule**: Overly conservative—**75.2%** of approved and **92%** of FTT drugs fail (TPR = 0.2465, TNR = 0.92) (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).
  - **QED (Quantitative Estimate of Drug-likeness)**: Unable to significantly distinguish approved vs. FTT drugs ($p = 0.1069$, $D = 0.10703$, Kolmogorov–Smirnov test; **AUROC = 0.581**) (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).

## PrOCTOR architecture and feature engineering

PrOCTOR ("Predicting Odds of Clinical Trial Outcomes using Random-forest") trains an ensemble of **50 bootstrapped decision trees** across **30 balanced sub-sampling replicates** (downsampling FDA-approved drugs to match FTT count) on **784 FDA-approved drugs** and **100 FTT drugs** with known structures and at least one annotated DrugBank target (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).

- **48 total features** (low cross-class correlation, max Pearson $r = 0.1942$ between chemical and target features):
  1. **10 molecular properties**: MW, polar surface area (PSA), H-bond donors/acceptors, formal charge, rotatable bonds, etc. (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).
  2. **4 drug-likeness rule features**: Ro5, Ghose, Veber, and QED compatibility (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).
  3. **34 target-based properties**:
     - **GTEx tissue expression**: Median RPKM across **30 normal tissues** (2,921 RNA-Seq samples; max across multiple targets), compressed via PCA to the **first 3 principal components** (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).
     - **Gene-gene network topology**: Target **degree** and **betweenness** centrality in an aggregated human interaction network (`igraph`) (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).
     - **Genetic intolerance**: Loss-of-function (LoF) deleterious mutation frequency from **ExAC** (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).
- **PrOCTOR score**: $\log_2\!\left(\frac{P(\text{approval})}{P(\text{failure})}\right)$, enabling continuous risk stratification (e.g., predicted toxic `< -1` vs. predicted safe `> +1`) (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).

## Validation performance and clinical correlations

- **10-fold cross-validation** (784 approved vs. 100 FTT):
  - **Full PrOCTOR**: **AUROC = 0.8263**, **ACC = 0.7529**, **TPR (SE) = 0.7544**, **TNR (SP) = 0.7410** (KS separation $D = 0.5343$, $p < 2.2 \times 10^{-16}$; significantly outperforming QED AUROC 0.581, $p < 2.2 \times 10^{-16}$) (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).
  - **Ablations**: Target-based features alone achieved **ACC = 0.7115**; structure-only features (no known targets) achieved **ACC = 0.6708** (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).
  - **Top 4 most important features**: Expression PC1, QED, PSA, and target network connectivity (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).
- **Feature interaction rules**:
  - Drugs with `QED < 0.35` were still 75% approved overall, but adding high testis expression ($\text{FPKM} > 10$) correctly flagged **88.5%** of FTT drugs (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).
  - **84% (38/45)** of high-MW drugs ($\text{MW} > 500$) whose targets have low general tissue expression ($\text{PC1} < -2$) were FDA-approved (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).
- **External generalization**:
  - **EMA-approved** ($p < 2.2 \times 10^{-16}$) and **JP17 Japanese-approved** ($p = 9.84 \times 10^{-14}$) non-FDA drugs scored significantly safer than FTT drugs (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).
  - **3,236 external DrugBank 4.2 drugs**: Predicted toxic drugs (`score < -1`) had significantly higher openFDA serious adverse event frequencies (death, renal failure) and enriched for antineoplastic/immunosuppressive classes (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).
  - **FDA DILI**: 137 most-DILI-concern drugs had **1.5-fold higher odds** of toxic classification than 65 no-DILI-concern drugs ($p = 0.0005$) (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).
  - **SIDER adverse event correlation**: Predicted FTT drugs had significantly higher neutropenia (37.3% vs. 14.3%, $p = 1.78 \times 10^{-7}$); bottom vs. top 10% PrOCTOR scores showed stark differences in neutropenia (54.8% vs. 13.4%) and pleural effusion (47.6% vs. 5.2%), with strong negative Spearman correlations for pleural effusion ($\rho = -0.9792$) and neutropenia ($\rho = -0.9613$) vs. mild dizziness ($\rho = -0.5070$) (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).
- **Illustrative FDA extremes**: Highest PrOCTOR scores (safest): antihistamines phenindamine, carbinoxamine, chlorcyclizine (all pass Ro5 despite low QED 0.242–0.499). Worst PrOCTOR scores (highest risk among approved): **docetaxel** (neutropenia, QED 0.147), **bortezomib** (peripheral neuropathy, passes Ro5, QED 0.476), and **rosiglitazone** (cardiovascular risk, withdrawn in Europe 2010, passes Ro5, QED 0.825) (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).
- **Indication-specific oncology model**: Preliminary cancer-only model ($n = 89$) achieved **ACC = 0.74, AUROC = 0.80** (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Open-source code is available (`https://github.com/kgayvert/PrOCTOR`) and can be reimplemented offline in Python (`RDKit`, `scikit-learn`) paired with static local lookup tables for GTEx tissue expression, gene-network degree/betweenness, and gnomAD/ExAC LoF intolerance (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).
- **Scientific guardrails**: (1) Structure-only ClinTox benchmarks (as used in MoleculeNet/TDC) drop PrOCTOR's target-biology features, which cuts accuracy from 0.7529 to 0.6708; whenever a candidate's primary or predicted off-targets are known in Bio_V2, target-expression and network features should be integrated (source: A data-driven approach to predicting successes and failures of clinical trials.pdf). (2) Clinical toxicity tolerability is **indication-dependent** (e.g., oncology allows much higher toxicity than chronic metabolic disease), so Bio_V2 must output continuous risk scores rather than rigid pass/fail gates (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).

## Related pages
- [[clinical-toxicity-clintox-and-sider]]
- [[kuhn-2016-sider-database]]
- [[dili-hepatotoxicity]]
- [[molecular-ml-benchmarks-tdc-moleculenet]]
- [[off-target-prediction-sea-and-safety44]]
