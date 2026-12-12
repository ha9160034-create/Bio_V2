# Clinical Toxicity Prediction: ClinTox, PrOCTOR, and SIDER

**Summary**: Predicting human clinical trial failure and post-marketing adverse drug reactions (ADRs) by integrating chemical structure with target biology (`PrOCTOR`), curated regulatory package-insert side effects (`SIDER 4`), and clinical trial failure benchmarks (`ClinTox`), while contrasting their performance against classical drug-likeness rules.
**Category**: Toxicity-OffTarget
**Sources**: A data-driven approach to predicting successes and failures of clinical trials.pdf; The SIDER database of drugs and side effects.pdf; gkae303.pdf; fchem-13-1632046.pdf; toxics-13-00525.pdf
**Last updated**: 2026-12-11

---

## Why drug-likeness filters fail to predict clinical safety

Classical bioavailability filters (Lipinski Ro5, Ghose, Veber, QED) are widely used in early screening, yet quantitative benchmarking on **1,013 FDA-approved drugs** vs. **108 clinical trials failed for toxicity (FTT)** from ClinicalTrials.gov (`AACT`) proved that structure-only drug-likeness rules cannot separate safe from clinically toxic compounds (source: A data-driven approach to predicting successes and failures of clinical trials.pdf):

| Filter / Model | Sensitivity (TPR, Approved) | Specificity (TNR, FTT) | AUROC | Key Limitation |
|---|---|---|---|---|
| **Lipinski Ro5** | 0.8030 (80.6% pass) | 0.27 (73% FTT also pass) | — | Poorly rejects toxic candidates |
| **Ghose rule** | 0.6468 | 0.46 | — | Weak clinical discrimination |
| **Veber rule** | 0.2465 | 0.92 | — | Overly conservative (rejects 75.2% of FDA drugs) |
| **QED** | — | — | **0.581** | Not significant ($p = 0.1069$, KS test) |
| **PrOCTOR (structure + target)** | **0.7544** | **0.7410** | **0.8263** | ACC 0.7529; requires target annotation for peak accuracy |
| **PrOCTOR (structure-only)** | — | — | — | ACC drops to **0.6708** (target-only ACC = **0.7115**) |

(source: A data-driven approach to predicting successes and failures of clinical trials.pdf)

## ClinTox and the PrOCTOR paradigm

- **PrOCTOR** (Gayvert et al., 2016) introduced the **ClinTox** dataset (FDA-approved vs. FTT clinical trial drugs) and demonstrated that **target biology is orthogonal to chemical structure** (max cross-class Pearson $r = 0.1942$) (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).
- **48-feature multimodal Random Forest**: Combines 10 physicochemical descriptors + 4 drug-likeness rules with **34 target-based properties**: **GTEx** median expression across 30 normal tissues (compressed to 3 PCs), human **gene-gene network degree & betweenness**, and **ExAC** loss-of-function deleterious mutation frequency. Outputs the continuous **PrOCTOR score** = $\log_2(P(\text{approval}) / P(\text{failure}))$ (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).
- **Key biological insights**:
  - Top 4 features: GTEx expression PC1, QED, PSA, and target network connectivity.
  - High-MW compounds ($\text{MW} > 500$) with tissue-restricted targets ($\text{PC1} < -2$) still achieved **84% (38/45)** FDA approval, whereas low-QED (`< 0.35`) drugs hitting highly expressed testis targets ($\text{FPKM} > 10$) were **88.5%** FTT (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).
  - External validation confirmed safer scores for EMA/JP17 approved drugs, **1.5-fold** higher toxic odds for FDA most-DILI-concern drugs, and strong negative Spearman correlations with severe SIDER ADRs: **pleural effusion ($\rho = -0.9792$)** and **neutropenia ($\rho = -0.9613$)** (source: A data-driven approach to predicting successes and failures of clinical trials.pdf).
- **Structure-only ClinTox benchmarks**: When MoleculeNet/TDC/ProTox 3.0 train structure-only models on ClinTox, they omit PrOCTOR's target-biology features; ProTox 3.0's RF + `kMedoids2` ClinTox model achieves external **ACC 79.87%, AUROC 0.87, SE 82.57%, SP 78.50%** (source: gkae303.pdf).

## SIDER 4: Human clinical ADR resource

**SIDER 4** (`http://sideeffects.embl.de`, synchronized with STITCH 4 chemical IDs) captures human clinical phenotypes from FDA Structured Product Labels and national package inserts (source: The SIDER database of drugs and side effects.pdf):
- **Scale**: **1,430 drugs**, **5,880 MedDRA v16.1 ADRs**, and **140,064 drug–ADR pairs** (+41% over SIDER 2), with frequency data for **54,772 pairs (39%)** and placebo comparisons for **10,790 pairs (19% of frequency pairs)** (source: The SIDER database of drugs and side effects.pdf).
- **NLP indication filtering**: Uses UMLS/MedDRA NER + **Stanford Dependencies** syntactic parsing to distinguish indications (4,681 pairs) and pre-existing conditions (2,616 pairs) from true ADRs, achieving only a **1.2%** indication-as-ADR false-positive overlap against `drugs.com` (source: The SIDER database of drugs and side effects.pdf).
- **Real-world clinical data caveats (FAERS & EMR)**: Post-marketing surveillance (FAERS) and hospital EMRs capture much larger patient populations than clinical trials, but suffer from confounding causality biases, **~30% missing doses**, **41% unrecorded concomitant medications**, and **25–60% missing organ toxicity biomarkers** (source: The SIDER database of drugs and side effects.pdf; toxics-13-00525.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Both **PrOCTOR** (`github.com/kgayvert/PrOCTOR`, offline Python + static GTEx/network/gnomAD lookup tables) and **SIDER 4** (flat TSV downloads mapped via PubChem/STITCH IDs) run fully offline in Python (source: A data-driven approach to predicting successes and failures of clinical trials.pdf; The SIDER database of drugs and side effects.pdf).
- **Scientific guardrails**: (1) **Indication context matters**: oncology drugs (e.g., docetaxel, bortezomib) legitimately accept higher clinical toxicity than chronic metabolic/allergy drugs—report continuous PrOCTOR-like odds rather than rigid binary cutoffs (source: A data-driven approach to predicting successes and failures of clinical trials.pdf). (2) Over **two-thirds of clinical trial failures** stem from efficacy, commercial, or strategic reasons rather than toxicity, which clinical-toxicity models do not predict (source: A data-driven approach to predicting successes and failures of clinical trials.pdf). (3) Whenever a query's primary or predicted off-targets are known in Bio_V2, feed target expression and network centrality into clinical-risk scoring rather than relying on structure-only ClinTox alone.

## Related pages
- [[gayvert-2016-clintox-proctor]]
- [[kuhn-2016-sider-database]]
- [[banerjee-2024-protox-3]]
- [[molecular-ml-benchmarks-tdc-moleculenet]]
- [[off-target-prediction-sea-and-safety44]]
- [[dili-hepatotoxicity]]
