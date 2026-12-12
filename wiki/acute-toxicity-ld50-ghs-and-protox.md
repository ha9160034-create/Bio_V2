# Acute Toxicity, LD50, GHS Classification, and ProTox

**Summary**: Principles of acute oral toxicity ($\text{LD}_{50}$), WHO/GHS hazard classification, benchmark datasets (`LD50_Zhu`, SuperToxic, TOXRIC, ICE, DSSTox), regression/ensemble QSAR models, and the ProTox 3.0 multi-tier toxicity prediction platform.
**Category**: Toxicity-OffTarget
**Sources**: gkae303.pdf; toxics-13-00525.pdf; fchem-13-1632046.pdf
**Last updated**: 2026-12-11

---

## Acute toxicity metrics and hazard classes

**Acute toxicity** describes adverse effects manifesting rapidly after single or short-term exposure, typically within **24 hours**, quantified by the **median lethal dose ($\text{LD}_{50}$)**—the dose (in $\text{mg/kg}$ body weight) causing 50% mortality in a test animal population (source: toxics-13-00525.pdf; gkae303.pdf).

- **Regulatory hazard thresholds**:
  - Under **WHO** criteria, compounds with **$\text{LD}_{50} < 5\,\text{mg/kg}$** are classified as highly toxic and require special safety controls (source: toxics-13-00525.pdf).
  - Under the **Globally Harmonized System (GHS)** / **ProTox** acute oral toxicity scheme, compounds are categorized into **6 toxicity classes** (Classes I–VI, from fatal/highly toxic down to non-toxic; e.g., methandrostenolone at $\text{LD}_{50} = 1,000\,\text{mg/kg}$ falls in **Class 4**) (source: gkae303.pdf). *(Note: exact numerical mg/kg boundaries for Classes II–VI beyond WHO $<5\,\text{mg/kg}$ and Class 4 example $1,000\,\text{mg/kg}$ are not tabulated in the ingested PDFs and should be verified against GHS Rev. 10 if hard-coded.)*
- **Green Toxicology & 3Rs/4Rs**: In silico acute toxicity models directly support EU REACH, ECHA, EPA, and FDA green-toxicology initiatives ("fail early, fail cheaply") to reduce rodent $\text{LD}_{50}$ testing and chemical waste (source: gkae303.pdf).

## Major acute toxicity datasets

| Dataset / Resource | Content & Scale | Primary Modeling Role |
|---|---|---|
| **LD50_Zhu** (Zhu et al., 2009) | **7,385 compounds** with continuous rodent $\text{LD}_{50}$ values | Standard regression benchmark in TDC (source: fchem-13-1632046.pdf) |
| **SuperToxic** | Updated in-house Charité database of toxic compounds & fragments | Core reference library for ProTox 3.0 acute oral toxicity (source: gkae303.pdf) |
| **TOXRIC, ICE, DSSTox/ToxVal, ChemIDplus, eChemPortal, NITE CHRIP** | Multi-species acute/chronic $\text{LD}_{50}$ and guideline study data | Cross-species ML and regulatory risk assessment (source: toxics-13-00525.pdf) |

## Modeling paradigms and ProTox 3.0

- **Similarity + fragment propensity (ProTox acute model)**: Predicts rodent oral $\text{LD}_{50}$ and GHS class by matching query structures against **SuperToxic** via chemical similarity and toxic fragment propensities, reporting the 3 nearest reference analogs alongside physicochemical distributions (source: gkae303.pdf).
- **Regression & super-learner ensembles**:
  - **Li et al. (super-learner)**: Trained 16 meta-models on **9,843 rat $\text{LD}_{50}$ compounds**, achieving **$R^2 = 0.61$ (5-fold CV, RMSE 0.55)** and **$R^2 = 0.64$ (test set, RMSE 0.64)**, outperforming any single base model (source: toxics-13-00525.pdf).
  - **Lou et al. (cross-species rat/rabbit)**: Combined 1,735 rabbit and 1,679 rat records with isolation-forest outlier removal and SMILES-enumeration augmentation; **Random Forest** outperformed SVM and XGBoost on rat acute toxicity (source: toxics-13-00525.pdf).
- **ProTox 3.0 integrated 61-model suite**: Extends acute oral $\text{LD}_{50}$ with **5 organ toxicities** (hepato, neuro, nephro, cardio/hERG, respiratory), **8 toxicological endpoints** (carcinogenicity, mutagenicity, cytotoxicity, immunotoxicity, BBB, ecotoxicity, ClinTox, nutritional), **12 Tox21 AOP pathways**, **14 MIEs**, **6 CYP isoforms** (`1A2, 2C19, 2C9, 2D6, 3A4, 2E1`), and **15 Novartis safety targets**—built primarily with Random Forests + modified MACCS/Morgan fingerprints + 8 imbalance-sampling strategies (external AUROCs 0.85–0.99) (source: gkae303.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: An offline acute $\text{LD}_{50}$ regressor can be trained directly in Python (`RDKit` Morgan/MACCS + `scikit-learn` RF / `XGBoost` super-learner) on TDC `LD50_Zhu` (7,385 compounds) and mapped to GHS classes, while **ProTox 3.0** (`https://tox.charite.de`, `protox3_api.py`) can serve as an optional external API for expanded 61-endpoint profiling (source: gkae303.pdf; fchem-13-1632046.pdf).
- **Scientific guardrails**: (1) Rodent oral $\text{LD}_{50}$ exhibits substantial experimental noise and **cross-species extrapolation uncertainty** to humans—typical test $R^2$ saturates around 0.60–0.65 (RMSE ~0.55–0.64 log units) (source: toxics-13-00525.pdf). (2) Always pair predicted $\text{LD}_{50}$ with nearest-neighbor similarity (top-3 analogs) so out-of-domain molecules are flagged rather than assigned overconfident GHS classes (source: gkae303.pdf).

## Related pages
- [[banerjee-2024-protox-3]]
- [[ai-drug-toxicity-prediction-2025]]
- [[lee-2025-ai-toxicity-prediction]]
- [[admet-prediction-platforms]]
- [[molecular-ml-benchmarks-tdc-moleculenet]]
- [[adverse-outcome-pathways-aop]]
