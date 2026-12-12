# hERG Cardiotoxicity Prediction

**Summary**: Biophysical mechanism, regulatory guidelines (ICH S7B / CiPA), public datasets, structural/ligand-based SAR determinants, and state-of-the-art machine learning and docking strategies for predicting hERG (Kv11.1 / `KCNH2`) potassium channel blockade and QT-prolongation risk.
**Category**: Toxicity-OffTarget
**Sources**: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf; hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf; gkae303.pdf; fchem-13-1632046.pdf; toxics-13-00525.pdf; Reducing safety-related drug.pdf
**Last updated**: 2026-12-11

---

## Clinical significance and regulatory mandate

Cardiotoxicity accounts for roughly **30%** of clinical trial terminations and post-marketing withdrawals/restrictions, costing over **$10 billion annually** (source: toxics-13-00525.pdf). The most frequent molecular mechanism is off-target blockade of the human ether-à-go-go-related gene (**hERG**, Kv11.1, `KCNH2`, ChEMBL `CHEMBL240`) voltage-gated potassium channel ($I_{Kr}$), which delays cardiac action potential repolarization, prolongs the ECG **QT interval**, and can trigger fatal **Torsades de Pointes (TdP)** arrhythmias—leading to withdrawals of astemizole, terfenadine, cisapride, brompheniramine, and chlorpromazine (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf; hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf).

- **Regulatory framework**: Under **ICH S7B**, hERG (`KCNH2`) inhibition is the **only mandatory in vitro pharmacological safety assay** required by regulatory authorities prior to first-in-human trials (source: Reducing safety-related drug.pdf; fchem-13-1632046.pdf). The FDA's **Comprehensive In Vitro Pro-Arrhythmia Assay (CiPA)** initiative extends this by integrating in silico models with multi-channel in vitro electrophysiology (including `Nav1.5` and `Cav1.2`) and human stem-cell-derived cardiomyocytes (source: hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf).

## Structural biology and hERG SAR determinants

hERG is a homotetramer of six transmembrane $\alpha$-helices per subunit (S1–S4 voltage sensor; S5–S6 central pore cavity). The cryo-EM structure of K⁺-bound hERG complexed with astemizole (**PDB ID `7CN1`**, 3.70 Å resolution) confirmed mutagenesis-validated pore-binding hotspots: **Tyr652, Phe656, Thr623, Ser624, Val625, Gly648, Ser649, and Phe557** (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf).

- **Classical hERG pharmacophore & medicinal-chemistry mitigation**:
  - **Lipophilicity & aromaticity**: High $\log P$ / low aqueous solubility (`ESOL` median −4.672 vs. −3.829 for non-blockers) and low fraction of $sp^3$ carbons ($Fsp^3$) promote hydrophobic and $\pi\text{–}\pi$ stacking interactions with **Tyr652** and **Phe656** (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf; hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf).
  - **Basic ionizable nitrogen**: Aliphatic tertiary (`nRNR2`) and secondary amines protonated at physiological pH form $\pi$-cation interactions with **Tyr652** and H-bonds with the **Thr623** backbone carbonyl (source: hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf; Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf).
  - **Charge localization & polarity**: High `peoe_VSA8` (30.71 vs. 17.92) and peripheral $sp^2$ E-state (`SdssC`) favor blockade, whereas increasing **TPSA**, introducing **negatively charged carboxylic acids**, increasing **$Fsp^3$**, or placing adjacent electronegative N/O atoms (reflected in `MATS1i`) reliably attenuates hERG affinity (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf; hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf).

## Public benchmark datasets and binary cutoffs

Published classifiers binarize hERG activity across cutoffs ranging from **1 to 40 μM**, with **$\text{IC}_{50} \le 10\,\mu\text{M}$ ($\text{pK} \ge 5.0$)** being the most common early-discovery threshold (source: hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf; Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf).

| Dataset | Scale | Class Balance | Notes |
|---|---|---|---|
| **Sato / Ogura Integrated** (ChEMBL + PubChem + GOSTAR + hERG Central) | **291,219** (203,425 model / 87,306 ET I) | Severe HTS imbalance (**IR ~28.5:1**, 3.4% blockers) | Realistic virtual-screening distribution; >90% inter-dataset agreement (source: hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf) |
| **Vittorio et al. (ChEMBL + GOSTAR)** | **12,789** (6,732 Murcko scaffolds) | Moderately balanced (7,303 blockers / 5,486 non-blockers) | Paired with 320-compound Doddareddy external set (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf) |
| **Karim et al. / CardioTox** | **>13,000** | Balanced/mixed | Standard DL benchmark at $<10\,\mu\text{M}$ cutoff (source: fchem-13-1632046.pdf) |
| **hERG Central / Tox21 qHTS / PubChem AID 588834** | **>300,000** / **6,509** / **3,457** | Highly imbalanced (IR 11:1–25:1) | Quantitative HTS thallium-flux (`FluxOR`) & regression (`hERG_at_1uM`, `10uM`) (source: hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf; fchem-13-1632046.pdf) |

## Modeling strategies: LB, SB, and imbalance-aware ensembles

- **Imbalance-aware LB QSAR (`XGB + ISE map`)**: Training 29 balanced XGBoost models via Multiple Balanced Data Sampling (MBDS) on 22 RVS-selected descriptors achieved **SE = 0.83, SP = 0.90, MCC = 0.41** on the 28.5:1 imbalanced Ogura ET I set (vs. Ogura SVM SE = 0.67). Restricting calls to high-confidence / in-domain ISE strata `(ADL, CL) ∈ {(0,4), (0,5), (1,5)}` raised external performance to **MCC = 0.72, F1 = 0.71, SE = 0.88, SP = 0.98** at 64% coverage, and **MCC = 0.80 / 0.67** on prospective PubChem/Tox21 qHTS sets (source: hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf).
- **Structure-based (SB) & hybrid LB+SB**: While LB models dominate internal 10-fold CV (MCC 0.57 vs. SB average-score consensus 0.47), **combining multi-pose average docking scores (`7CN1`) with LB descriptors** achieved the best external generalization on unseen Doddareddy scaffolds (MCC 0.22, AUC 0.67), and SB models maintained similarity-independent accuracy with wider AD coverage (292/320 vs. 217/320), rescuing atypical binders like neutral cardiac glycosides and hyper-flexible ligands (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf).
- **Deep learning & quantitative regression**: Recent GNN/attention architectures (**hERGAT** AUROC 0.907, **DMFGAM** AUROC 0.894 / MCC 0.630, **AttenhERG** with uncertainty, **ADMETlab 3.0** DMPNN AUROC ~0.94, **ProTox 3.0** external AUROC 0.95) and regression models (**hERGBoost** $R^2 = 0.622$, RMSE 0.595) provide substructure attribution and continuous $\text{pIC}_{50}$ estimates (source: fchem-13-1632046.pdf; gkae303.pdf).
- **Multi-tool consensus**: Majority voting across heterogeneous hERG models (`LiGen AV-LB`, `ADMETlab`, `OCHEM`, `pkCSM`) improved external MCC from 0.22–0.29 to **0.35** with balanced SE (0.71) and SP (0.66) (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Bio_V2's primary Tier-1 hERG screen should run **offline in Python** using an MBDS XGBoost/RF ensemble trained on curated imbalanced hERG data with RDKit descriptors + Morgan fingerprints, outputting both predicted probability/$\text{pIC}_{50}$ and nearest-neighbor AD distance (ISE-map style). Tier-2 SB docking into `7CN1` (averaging across top 5 poses) can be triggered for out-of-domain scaffolds ($T_c < 0.5$).
- **Scientific guardrails**: (1) **Minimize false negatives** in safety screening and report borderline uncertainty around the $10\,\mu\text{M}$ cutoff ($\text{pK} \approx 5.0 \pm 0.5$) (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf; hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf). (2) Do **not** rely on ChEMBL-balanced models alone for imbalanced HTS libraries (source: hERG toxicity prediction in early drug discovery using extreme gradient boosting and isometric stratified ensemble mapping.pdf). (3) Interpret hERG $\text{IC}_{50}$ alongside **predicted free $C_{\max}$ safety margins** ($\ge 30$-fold) and non-hERG cardiac channels (`Nav1.5`, `Cav1.2`, `5-HT2B`) (source: Reducing safety-related drug.pdf).

## Related pages
- [[vittorio-herg-ensemble-profiling]]
- [[falcon-cano-herg-xgboost]]
- [[bowes-2012-safety44-profiling]]
- [[off-target-prediction-sea-and-safety44]]
- [[admet-prediction-platforms]]
- [[applicability-domain-and-splitting]]
