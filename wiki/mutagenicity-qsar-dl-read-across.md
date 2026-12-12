# Varsou et al. (2026) — From QSAR to Deep Learning with Guided-kNN Read-Across for Ames Mutagenicity

**Summary**: Presents a three-arm consensus Ames mutagenicity pipeline (guided-kNN read-across, 2D/3D XGBoost QSAR, and DeepChem GCNN) trained on stereochemically curated TDC Ames data, achieving 82.6% external accuracy (approaching the ~85% inter-laboratory Ames reproducibility ceiling) with dual applicability domains, SHAP/atomic-contribution XAI, and AOP KE 185 mapping via the Enalos Cloud `Pólis` platform.
**Category**: Toxicity-OffTarget
**Sources**: RA-016-D6RA05786A.pdf
**Last updated**: 2026-12-11

---

## Regulatory context and dataset curation

Mutagenicity spans three distinct mechanisms—chromosomal aberrations (clastogenicity), numerical chromosomal changes (aneugenicity), and gene/point mutations (base-pair substitutions and frameshifts)—with the bacterial reverse-mutation **Ames test (OECD TG 471)** serving as the first-tier regulatory screen under REACH (2–3 day assay; inter-laboratory reproducibility ~**85%**) (source: RA-016-D6RA05786A.pdf). Note that the Ames test does not detect clastogenicity or aneugenicity and is increasingly supplemented with in vitro micronucleus or mammalian (`Hprt`/`Tk`) assays (source: RA-016-D6RA05786A.pdf).

- **Source dataset**: TDC Ames mutagenicity dataset (originally Xu et al.) split **70% train / 10% validation / 20% test** using TDC's random split, sanitized and standardized in RDKit (largest organic fragment, canonical SMILES, deduplication) (source: RA-016-D6RA05786A.pdf).
- **Stereochemical curation**: Using RDKit `EnumerateStereoisomers`, compounds with unassigned stereocenters were filtered out for 3D-descriptor models (guided-kNN and XGBoost), while all 2D-connectivity structures were retained for GCNN training (source: RA-016-D6RA05786A.pdf):
  - **Initial set (GCNN)**: **7,255 compounds** (3,951 mutagens / 3,304 non-mutagens; 5,076 train / 726 val / 1,453 test).
  - **Stereochemically curated set (guided-kNN & XGBoost)**: **5,362 compounds** (3,016 mutagens / 2,346 non-mutagens; 3,724 train / 549 val / 1,089 test; 3,723 train / 1,088 test after removing molecules failing 3D conformer generation).
- **3D conformer pipeline & stochasticity check**: Explicit hydrogens $\rightarrow$ **20 conformers** via RDKit **ETKDG(v3)** $\rightarrow$ **UFF** optimization $\rightarrow$ lowest-energy conformer $\rightarrow$ 11 RDKit 3D descriptors. Across 20 random seeds on 13,844 external molecules, consensus predictions varied by only **~0.3%** (source: RA-016-D6RA05786A.pdf).

## Three-arm modeling architecture and dual applicability domain

1. **Guided-kNN Read-Across**:
   - **Neighbor selection**: Count-based **Morgan fingerprints (radius 4, 2048 bits)** + Tanimoto similarity selects the top $k_{\text{opt}} = 9$ neighbors.
   - **Weighted voting**: Inverse Euclidean distance ($1 / (\text{dist}_{i,k} + 10^{-4})$) computed over **50 selected RDKit 2D+3D descriptors** (mutual information $\rightarrow$ 120 $\rightarrow$ z-score $\rightarrow$ ANOVA KBest $\rightarrow$ 50). Outperformed standard descriptor-only kNN implementations (validation MCC **0.602** vs. 0.519–0.546) because local 25-NN alignment between fingerprint and descriptor spaces is strong (Spearman $\rho = 0.60 \pm 0.13$ vs. global 0.40) (source: RA-016-D6RA05786A.pdf).
2. **GCNN (DeepChem + Keras/TensorFlow)**:
   - Featurized with `ConvMolFeaturizer` (Duvenaud graph convolutions); two-phase TPE (`hyperopt`) tuning selected `[64, 64]` GraphConv layers, dense size 128, batch size 32, dropout 0.123, AdamW learning rate 0.006, weight decay $10^{-3}$, ReLU (validation **ROC-AUC = 0.896**) (source: RA-016-D6RA05786A.pdf).
3. **XGBoost QSAR (KNIME + Isalos AutoML)**:
   - **777 Mold2 2D descriptors** + **11 RDKit 3D descriptors** filtered by variance ($\ge 0.2$), uniqueness, and CFS/BestFirst to **26 descriptors**; XGBoost (genetic algorithm tuned, 5-fold CV accuracy 0.795) outperformed J48 (0.723) and kNN (0.716) (source: RA-016-D6RA05786A.pdf).
4. **Majority-vote consensus & Dual AD**:
   - **Fingerprint AD** ($\text{AD}_{\text{fingerprint}}\{N_{\min}=9, S_{\text{cutoff}}=0.123\}$ at 75th percentile of training Tanimoto similarities; **98.8%** test coverage).
   - **Descriptor AD** ($\text{AD}_{\text{descriptors}} = \langle d \rangle + Zs$, $Z=0.5$, threshold **5.421**; **99.4%** test coverage).
   - Combined reliability: **High** (inside both), **Moderate** (inside one), **Low** (outside both). Fallback to GCNN alone if 3D conformer generation fails (source: RA-016-D6RA05786A.pdf).

## Validation performance and external comparisons

### Curated external test set (n = 1,088)

| Model | MCC | Accuracy | Sensitivity | Specificity | Precision |
|---|---|---|---|---|---|
| Guided-kNN ($k=9$) | 0.599 | 0.802 | 0.845 | 0.749 | 0.806 |
| GCNN | 0.610 | 0.807 | 0.824 | 0.786 | 0.826 |
| XGBoost (26 desc.) | 0.607 | 0.805 | 0.817 | 0.791 | 0.828 |
| **Consensus (Majority Vote)** | **0.648** | **0.826** | **0.855** | **0.791** | **0.834** |
| ADMETlab 3.0 (benchmark) | **0.668** | 0.824 | **0.982** | 0.628 | — |

(source: RA-016-D6RA05786A.pdf)

- **Blind external validations**:
  - **Hansen et al. blind set** (2,035 deduplicated compounds): Consensus achieved **MCC = 0.61**, **ACC = 0.81** (source: RA-016-D6RA05786A.pdf).
  - **Vukovic et al. aiQSAR blind set** (2,173 deduplicated compounds): Consensus achieved **MCC = 0.632, ACC = 0.820** vs. aiQSAR **MCC = 0.597, ACC = 0.802** (source: RA-016-D6RA05786A.pdf).
  - **PFAS-free coating substitutes case study**: All 8 non-fluorinated candidate reagents were correctly predicted Ames-negative (confirmed against ECHACHEM and EPA CompTox) (source: RA-016-D6RA05786A.pdf).
- **Sensitivity vs. specificity trade-off**: ADMETlab 3.0 is tuned for aggressive hazard flagging (**SE = 0.982, SP = 0.628**), whereas the Enalos consensus provides a balanced profile (**SE = 0.855, SP = 0.791**) better suited for avoiding false-positive rejection of promising leads (source: RA-016-D6RA05786A.pdf).

## Explainable AI (XAI) and AOP KE 185 mapping

- **Guided-kNN KBest + XGBoost Tree SHAP convergence**:
  - **Aromaticity & planarity**: Aromatic ring counts, low **Plane of Best Fit (PBF)**, and low **SpherocityIndex** strongly drive mutagenicity, matching flat polycyclic aromatic DNA intercalators (acridine, phenanthrene, pyrene, quinoxaline) (source: RA-016-D6RA05786A.pdf).
  - **Nitroaromatic activation & ortho-steric detoxification**: Nitro groups drive mutagenicity via metabolic bioactivation to DNA adducts, while bulky *ortho* substituents twist the nitro group out of plane and abolish mutagenicity (captured by `nitro benzene ring` vs. `non-ortho nitro benzene ring` descriptors) (source: RA-016-D6RA05786A.pdf).
  - **Electronic & topological features**: Burden eigenvalues (`D532`–`D588`), information content (`D279`–`D297`), `SlogP_VSA`, `SMR_VSA`, N–P topological distance (`D367`), and hydroxyl count (`D674`) (source: RA-016-D6RA05786A.pdf).
- **GCNN atomic contribution maps**: Atom-removal probability deltas highlight pro-mutagenic atoms (pink, primarily aromatic rings) vs. anti-mutagenic atoms (green) (source: RA-016-D6RA05786A.pdf).
- **Conceptual AOP network alignment** (leading to **KE 185: Increase, Mutations**): Nitro groups $\rightarrow$ **KE 97** (DNA alkylation/adducts); low PBF/SpherocityIndex $\rightarrow$ **KE 1635** (DNA strand breaks) and **KE 1194** (DNA damage); electronic complexity descriptors $\rightarrow$ **KE 1634** (oxidative stress) and **KE 155** (inadequate DNA repair) (source: RA-016-D6RA05786A.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: The full consensus workflow (RDKit ETKDGv3/UFF + Morgan count fingerprints + scikit-learn guided-kNN + XGBoost + DeepChem/PyTorch GCNN + `shap`) is completely reproducible offline in Python using the FAIR dataset on ChemPharos/Zenodo (`10.5281/zenodo.18937797`); the hosted **Pólis** web service and Swagger API (`enaloscloud.novamechanics.com/insight/polis/`) are free to query, though its source code is proprietary (source: RA-016-D6RA05786A.pdf).
- **Scientific guardrails**: (1) TDC's Ames dataset lacks bacterial strain (`TA98`/`TA100`, etc.) and S9 metabolic-activation metadata, and random splitting (rather than scaffold splitting) was used in this study (source: RA-016-D6RA05786A.pdf). (2) Ames-negative predictions do **not** rule out clastogenicity or aneugenicity; Bio_V2 should explicitly note this scope limit (source: RA-016-D6RA05786A.pdf).

## Related pages
- [[mutagenicity-ames-and-toxicophores]]
- [[adverse-outcome-pathways-aop]]
- [[admet-prediction-platforms]]
- [[molecular-ml-benchmarks-tdc-moleculenet]]
- [[applicability-domain-and-splitting]]
- [[chemical-structure-curation-rdkit]]
