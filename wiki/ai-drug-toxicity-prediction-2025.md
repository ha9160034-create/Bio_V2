# Zhang et al. (2025) — Artificial Intelligence-Driven Drug Toxicity Prediction: Advances, Challenges, and Future Directions

**Summary**: A 2025 review cataloging major public toxicology databases (TOXRIC, ICE, DSSTox, OCHEM, Tox21, CompTox, ToxRefDB, SIDER, LiverTox, FAERS), molecular representations, ML/DL models across acute, organ-specific, mutagenic, carcinogenic, and ocular endpoints, and persistent challenges in data quality, multi-omics integration, and explainability.
**Category**: Toxicity-OffTarget
**Sources**: toxics-13-00525.pdf
**Last updated**: 2026-12-11

---

## Scope and toxicological data ecosystem

Safety factors (toxicity and adverse drug reactions) account for approximately **30%** of drug development failures beyond efficacy, and cardiac safety alone accounts for ~**30%** of clinical/post-market terminations or restrictions (exceeding $10 billion in annual economic loss) (source: toxics-13-00525.pdf).

### Key public toxicity databases cataloged

| Database | Scale & Coverage | Primary Use |
|---|---|---|
| **TOXRIC** | Multi-endpoint (acute, chronic, carcinogenicity) across humans, animals, aquatic species | Standardized ML toxicity benchmarks |
| **ICE** | Multi-source physicochemical, $\text{LD}_{50}$, $\text{IC}_{50}$, environmental fate | Curated regulatory toxicity modeling |
| **DSSTox / ToxVal** | Large structure-searchable toxicity & standardized reference values | Acute & environmental risk screening |
| **OCHEM** | **4,064,457 records**, 695 attributes, 20,932 references | QSAR & structural alerts (mutagenicity, skin, aquatic) |
| **Tox21** | >10,000 chemicals, >150M data points (NR & stress pathways) | HTP mechanistic pathway screening |
| **EPA CompTox Dashboard** | >1.2 million chemicals | Structure, bioactivity, batch screening |
| **ToxRefDB** | >5,900 guideline in vivo studies for >1,100 chemicals | Quantitative dose-response & negative controls |
| **T3DB** | 3,678 toxins, 2,073 targets, 42,374 toxin–target links | Mechanism & off-target toxin mapping |
| **SIDER** | 1,430 drugs, 5,868 side effects with frequencies | Clinical ADR modeling & neuro/organ safety |
| **LiverTox** | >1,400 drugs, herbs, dietary supplements | Clinical DILI severity & causality |
| **FAERS & EMR** | Post-marketing clinical reports & hospital records | Real-world safety; EMR suffers ~30% missing doses, 41% unrecorded co-meds, 25–60% missing organ biomarkers |

(source: toxics-13-00525.pdf)

## Molecular representations and modeling paradigms

- **Representations**: Circular **Morgan** fingerprints, **MACCS** (166 predefined structural keys), **RDKit** path/topological fingerprints, physicochemical/topological/electronic descriptors, and **molecular graphs** (atoms as nodes, bonds as edges) for GNN/GAT architectures (source: toxics-13-00525.pdf).
- **Algorithms**:
  - **Traditional ML**: Logistic Regression (interpretable linear weights), Random Forest (strong in acute toxicity & DILI), SVM (strong generalization on small-sample organ toxicity), and XGBoost (fast, scalable residual boosting) (source: toxics-13-00525.pdf).
  - **Multi-label & Deep Learning**: Classifier chains outperform binary relevance for multi-endpoint toxicity; integrated multi-organ gene-expression kNN models improved average AUROC from **0.68** (single-pathology) to **0.88** (integrated liver/kidney) (source: toxics-13-00525.pdf).

## Endpoint-specific highlights and metrics

- **Acute toxicity ($\text{LD}_{50}$, within 24 h)**:
  - WHO classifies drugs with $\text{LD}_{50} < 5\,\text{mg/kg}$ as highly toxic (source: toxics-13-00525.pdf).
  - **Lou et al.** combined 1,735 rabbit + 1,679 rat acute toxicity records with isolation-forest outlier screening and SMILES-enumeration augmentation, finding RF outperformed SVM and XGBoost on rat data (source: toxics-13-00525.pdf).
  - **Li et al.** built a 16-meta-model super-learner on **9,843 rat $\text{LD}_{50}$ compounds**, achieving **$R^2 = 0.61$ (5-fold CV, RMSE 0.55)** and **$R^2 = 0.64$ (test set, RMSE 0.64)** (source: toxics-13-00525.pdf).
  - **Cyto-Safe (Feitosa et al.)**: LightGBM + ECFP4 + Near-Miss V3 undersampling (1:5) achieved **83% sensitivity** for cytotoxicity, though limited to 3T3 and HEK293 cell lines (source: toxics-13-00525.pdf).
- **Hepatotoxicity (DILI)**: Xu et al. recursive neural network trained on 475 drugs achieved **86.9% ACC, 82.5% SE, 92.9% SP** on ~200 external drugs; Füzi et al. pathway-descriptor systems biology models outperformed RF/GBT (source: toxics-13-00525.pdf).
- **Nephrotoxicity**: Banerjee et al. LDA-based **c-RASAR** (read-across SAR) achieved test **MCC = 0.431** (train MCC 0.229); Rao et al. combined 360 FDA compounds (129 nephrotoxic / 231 non-nephrotoxic) with 6,064 predicted off-target interactions (59% validated in vitro) and 55 physicochemical descriptors (source: toxics-13-00525.pdf).
- **Cardiotoxicity**: Driven primarily by hERG blockade (QT prolongation), cardiomyopathy, and arrhythmia; highlighted **hERGBoost** (quantitative $\text{IC}_{50}$ gradient boosting) and LLM + docking workflows (source: toxics-13-00525.pdf).
- **Neurotoxicity**: Driven by BBB penetration, neurotransmitter imbalance (dopamine/glutamate), mitochondrial dysfunction, and microglial activation; Zhao et al. MACCS-SVM extracted **18 neurotoxicity structural alerts**; **NeuTox** (PSO-weighted ensemble) reached **ACC = 0.9064**, and **NeuTox 2.0** combined self-supervised GNN transfer learning with fingerprints/descriptors (source: toxics-13-00525.pdf).
- **Other endpoints**: Ames mutagenicity (OCHEM structural alerts + QSAR), carcinogenicity, GHS skin corrosion/irritation, and serious eye damage/irritation (Di et al.: 2,299 and 5,214 compounds achieving test accuracies of **0.972** and **0.959**) (source: toxics-13-00525.pdf).

## Key challenges and future directions

1. **Data scarcity & heterogeneity**: Small sample sizes in clinical/organ toxicity require transfer learning, pretraining, active learning, federated learning, and standardized benchmarks (**TOXRIC, TDC, MoleculeNet**) (source: toxics-13-00525.pdf).
2. **Endpoint-specific feature needs**: Chemical toxicity correlates strongly with structural descriptors, whereas complex organ toxicities (e.g., DILI) require biological/transcriptomic/multi-omics integration (source: toxics-13-00525.pdf).
3. **Explainability gap**: SHAP requires customization for multimodal/sparse biological inputs, and the field lacks standardized quantitative evaluation criteria for XAI explanations in regulatory toxicology (source: toxics-13-00525.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: All core ML/DL algorithms (RF, SVM, XGBoost, LightGBM, GNN) and molecular representations (Morgan/ECFP4, MACCS, RDKit fingerprints/descriptors) run offline in Python; database lookups (TOXRIC, TDC, SIDER, LiverTox) can be cached locally as flat files (source: toxics-13-00525.pdf).
- **Scientific guardrails**: Do not treat animal $\text{LD}_{50}$ or single-cell-line cytotoxicity (e.g., HEK293/3T3) as direct human clinical equivalents; when ingesting clinical EMR/FAERS labels, account for high missingness (30% dose, 41% co-meds) and non-standardized ontologies (source: toxics-13-00525.pdf).

## Related pages
- [[lee-2025-ai-toxicity-prediction]]
- [[acute-toxicity-ld50-ghs-and-protox]]
- [[dili-hepatotoxicity]]
- [[herg-cardiotoxicity]]
- [[mutagenicity-ames-and-toxicophores]]
- [[molecular-ml-benchmarks-tdc-moleculenet]]
