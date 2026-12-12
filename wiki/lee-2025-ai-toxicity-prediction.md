# Lee et al. (2025) — Recent Advances in AI-Based Toxicity Prediction for Drug Discovery

**Summary**: A 2025 Frontiers in Chemistry review surveying 12 core public toxicity benchmark datasets, 6 multi-endpoint ADMET platforms (ADMETlab 3.0, Deep-PK, ProTox 3.0, Helix-ADMET, FP-ADMET, admetSAR 2.0), endpoint-specific SOTA models across DILI, cardiotoxicity, nephrotoxicity, neurotoxicity, and genotoxicity/carcinogenicity, plus emerging data-efficient AI, XAI, and ICH/FDA regulatory frameworks.
**Category**: Toxicity-OffTarget
**Sources**: fchem-13-1632046.pdf
**Last updated**: 2026-12-11

---

## Core toxicity benchmark datasets

| Dataset | Task | Scale & Scope |
|---|---|---|
| **Tox21SL** | Binary classification | **8,249 compounds** across 12 NR & stress response targets (EPA CompTox) |
| **ToxCast** | Binary classification | **~4,746 chemicals** across hundreds of HTS in vitro assays |
| **ClinTox** | Binary classification | FDA-approved vs. failed-for-toxicity clinical trial drugs (Gayvert et al., 2016) |
| **hERG (Karim)** / **hERG blockers** / **hERG Central** | Binary & Regression | **>13,000** ($10\,\mu\text{M}$ cutoff) / **648** / **>300,000** records (`hERG_at_1uM`, `10uM`, `inhib`) |
| **DILIrank** | Binary classification | **475 compounds** annotated for human DILI risk (animal-to-human DILI concordance averages only ~**55%**) |
| **SIDER** | Multi-label | **>1,400 marketed drugs** with clinical ADR annotations |
| **Skin Reaction** | Binary classification | **404 compounds** for skin sensitization |
| **AMES** (Xu et al., 2012) | Binary classification | **7,255 compounds** (bacterial reverse mutation) |
| **Carcinogens** (Lagunin et al., 2009) | Binary classification | **278 compounds** |
| **LD50_Zhu** | Regression | **7,385 compounds** with acute lethal dose values |

(source: fchem-13-1632046.pdf)

## Multi-endpoint ADMET and toxicity platforms

- **ADMETlab 3.0**: **119 endpoints** via Directed Message-Passing Neural Networks (**DMPNNs**) with uncertainty scores, colored empirical decision states, and structural alerts (hERG AUROC approaching **0.94**) (source: fchem-13-1632046.pdf).
- **Deep-PK**: **73 endpoints** (35 toxicity, 29 ADMET, 9 descriptors) using GNN pipelines with subgraph interpretability (source: fchem-13-1632046.pdf).
- **ProTox 3.0**: **61 toxicity models** integrating AOPs, 14 MIEs, and 15 safety targets (source: fchem-13-1632046.pdf).
- **Helix-ADMET**: Three-stage self-supervised pretraining + multi-task + fine-tuning for novel scaffold extrapolation (source: fchem-13-1632046.pdf).
- **FP-ADMET**: Open-source **>50 endpoints** (DILI, hERG, hemolytic, mitochondrial, cytotoxicity) using Random Forests across 20 fingerprint types (source: fchem-13-1632046.pdf).
- **admetSAR 2.0**: **47 curated endpoints** via RF, SVM, and kNN (source: fchem-13-1632046.pdf).

## Endpoint-specific SOTA benchmarks

### Hepatotoxicity (DILI)
- **InterDILI** (2024): RDKit descriptors + Morgan FP (RF/LGBM/LR/FCNN) with permutation importance & attention — hold-out **AUROC 0.97, AUPRC 0.95, ACC 0.90**; 10-fold CV **AUROC 0.87, ACC 0.78** (source: fchem-13-1632046.pdf).
- **GeoDILI** (2023): 3D geometry-based `GeoGNN + ResNet` with attention-free gradient attribution — **AUROC 0.908, ACC 0.975, F1 0.905, MCC 0.732** (source: fchem-13-1632046.pdf).
- **DILI Predictor** (2024): Two-stage RF combining RDKit/MACCS, predicted PK parameters, and proxy-DILI labels — **AUROC 0.63**, LR+ 1.40 (open web server `dili.serve.scilifelab.se`) (source: fchem-13-1632046.pdf).
- **Rao et al.** (2023): Physicochemical + off-target promiscuity profiles on DILIrank — **AUROC 0.88, SE 0.73, SP 0.90**; **ResNet18DNN** (2022, SMILES images): **AUROC 0.958** (source: fchem-13-1632046.pdf).

### Cardiotoxicity (hERG & ICH S7B)
- Preclinical hERG assessment is mandated under **ICH S7B**; recent boxed warnings (e.g., JAK inhibitors tofacitinib, baricitinib, upadacitinib in 2021) also underscore non-hERG cardiovascular risks (source: fchem-13-1632046.pdf).
- **hERGBoost** (2025, XGBoost + alvaDesc/FP): Quantitative $\text{IC}_{50}$ regression **$R^2 = 0.622$, RMSE 0.595, MAE 0.383**; classification **ACC 0.814, MCC 0.614** (source: fchem-13-1632046.pdf).
- **hERGAT** (2025, GAT+GRU): **AUROC 0.907, AUPRC 0.904**; **DMFGAM** (2023, SGAT+FCNN): **AUROC 0.894, ACC 0.817, MCC 0.630, SE 0.847**; **AttenhERG** (2024, Attentive FP + uncertainty): **AUROC 0.835, MCC 0.543**; **CardioTox net** (2021, meta-ensemble): MCC 0.599 / 0.452 / 0.220 across Test Sets I–III; **DeepHIT** (2020): **ACC 0.773, SE 0.833, MCC 0.476** (source: fchem-13-1632046.pdf).

### Nephrotoxicity (DIN) & Neurotoxicity
- **Nephrotoxicity**: Accounts for ~25% of hospitalized acute kidney injury (AKI); limited data favors traditional ML/ensembles—**Shi et al. (2022)** RF+XGBoost+CNN consensus (`sapredictor.cn`) achieved **AUROC 0.93, MCC 0.72, SE 0.85, SP 0.87** with KRFP structural alerts; **Gong et al. (2022)** achieved AUROC **0.894–0.915** across herbal and chemical medicines (source: fchem-13-1632046.pdf).
- **Neurotoxicity** (OECD TG 418/419/424; neuronopathy, axonopathy, myelinopathy, neurotransmission): **NeuTox 2.0** (2025, DMPNN+MFBERT) achieved AUROC **0.9708** (BBB), **0.9637** (neuronal cytotoxicity), **0.8509** (neural activity interference), and **0.8297** (general neurotoxicity); **Gadaleta et al. (2022)** AOP-MIE QSAR achieved **AUROC 0.91, MCC 0.66** (source: fchem-13-1632046.pdf).

### Genotoxicity & Carcinogenicity
- Carcinogenicity is modeled as **non-threshold** (a single DNA lesion can initiate neoplasia) and governed by **ICH S1B(R1), S2(R1), and M7(R1/R2)**; 2-year rodent bioassays require ~500 animals (source: fchem-13-1632046.pdf).
- **muTOX-AL** (2024, 2D-CNN + active learning): Full set (5,988) **AUROC 0.9093, ACC 0.8476**; active learning reached **95% of full accuracy using only 1,438 samples (~24%)** (source: fchem-13-1632046.pdf).
- **Martínez et al.** (2022, Multitask-FCNN on ISSSTY v1-a across OECD strains **TA98, TA100, TA1535, TA1537, TA102**): **Balanced ACC 0.93, MCC 0.89, SE 0.99, SP 0.86** (source: fchem-13-1632046.pdf).
- **Shinada et al.** (2022, SVM + DFT + structural alerts on Hansen): **AUROC 0.926**; **Fournier et al.** (2023): AUROC **0.9208** (Ames), **0.9191** (chromosomal aberrations), **0.9722** (mammalian gene mutation); **DCAMCP** (2023, capsule network for carcinogenicity): **AUROC 0.793, ACC 0.718** (source: fchem-13-1632046.pdf).

## Emerging AI paradigms and regulatory adoption

- **Data-efficient learning**: Transfer learning (`Helix-ADMET`), multimodal EHR+structure fusion (`M2REMAP`), multi-task strain learning (`MTL_DNN_Ames`), active learning (`muTOX-AL`), and **federated learning** (**MELLODDY** across 10 pharma companies preserving proprietary confidentiality) (source: fchem-13-1632046.pdf).
- **XAI & foundation models**: **SHAP**, **EdgeSHAPer** (graph substructures), attention heatmaps, **counterfactual explanations** (minimal structural edits flipping toxicity), and emerging chemical LLMs (**MoleculeGPT, BioT5, ChemCrow**) (source: fchem-13-1632046.pdf).
- **Regulatory landscape**: **ICH M7(R2)**, **S2(R1)**, **S1B(R1)**, **FDA NCTR AI4TOX**, and **OECD QSAR principles** (defined endpoint, transparent algorithm, AD, validation metrics, mechanistic interpretation)—noting OECD principles predate deep learning and need updating for modern AI (source: fchem-13-1632046.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Open-source GitHub implementations exist for `InterDILI`, `DILI_Predictor`, `GeoDILI`, `hERGAT`, `AttenhERG`, `DMFGAM`, `CardioTox`, `NeuTox-2.0`, `muTOX-AL`, `MTL_DNN_Ames`, and `FP-ADMET`, enabling offline Python deployment; `ADMETlab 3.0`, `ProTox 3.0`, and `hERGBoost` are web-hosted (source: fchem-13-1632046.pdf).
- **Scientific guardrails**: (1) Reported DILI AUROCs vary dramatically (0.63 for strict prospective/scaffold `DILI Predictor` vs. 0.97 for hold-out `InterDILI`) due to split stringency and dataset overlap—always check split type before comparing models (source: fchem-13-1632046.pdf). (2) Because animal-to-human DILI concordance is only ~55%, prioritize human-curated endpoints (`DILIrank`/`DILIst`) and mechanistic AOP signals (source: fchem-13-1632046.pdf).

## Related pages
- [[ai-drug-toxicity-prediction-2025]]
- [[herg-cardiotoxicity]]
- [[dili-hepatotoxicity]]
- [[mutagenicity-ames-and-toxicophores]]
- [[admet-prediction-platforms]]
- [[qsar-modeling-and-oecd-principles]]
