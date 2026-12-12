# Huang et al. (2021) — Therapeutics Data Commons (TDC)

**Summary**: Introduces Therapeutics Data Commons (TDC, `https://tdcommons.ai`), a unified Python platform organizing 66 AI-ready datasets (15.9M+ data points, 4.26M compounds) across 22 learning tasks, 5 realistic data splits, 23 evaluation metrics, 17 molecule generation oracles, and 29 leaderboards—showing that expert-curated RDKit 2D descriptors rival GNNs on ADMET scaffold splits and that temporal DTI shifts degrade performance by 33.9–43.6%.
**Category**: QSAR-ADMET
**Sources**: 2102.09548v2.pdf
**Last updated**: 2026-12-11

---

## Tiered Architecture and Platform Scope

TDC organizes therapeutics ML into a three-tier hierarchy (**Problem $\to$ Learning Task $\to$ Dataset**) accessible via a uniform Python API (`pip install PyTDC`) covering **66 datasets** (**15,919,332 data points**, **4,264,939 compounds**, 34,314 genes, 1,994,623 reactions, plus peptides, antibodies, gRNAs, miRNAs) across **22 learning tasks** spanning small molecules (15 tasks), macromolecules (8), and cell/gene therapy (2) (source: 2102.09548v2.pdf):

1. **`single_pred` (9 tasks)**: `ADME` (20 datasets), `Tox` (8 datasets), `HTS` (3), `QM` (3), `Yields` (2), `Paratope`, `Epitope`, `Develop`, `CRISPROutcome` (source: 2102.09548v2.pdf).
2. **`multi_pred` (10 tasks)**: `DTI` (BindingDB $K_d$/$\text{IC}_{50}$/$K_i$, DAVIS, KIBA), `DDI` (DrugBank, TWOSIDES), `PPI` (HuRI), `GDA` (DisGeNET), `DrugRes` (GDSC1/2), `DrugSyn` (DrugComb, OncoPolyPharmacology), `PeptideMHC`, `AntibodyAff`, `MTI`, `Catalyst` (source: 2102.09548v2.pdf).
3. **`generation` (3 tasks)**: `MolGen` (MOSES, ZINC, ChEMBL), `RetroSyn` (USPTO-50K, USPTO), `Reaction` (source: 2102.09548v2.pdf).

### Ecosystem Functions
- **5 realistic dataset splits**: `random`, `scaffold` (Bemis–Murcko frameworks), `cold-start` (unseen drug or unseen target for DTI), `temporal` (patent/publication year), and `combination` (unseen drug combinations) (source: 2102.09548v2.pdf).
- **23 evaluation metrics**: 6 regression (MAE, RMSE, MSE, $R^2$, PCC, Spearman), 8 binary classification (AUROC, AUPRC, F1, Accuracy, etc.), 3 multi-class (Macro-F1, Micro-F1), 6 generative metrics (source: 2102.09548v2.pdf).
- **17 molecule generation oracles** (e.g., QED, SA, LogP, JNK3, GSK3$\beta$, DRD2, Docking, ASKCOS) and **11 data processing helpers** (format conversion, binarization, balancing, filters, unit conversion) (source: 2102.09548v2.pdf).

## The 22-Dataset ADMET Benchmark Group Leaderboard

TDC's `ADMET_Group` evaluates 22 core ADMET datasets under **70/10/20 Bemis–Murcko scaffold splits** across 5 random train/val shuffles (metrics: AUROC for balanced binary, AUPRC for imbalanced binary, MAE for regression, Spearman $\rho$ for trend-focused PK endpoints like VDss, Half-Life, and Clearance) (source: 2102.09548v2.pdf):

| Dataset (Size) | Metric | Morgan (1024b) | RDKit2D (200d) | SMILES CNN | GCN | AttentiveFP | AttrMasking | ContextPred |
|---|---|---|---|---|---|---|---|---|
| **Caco2** (906) | MAE $\downarrow$ | 0.908 | **0.393** | 0.446 | 0.599 | 0.401 | 0.546 | 0.502 |
| **HIA** (578) | AUROC $\uparrow$ | 0.807 | 0.972 | 0.869 | 0.936 | 0.974 | **0.978** | 0.975 |
| **Pgp** (1,212) | AUROC $\uparrow$ | 0.880 | 0.918 | 0.908 | 0.895 | 0.892 | **0.929** | 0.923 |
| **Bioavailability** (640) | AUROC $\uparrow$ | 0.581 | **0.672** | 0.613 | 0.566 | 0.632 | 0.577 | 0.671 |
| **Lipophilicity** (4,200) | MAE $\downarrow$ | 0.701 | 0.574 | 0.743 | 0.541 | 0.572 | 0.547 | **0.535** |
| **AqSolDB** (9,982) | MAE $\downarrow$ | 1.203 | 0.827 | 1.023 | 0.907 | **0.776** | 1.026 | 1.040 |
| **BBB** (1,975) | AUROC $\uparrow$ | 0.823 | 0.889 | 0.781 | 0.842 | 0.855 | 0.892 | **0.897** |
| **PPBR** (1,797) | MAE $\downarrow$ | 12.848 | 9.994 | 11.106 | 10.194 | 9.373 | 10.075 | 9.445 (NeuralFP **9.292**) |
| **VDss** (1,130) | Spearman $\uparrow$ | 0.493 | **0.561** | 0.226 | 0.457 | 0.241 | 0.559 | 0.485 |
| **CYP2D6-I** (13,130) | AUPRC $\uparrow$ | 0.587 | 0.616 | 0.544 | 0.616 | 0.646 | 0.721 | **0.739** |
| **CYP3A4-I** (12,328) | AUPRC $\uparrow$ | 0.827 | 0.829 | 0.821 | 0.840 | 0.851 | 0.902 | **0.904** |
| **CYP2C9-I** (12,092) | AUPRC $\uparrow$ | 0.715 | 0.742 | 0.713 | 0.735 | 0.749 | 0.829 | **0.839** |
| **CYP2D6-S** (664) | AUPRC $\uparrow$ | 0.671 | 0.677 | 0.485 | 0.617 | 0.574 | 0.704 | **0.736** |
| **CYP3A4-S** (667) | AUROC $\uparrow$ | 0.633 | 0.639 | **0.662** | 0.590 | 0.576 | 0.582 | 0.609 |
| **CYP2C9-S** (666) | AUPRC $\uparrow$ | 0.380 | 0.360 | 0.367 | 0.344 | 0.375 | 0.381 | **0.392** |
| **Half-Life** (667) | Spearman $\uparrow$ | **0.329** | 0.184 | 0.038 | 0.239 | 0.085 | 0.151 | 0.129 |
| **CL-Microsome** (1,102) | Spearman $\uparrow$ | 0.492 | **0.586** | 0.252 | 0.532 | 0.365 | 0.585 | 0.578 |
| **CL-Hepatocyte** (1,020) | Spearman $\uparrow$ | 0.272 | 0.382 | 0.235 | 0.366 | 0.289 | 0.413 | **0.439** |
| **hERG** (648) | AUROC $\uparrow$ | 0.736 | **0.841** | 0.754 | 0.738 | 0.825 | 0.778 | 0.756 |
| **AMES** (7,255) | AUROC $\uparrow$ | 0.794 | 0.823 | 0.776 | 0.818 | 0.814 | **0.842** | 0.837 |
| **DILI** (475) | AUROC $\uparrow$ | 0.832 | 0.875 | 0.792 | 0.859 | 0.886 | **0.919** | 0.861 |
| **LD50** (7,385) | MAE $\downarrow$ | **0.649** | 0.678 | 0.675 | **0.649** | 0.678 | 0.685 | 0.669 |

### Key Takeaways Across All 3 TDC Benchmarks
1. **No single molecular representation dominates ADMET**: Pretrained GIN (`ContextPred` = 8 wins, `AttrMasking` = 5 wins; 13/22 combined) excelled on large CYP datasets, yet **expert-curated 200-dim RDKit 2D descriptors won 5/22 endpoints** (Caco-2, Bioavailability, VDss, CL-Microsome, hERG), 1024-bit Morgan won Half-Life and tied LD50, and SMILES CNN beat GNNs by 8.7–14.9% on CYP3A4-Substrate (source: 2102.09548v2.pdf).
2. **Temporal DTI Domain Shift (BindingDB 2013–2018 train $\to$ 2019–2021 test)**: In-distribution DeepDTA PCC reached **0.703** (ERM), but out-of-distribution temporal PCC collapsed by **33.9%–43.6%** across all methods (ERM: 0.427; MMD: 0.433; CORAL: 0.432; IRM: 0.284; GroupDRO: 0.384), showing standard domain-generalization algorithms barely beat ERM (source: 2102.09548v2.pdf).
3. **Low-Resource Docking Generation (DRD3)**: Under $<5,000$ docking oracle calls, SOTA deep RL/generative models failed to beat simple virtual screening; at 5,000 calls, zero-parameter **Graph-GA** ($-14.811$) dominated but suffered severe filter/synthesizability collapse (only 2.3%–52.7% passed quality filters) (source: 2102.09548v2.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: `PyTDC` runs completely offline after initial dataset download (`from tdc.benchmark_group import admet_group`), providing standardized 70/10/20 scaffold splits and evaluators directly in Python (source: 2102.09548v2.pdf).
- **Scientific guardrails**:
  - **Hybrid feature baselines first**: Always benchmark 200-dim RDKit 2D descriptors + 1024-bit Morgan fingerprints (with GBDT/RF/MLP) before deploying complex GNNs—they remain top performers on Caco-2, Bioavailability, VDss, CL-Microsome, hERG, Half-Life, and LD50 (source: 2102.09548v2.pdf).
  - **Monitor temporal & structural-frontier shifts**: TDC's DTI-DG temporal collapse (33.9–43.6%) and Zheng et al.'s (2026) structural-frontier audit on TDC ADMET endpoints confirm that passing standard TDC scaffold splits is necessary but not sufficient for deployment reliability (source: 2102.09548v2.pdf; 2607.10729v1.pdf).

## Related pages
- [[molecular-ml-benchmarks-tdc-moleculenet]]
- [[wu-2018-moleculenet]]
- [[scaffold-splits-admet-failures-2026]]
- [[applicability-domain-and-splitting]]
- [[admet-prediction-platforms]]
