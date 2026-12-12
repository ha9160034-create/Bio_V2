# Wu et al. (2018) — MoleculeNet: A Benchmark for Molecular Machine Learning

**Summary**: Introduces MoleculeNet inside the open-source DeepChem package—curating 17 benchmark datasets (>700,000 compounds, >800 tasks) across quantum mechanics, physical chemistry, biophysics, and physiology with standardized 80/10/10 splits (random, scaffold, stratified, time), featurizations (ECFP4, Coulomb Matrix, Grid, Symmetry Function, Graph/Weave), and evaluation of conventional vs. graph-based ML models.
**Category**: QSAR-ADMET
**Sources**: MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf
**Last updated**: 2026-12-11

---

## Dataset Suite (17 Datasets, >700,000 Compounds)

MoleculeNet organizes 17 public benchmarks (80/10/10 train/validation/test splits; `deepchem.molnet.run_benchmark`) into four scientific levels (source: MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf):

| Category | Dataset | Tasks & Type | Compounds | Rec. Split | Rec. Metric | Best Conventional vs. Graph Model |
|---|---|---|---|---|---|---|
| **Quantum Mechanics** | QM7 | 1 Reg | 7,165 | Stratified | MAE | KRR (CM): 10.22 vs. **DTNN: 8.75** |
| | QM7b | 14 Reg | 7,211 | Random | MAE | **KRR (CM): 1.05** vs. DTNN: 1.77 (DTNN wins 12/14 tasks) |
| | QM8 | 12 Reg | 21,786 | Random | MAE | Multitask: 0.0150 vs. **MPNN: 0.0143** |
| | QM9 | 12 Reg | 133,885 | Random | MAE | Multitask (CM): 4.35 vs. **DTNN: 2.35** |
| **Physical Chemistry** | ESOL | 1 Reg | 1,128 | Random | RMSE | XGBoost: 0.99 vs. **MPNN: 0.58** |
| | FreeSolv | 1 Reg | 643 | Random | RMSE | XGBoost: 1.74 vs. **MPNN: 1.15** |
| | Lipophilicity | 1 Reg | 4,200 | Random | RMSE | XGBoost: 0.799 vs. **GC: 0.655** |
| **Biophysics** | PCBA | 128 Cls | 439,863 | Random | PRC-AUC | Logreg: 0.129 vs. **GC: 0.136** |
| | MUV | 17 Cls | 93,127 | Random | PRC-AUC | **Multitask: 0.184** vs. Weave: 0.109 |
| | HIV | 1 Cls | 41,913 | Scaffold | ROC-AUC | **KernelSVM: 0.792** vs. GC: 0.763 |
| | PDBbind (full) | 1 Reg | 11,908 | Time | RMSE | **RF (Grid): 1.25** vs. GC: 1.44 |
| | BACE | 1 Cls | 1,522 | Scaffold | ROC-AUC | **RF: 0.867** vs. Weave: 0.806 |
| **Physiology** | BBBP | 1 Cls | 2,053 | Scaffold | ROC-AUC | **KernelSVM: 0.729** vs. GC: 0.690 |
| | Tox21 | 12 Cls | 8,014 | Random | ROC-AUC | KernelSVM: 0.822 vs. **GC: 0.829** |
| | ToxCast | 617 Cls | 8,615 | Random | ROC-AUC | Multitask: 0.702 vs. **Weave: 0.742** |
| | SIDER | 27 Cls | 1,427 | Random | ROC-AUC | **RF: 0.684** vs. GC: 0.638 |
| | ClinTox | 2 Cls | 1,491 | Random | ROC-AUC | Bypass: 0.827 vs. **Weave: 0.832** |

## Splitting, Metrics, and Featurization Standards

- **Splitting strategies**: Random, **Bemis–Murcko Scaffold Split** (RDKit 2D frameworks; recommended for HIV, BACE, BBBP), **Stratified Split** (sorted continuous label sampling for QM7), and **Time Split** (for PDBbind since 1982) (source: MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf).
- **Class-imbalance metric rule**: **PRC-AUC** is recommended whenever the positive rate is **$< 2\%$** (PCBA: 1.40%; MUV: 0.20%), because false positives dominate precision far more strongly than FPR under extreme imbalance; **ROC-AUC** is used otherwise (source: MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf).
- **6 Featurizations**: RDKit **ECFP4**, **Coulomb Matrix** (3D nuclear charges + inverse distances), **Grid Featurizer** (protein–ligand salt bridges, H-bonds, intra-ligand/protein circular FPs, SPLIF), **Behler–Parrinello Symmetry Functions**, **Graph Convolutions**, and **Weave** (atom + all-pairs features) (source: MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf).

## Key Empirical Findings and Caveats

1. **Learnable graph representations win overall (11/17 datasets)**, particularly on physical chemistry (MPNN reaches ab initio accuracy on ESOL [RMSE 0.58] and FreeSolv [1.15 kcal/mol vs. ~1.5 kcal/mol MD free-energy baseline], needing only ~200 FreeSolv training samples to match MD), multi-task toxicity (GC/Weave match multitask MLP on Tox21 using only 30% vs. 90% of training data), and 3D quantum mechanics (DTNN/MPNN win 28/39 QM tasks) (source: MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf).
2. **Conventional models beat GNNs under data scarcity, scaffold splits, and extreme imbalance**: On small single-task or scaffold-split datasets ($<3,000$ compounds: BACE, BBBP, SIDER, HIV) and heavily imbalanced MUV (0.20% positives), **Random Forest, KernelSVM, and Multitask ECFP4 models outperformed Graph Convolutions and Weave** (source: MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf).
3. **Physics-aware featurization dominates 3D tasks**: Incorporating 3D distance/charge features (Coulomb Matrix, DTNN, Grid Featurizer on PDBbind) matters more than the choice of downstream ML algorithm; all PDBbind models still exhibited heavy overfitting (source: MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf).
4. **Multitask regularization**: Multitask and Bypass Multitask networks reduced train–test overfitting gaps compared to singletask models, though combining uncorrelated tasks gave limited gain (source: MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Fully offline in Python via `deepchem` (`deepchem.molnet`) and `rdkit` / `scikit-learn` / `xgboost` (source: MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf).
- **Scientific guardrails**:
  - **Enforce PRC-AUC for imbalanced tasks ($<2\%$ positives)** instead of ROC-AUC alone (source: MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf).
  - **Do not default to GNNs on small ($<3,000$) single-task ADMET datasets**: MoleculeNet itself shows ECFP4 + RF/KernelSVM/XGBoost remain stronger baselines on small scaffold-split tasks (BACE, BBBP, SIDER) (source: MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf).
  - Note that MoleculeNet originally recommended **Random Split** for ESOL, FreeSolv, Lipophilicity, Tox21, ToxCast, SIDER, and ClinTox—modern practice ([[huang-2021-therapeutics-data-commons]], [[scaffold-splits-admet-failures-2026]]) upgrades these to **Scaffold** and **Structural-Frontier** splits (source: MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf; 2102.09548v2.pdf; 2607.10729v1.pdf).

## Related pages
- [[molecular-ml-benchmarks-tdc-moleculenet]]
- [[huang-2021-therapeutics-data-commons]]
- [[remod-mol-reliability-multimodal]]
- [[applicability-domain-and-splitting]]
- [[benchmarking-datasets]]
