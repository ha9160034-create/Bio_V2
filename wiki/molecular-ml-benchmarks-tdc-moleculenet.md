# Molecular ML Benchmarks: MoleculeNet and Therapeutics Data Commons (TDC)

**Summary**: Synthesizes the two foundational open-source molecular ML benchmark suites—MoleculeNet (DeepChem, 17 datasets) and Therapeutics Data Commons (TDC, 66 datasets, 22 ADMET leaderboards)—contrasting their tasks, split protocols, imbalance metrics, and empirical lessons on descriptors vs. GNNs vs. multimodal distillation (`ReMoD-Mol`).
**Category**: QSAR-ADMET
**Sources**: MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf; 2102.09548v2.pdf; ReMoD-Mol_reliability-aware_multimodal_learning_wi.pdf; 2607.10729v1.pdf
**Last updated**: 2026-12-11

---

## Side-by-Side Comparison: MoleculeNet vs. TDC

| Dimension | **MoleculeNet** (Wu et al., 2018) | **Therapeutics Data Commons (TDC)** (Huang et al., 2021) |
|---|---|---|
| **Python Ecosystem** | `deepchem` (`deepchem.molnet`) | `PyTDC` (`tdc.single_pred`, `tdc.multi_pred`, `tdc.generation`, `BenchmarkGroup`) |
| **Scale & Scope** | **17 datasets**, >700,000 compounds, >800 tasks across 4 levels (QM, Physical Chemistry, Biophysics, Physiology) (source: MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf) | **66 datasets**, 15.9M+ data points, 4.26M compounds across **22 learning tasks** (small molecules, biologics, antibodies, peptides, CRISPR/gene editing) (source: 2102.09548v2.pdf) |
| **Default Split Ratio** | 80/10/10 (Random for ESOL/FreeSolv/Lipo/Tox21/ToxCast/SIDER/ClinTox; Scaffold for HIV/BACE/BBBP; Time for PDBbind; Stratified for QM7) (source: MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf) | **70/10/20 Bemis–Murcko Scaffold** for all 22 `ADMET_Group` datasets; plus **Cold-Start**, **Temporal** (DTI-DG), and **Combination** splits (source: 2102.09548v2.pdf) |
| **Imbalance Metric Rule** | **PRC-AUC** when positive rate **$< 2\%$** (PCBA 1.40%, MUV 0.20%); **ROC-AUC** otherwise (source: MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf) | **AUPRC** for imbalanced binary (e.g., CYP inhibitors/substrates, HTS); **AUROC** for balanced binary; **MAE** or **Spearman $\rho$** (trend-based PK: VDss, Half-Life, Clearance) for regression (source: 2102.09548v2.pdf) |
| **Leaderboards & Oracles** | DeepChem benchmark tables | **29 leaderboards** (22 ADMET, 5 DrugComb, 1 DTI-DG, 1 DRD3 Docking) + **17 molecule generation oracles** (source: 2102.09548v2.pdf) |

## Core Empirical Lessons Across Representations and Architectures

1. **No single representation wins across all ADMET endpoints**:
   - On MoleculeNet, learnable graph models (GC, Weave, MPNN, DTNN) won **11/17 datasets** (especially QM and physical chemistry, matching ab initio FreeSolv MD accuracy with ~200 samples), **but** conventional ECFP4 + RF/KernelSVM beat GNNs on small scaffold-split tasks ($<3,000$ compounds: BACE, BBBP, SIDER, HIV) and extremely imbalanced MUV (source: MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf).
   - On TDC's 22-dataset `ADMET_Group` (scaffold split), pretrained GIN (`ContextPred` 8 wins, `AttrMasking` 5 wins) excelled on large CYP datasets, yet **200-dim RDKit 2D descriptors won 5/22 endpoints** (Caco-2, Bioavailability, VDss, CL-Microsome, hERG), 1024-bit Morgan won Half-Life and tied LD50, and a SMILES CNN beat GNNs by 8.7–14.9% on CYP3A4-Substrate (source: 2102.09548v2.pdf).
2. **Multimodal fusion + descriptor knowledge distillation (`ReMoD-Mol`, 2026)**:
   - Combining hierarchical molecular graphs (atom + BRICS motifs + super-node), frozen LLM SMILES embeddings, and 2D molecular depictions with task-adaptive modality weights and leak-free 5-fold OOF RDKit descriptor/Morgan-FP knowledge distillation achieved **1st on 7/9** and **2nd on 2/9** MoleculeNet scaffold-split benchmarks (e.g., ESOL RMSE 0.723, FreeSolv 1.345, BBBP AUC 0.906, Tox21 0.842, ToxCast 0.709) (source: ReMoD-Mol_reliability-aware_multimodal_learning_wi.pdf).
   - Crucially, **standalone tabular RDKit/Morgan teachers still beat full ReMoD-Mol on 3/9 benchmarks (ESOL, BACE, BBBP)**, proving handcrafted chemical priors remain indispensable (source: ReMoD-Mol_reliability-aware_multimodal_learning_wi.pdf).
3. **Hidden failure modes of MoleculeNet & TDC splits**:
   - On TDC's temporal DTI-DG benchmark (BindingDB 2013–18 $\to$ 2019–21), PCC drops **33.9%–43.6%** out-of-distribution (source: 2102.09548v2.pdf).
   - On 6 TDC ADMET tasks, Zheng et al. (2026) showed that TDC's 70/10/20 scaffold split still hides an **87.0% median primary-error inflation** at sparse physicochemical frontiers (source: 2607.10729v1.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Both `PyTDC` and `deepchem` datasets can be cached locally and benchmarked 100% offline in Python (source: MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf; 2102.09548v2.pdf).
- **Scientific guardrails**:
  - **Use TDC `ADMET_Group` as the primary ADMET validation suite** for `Bio_V2`, supplemented by Zheng et al.'s structural-frontier split on the same tasks (source: 2102.09548v2.pdf; 2607.10729v1.pdf).
  - **Always include an `RDKit2D + Morgan-r2` GBDT/RF baseline** alongside any GNN/Chemprop model—on small ADMET/toxicity datasets ($n < 3,000$), tabular descriptors frequently tie or beat deep graph encoders at a fraction of the compute cost (source: MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf; 2102.09548v2.pdf; ReMoD-Mol_reliability-aware_multimodal_learning_wi.pdf).
  - **Always report AUPRC/PRC-AUC** (not only ROC-AUC) on imbalanced screening/CYP/toxicity benchmarks (positive rate $<2\%$ or minority-class CYP tasks) (source: MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf; 2102.09548v2.pdf).

## Related pages
- [[wu-2018-moleculenet]]
- [[huang-2021-therapeutics-data-commons]]
- [[remod-mol-reliability-multimodal]]
- [[scaffold-splits-admet-failures-2026]]
- [[applicability-domain-and-splitting]]
- [[benchmarking-datasets]]
