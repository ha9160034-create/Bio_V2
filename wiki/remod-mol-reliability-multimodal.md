# Yang et al. (2026) — ReMoD-Mol: Reliability-Aware Multimodal Learning with Descriptor-Guided Knowledge Distillation

**Summary**: Introduces ReMoD-Mol, a multimodal molecular property prediction framework fusing hierarchical molecular graphs (atom + BRICS motif + super-node), frozen DeepSeek-R1-Distill-Qwen-1.5B SMILES embeddings, and frozen 2D molecular image embeddings via task-adaptive modality calibration and leak-free 5-fold out-of-fold RDKit descriptor/Morgan-fingerprint knowledge distillation, ranking 1st on 7/9 and 2nd on 2/9 MoleculeNet scaffold-split benchmarks.
**Category**: QSAR-ADMET
**Sources**: ReMoD-Mol_reliability-aware_multimodal_learning_wi.pdf
**Last updated**: 2026-12-11

---

## Architecture and Three Molecular Views

ReMoD-Mol (`https://github.com/27167199/ReMoD-Mol`) integrates three aligned structural views constructed from input SMILES via RDKit, each processed by a modality-matched encoder into a 1280D fused embedding (source: ReMoD-Mol_reliability-aware_multimodal_learning_wi.pdf):

1. **Hierarchical Molecular Graph View ($z_g \in \mathbb{R}^{256}$, trainable)**: Atom–bond graph augmented with **BRICS-derived motif nodes** and a molecule-level **super node**, encoded by a 3-layer, 4-head edge-aware graph attention network (31D node features, 6D edge features) with super-node readout (source: ReMoD-Mol_reliability-aware_multimodal_learning_wi.pdf).
2. **SMILES Text View ($z_t \in \mathbb{R}^{256}$, frozen backbone + trainable MLP)**: Canonical SMILES (max length 128) encoded by a **frozen `DeepSeek-R1-Distill-Qwen-1.5B`** LLM backbone (1536D token states), masked-mean pooled, and mapped via a trainable `1536 -> 512 -> 256` projection MLP; randomized SMILES provide paired views for sequence-invariance consistency training (source: ReMoD-Mol_reliability-aware_multimodal_learning_wi.pdf).
3. **2D Molecular Image View ($z_i \in \mathbb{R}^{768}$, frozen)**: Fixed-format RDKit RGB depiction ($3 \times 224 \times 224$) passed through a convolutional stem + 12-layer, 4-head Vision Transformer (inherited from IMHF, kept frozen during downstream training) (source: ReMoD-Mol_reliability-aware_multimodal_learning_wi.pdf).

## Task-Adaptive Modality Calibration & Descriptor-Guided Knowledge Distillation (DKD)

- **Task-adaptive modality calibration**: Rather than naive concatenation, ReMoD-Mol learns one benchmark-level set of normalized modality weights $w_m = \text{softmax}(a_m)$ and bounded scaling factors $s_m = \max[\rho, 1 + \gamma(|M| w_m - 1)]$ before concatenating $[s_g z_g, s_t z_t, s_i z_i] \to 1280\text{D} \to 64\text{D} \to \text{output}$ (source: ReMoD-Mol_reliability-aware_multimodal_learning_wi.pdf).
  - Learned weights varied sharply by task: nearly uniform on ESOL (`0.331 / 0.337 / 0.332` for graph/text/image) and FreeSolv (`0.326 / 0.336 / 0.338`), shifting strongly toward the 2D image view on ToxCast (`0.113 / 0.313 / 0.574`, scaling factors `0.60 / 0.96 / 1.43`) (source: ReMoD-Mol_reliability-aware_multimodal_learning_wi.pdf).
- **Leak-free 5-fold Out-of-Fold (OOF) Descriptor-Guided Knowledge Distillation**: Instead of concatenating noisy high-dimensional descriptors at inference, property-specific tabular teachers are fit strictly inside the training partition using 5-fold OOF predictions (zero validation/test leakage) and supervise the multimodal student via confidence-weighted BCE (`|2 q_tilde - 1|`, smoothing $\delta=0.05$) or SmoothL1 loss (source: ReMoD-Mol_reliability-aware_multimodal_learning_wi.pdf):
  - *Regression teachers*: Gradient Boosting on 75 RDKit descriptors (ESOL) and 43 descriptors (FreeSolv); Histogram Gradient Boosting on 32 descriptors (Lipophilicity) (source: ReMoD-Mol_reliability-aware_multimodal_learning_wi.pdf).
  - *Classification teachers*: ExtraTrees–Random Forest ensembles on **1024-bit radius-2 Morgan fingerprints + 13 RDKit descriptors** (BACE, BBBP, HIV, ClinTox, Tox21); masked multitask MLP for ToxCast (617 endpoints) (source: ReMoD-Mol_reliability-aware_multimodal_learning_wi.pdf).
- **Auxiliary regularizers**: Prototype-guided class shaping, weakly perturbed graph-view consistency, randomized SMILES-view consistency, and low-entropy gate regularization (source: ReMoD-Mol_reliability-aware_multimodal_learning_wi.pdf).

## MoleculeNet Scaffold-Split Benchmark Results (3 Seeds, 14 Baselines)

Evaluated on fixed Bemis–Murcko scaffold splits across 9 MoleculeNet benchmarks (regression: RMSE $\downarrow$; classification: ROC-AUC $\uparrow$) against 14 supervised, pretrained (GraphCL, MolCLR, MGSSL, Mole-BERT, MoleMCL, GROVER, HiMol), and multimodal (IMHF, M2UMol, ProtoMol, MMELON, MolCL-SP) baselines (source: ReMoD-Mol_reliability-aware_multimodal_learning_wi.pdf):

| Dataset | Metric | ReMoD-Mol | Best Competing Baseline | Rank |
|---|---|---|---|---|
| **ESOL** | RMSE $\downarrow$ | **0.723 ± 0.003** | M2UMol (0.773 ± 0.025) | **1st** |
| **FreeSolv** | RMSE $\downarrow$ | **1.345 ± 0.012** | MMELON (1.483 ± 0.130) | **1st** |
| **Lipophilicity** | RMSE $\downarrow$ | 0.717 ± 0.010 | MMELON (**0.664 ± 0.013**) | **2nd** |
| **BACE** | ROC-AUC $\uparrow$ | 0.871 ± 0.004 | ProtoMol (**0.913 ± 0.007**) | **2nd** |
| **BBBP** | ROC-AUC $\uparrow$ | **0.906 ± 0.003** | M2UMol (0.903 ± 0.003) | **1st** |
| **HIV** | ROC-AUC $\uparrow$ | **0.862 ± 0.002** | MMELON (0.857 ± 0.008) | **1st** |
| **ClinTox** | ROC-AUC $\uparrow$ | **0.871 ± 0.001** | ProtoMol (0.864 ± 0.013) | **1st** |
| **Tox21** | ROC-AUC $\uparrow$ | **0.842 ± 0.002** | M2UMol (0.839 ± 0.005) | **1st** |
| **ToxCast** | ROC-AUC $\uparrow$ | **0.709 ± 0.004** | M2UMol (0.702 ± 0.002) | **1st** |

- **Key ablation & teacher findings**: Removing the SMILES text view or DKD caused the largest performance drops; DKD outperformed direct descriptor concatenation. Notably, **the standalone tabular descriptor/Morgan-FP teachers outperformed full ReMoD-Mol on 3 of 9 benchmarks (ESOL, BACE, BBBP)** while ReMoD-Mol won on 6/9 (FreeSolv, Lipophilicity, HIV, ClinTox, Tox21, ToxCast) (source: ReMoD-Mol_reliability-aware_multimodal_learning_wi.pdf).
- **Latent geometry**: Improved Lipophilicity pairwise distance Spearman correlation (0.242 vs. 0.095 GraphSAGE / 0.169 IMHF) and HIV class separation (pre-UMAP Davies–Bouldin 2.38 vs. 8.82 / 3.89; silhouette 0.117 vs. 0.020 / 0.045) (source: ReMoD-Mol_reliability-aware_multimodal_learning_wi.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Open-source PyTorch code is available on GitHub, but inference requires GPU memory for a 1.5B frozen LLM (`DeepSeek-R1-Distill-Qwen-1.5B`) + Vision Transformer + GNN. By contrast, its **descriptor/Morgan-FP teacher models** (RDKit 2D descriptors + 1024-bit r2 Morgan FP + Gradient Boosting / ExtraTrees-RF) run on CPU in milliseconds and beat even full ReMoD-Mol on ESOL, BACE, and BBBP (source: ReMoD-Mol_reliability-aware_multimodal_learning_wi.pdf).
- **Scientific guardrails**:
  - **Not molecule-level uncertainty**: The authors explicitly clarify that "reliability-aware" calibration learns **task-level** modality weights shared across all molecules—it does **not** estimate per-molecule predictive uncertainty or Applicability Domain (source: ReMoD-Mol_reliability-aware_multimodal_learning_wi.pdf).
  - **No 3D/protein context**: Operates purely on 2D views (graph/SMILES/image) without 3D conformations, protein binding pockets, or assay metadata (source: ReMoD-Mol_reliability-aware_multimodal_learning_wi.pdf).

## Related pages
- [[molecular-ml-benchmarks-tdc-moleculenet]]
- [[wu-2018-moleculenet]]
- [[applicability-domain-and-splitting]]
- [[scaffold-splits-admet-failures-2026]]
- [[admet-prediction-platforms]]
