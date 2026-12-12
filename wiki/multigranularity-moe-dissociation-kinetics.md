# MGCA: Multigranularity Cross-Attention Mixture-of-Experts for Dissociation Kinetics

**Summary**: MGCA is a fast, structure-light deep learning framework that predicts protein–ligand dissociation rate constants ($\text{p}K_{\text{off}}$) by fusing multidepth frozen ESM2 protein views and multiradius Morgan fingerprints via gated experts, low-rank bidirectional cross-attention, and protein-anchored positive residual updates.
**Category**: MD
**Sources**: Multigranularity_cross-attention_mixture-of-expert.pdf
**Last updated**: 2026-12-11

---

## Motivation and Kinetics Context

Static binding affinity metrics ($K_d$, $\text{IC}_{50}$) fail to capture the nonequilibrium in vivo dynamics of target occupancy, whereas the dissociation rate constant $K_{\text{off}}$ directly governs drug–target residence time ($\tau = 1/K_{\text{off}}$) and can drive clinical selectivity even among inhibitors with identical $\text{IC}_{50}$ (source: Multigranularity_cross-attention_mixture-of-expert.pdf). While enhanced-sampling MD methods (metadynamics, $\tau$-RAMD) provide mechanistic pathways, their computational cost restricts them to lead optimization rather than high-throughput screening, motivating sequence-and-topology ML kinetics predictors targeting $\text{p}K_{\text{off}} = -\log_{10}(K_{\text{off}} / [\text{s}^{-1}])$ (higher $\text{p}K_{\text{off}}$ means slower dissociation) (source: Multigranularity_cross-attention_mixture-of-expert.pdf).

---

## Architecture and Training Design

MGCA (*Bioinformatics*, 2026, 42(12), btag843; Cao et al.) contains **13.39 million trainable parameters** excluding frozen ESM2 (source: Multigranularity_cross-attention_mixture-of-expert.pdf).

### Multigranularity Feature Representations
- **Protein views (ESM2 multidepth windows)**: Sequences are tokenized with padding/truncation to at most 1024 tokens and passed through frozen ESM2; non-padding token vectors are mask-mean pooled into 2560-dimensional embeddings (source: Multigranularity_cross-attention_mixture-of-expert.pdf). Four local depth windows anchored at the bottom, one-third, two-thirds, and top of the ESM2 stack average $k$ adjacent layers (with $k$ selected by validation) to form $P \in \mathbb{R}^{B \times 4 \times 2560}$ without requiring 3D protein structures or binding-pocket annotations (source: Multigranularity_cross-attention_mixture-of-expert.pdf).
- **Ligand views (multiradius Morgan fingerprints)**: Four 2048-bit circular Morgan fingerprints at radii $r \in \{0, 1, 2, 3\}$ are stacked into $L \in \mathbb{R}^{B \times 4 \times 2048}$, preserving atomic through third-order neighborhood scales as distinct experts (source: Multigranularity_cross-attention_mixture-of-expert.pdf).
- **View-specific encoders**: Each of the four protein and four ligand views is projected into a shared hidden dimension $d_h = 512$ to form expert tensors $E_p, E_l \in \mathbb{R}^{B \times 4 \times 512}$ (source: Multigranularity_cross-attention_mixture-of-expert.pdf).

### Gated Expert Fusion and Low-Rank Bidirectional Cross-Attention
- **Modality-wise gating**: A sample-dependent two-layer MLP $g_b: \mathbb{R}^{4d_h} \to \mathbb{R}^4$ with softmax computes expert weights $\omega_b$ and global summaries $h_b^{\text{gate}} = \sum_{i=1}^4 \omega_{b,i} E_{b,i}$ for $b \in \{p, l\}$ (source: Multigranularity_cross-attention_mixture-of-expert.pdf).
- **Low-rank expert-level cross-attention**: Each expert is projected from $d_h = 512$ to $r_j = 128$, yielding $4 \times 4$ bidirectional attention matrices ($A_{p \to l}$ and $A_{l \to p}$) directly coupling ESM2 depth windows with Morgan fingerprint radii rather than individual residues or atoms (source: Multigranularity_cross-attention_mixture-of-expert.pdf). Mean-pooled contexts $\bar{c}_p, \bar{c}_l$ are combined via $u_j = [\bar{c}_p, \bar{c}_l, \bar{c}_p \odot \bar{c}_l, |\bar{c}_p - \bar{c}_l|]$ and mapped by a joint MLP to a hidden-space correction $\Delta_j \in \mathbb{R}^{B \times d_h}$ (source: Multigranularity_cross-attention_mixture-of-expert.pdf).

### Protein-Anchored Positive Sequential Residual Fusion
MGCA uses an asymmetric fusion design anchored on the normalized protein representation $a_p$, sequentially refined by ligand ($\Delta_d$) and joint ($\Delta_j$) residuals scaled by uncapped positive learned coefficients $\alpha_d = \text{softplus}(s_d)$ and $\alpha_j = \text{softplus}(s_j)$ through a shared RMSNorm $\mathcal{N}_f$ and single shared prediction head $g_\theta$ (source: Multigranularity_cross-attention_mixture-of-expert.pdf):
- $h_p = \mathcal{N}_f(a_p)$, $h_d = \mathcal{N}_f(a_p + \alpha_d \Delta_d)$, $h_j = \mathcal{N}_f(a_p + \alpha_d \Delta_d + m_j \alpha_j \Delta_j)$ (where $m_j$ is a training-time joint-branch dropout mask, $m_j = 1$ at inference; final output $\hat{y} = g_\theta(h_j)$) (source: Multigranularity_cross-attention_mixture-of-expert.pdf).
- **Training objective**: $\mathcal{L} = \mathcal{L}_{\text{MSE}} + \lambda_p \mathbb{E}[e_p] + \lambda_d U_d + \lambda_j U_j$, combining final MSE, protein-anchor squared error $e_p$, and sequential utility losses ($U_d, U_j$) encouraging each added residual to reduce sample-wise error relative to the preceding state, optimized in a single continuous AdamW run (source: Multigranularity_cross-attention_mixture-of-expert.pdf).

---

## Benchmark Datasets, Protocols, and Results

MGCA is evaluated on two dissociation-kinetics benchmarks using 70/10/20 splits across three protocols: **Warm-start** (5 random partitions), **Drug cold-start** (5 partitions grouped by RDKit canonical isomeric SMILES; no identical compound overlap, though not strictly scaffold-disjoint), and **Protein cold-start** (MMseqs2 clustering at 30% sequence identity and 80% bidirectional alignment coverage, evaluated across 5 random seeds 42–442 on one fixed target split) (source: Multigranularity_cross-attention_mixture-of-expert.pdf):
- **Zhao dataset**: 2,773 protein–ligand records (protein cold-start: 1,909 train / 376 val / 488 test) (source: Multigranularity_cross-attention_mixture-of-expert.pdf).
- **KinetX dataset**: 5,624 public records, yielding 5,446 processable pairs (protein cold-start: 3,750 train / 738 val / 958 test) (source: Multigranularity_cross-attention_mixture-of-expert.pdf).

### Predictive Performance Summary (5-Run Mean ± SD)
| Dataset & Protocol | Model | MSE ($\downarrow$) | $R^2$ ($\uparrow$) | Pearson ($\uparrow$) | Spearman ($\uparrow$) |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **Zhao — Warm** | BiCoA-Net | $0.2907 \pm 0.0367$ | $0.6924 \pm 0.0422$ | $0.8334 \pm 0.0244$ | **$0.8144 \pm 0.0211$** |
| **Zhao — Warm** | **MGCA** | **$0.2767 \pm 0.0294$** | **$0.7075 \pm 0.0311$** | **$0.8437 \pm 0.0172$** | $0.8135 \pm 0.0206$ |
| **Zhao — Drug-cold** | GraphDTA | **$0.3767 \pm 0.0688$** | **$0.5998 \pm 0.0822$** | **$0.7854 \pm 0.0404$** | **$0.7439 \pm 0.0514$** |
| **Zhao — Drug-cold** | **MGCA** | $0.3883 \pm 0.0493$ | $0.5898 \pm 0.0390$ | $0.7762 \pm 0.0248$ | $0.7225 \pm 0.0320$ |
| **Zhao — Protein-cold** | AttentionDTA | $1.5881 \pm 0.0996$ | $-0.3539 \pm 0.0849$ | $-0.0825 \pm 0.0889$ | $-0.0587 \pm 0.1147$ |
| **Zhao — Protein-cold** | BiCoA-Net | $1.8973 \pm 0.3004$ | $-0.6175 \pm 0.2561$ | **$0.4047 \pm 0.1511$** | **$0.4431 \pm 0.1203$** |
| **Zhao — Protein-cold** | **MGCA** | **$1.0900 \pm 0.0597$** | **$0.0707 \pm 0.0509$** | $0.3965 \pm 0.0369$ | $0.3905 \pm 0.0375$ |
| **KinetX — Warm** | BiCoA-Net | $0.4320 \pm 0.0456$ | $0.6965 \pm 0.0254$ | $0.8353 \pm 0.0150$ | $0.8309 \pm 0.0137$ |
| **KinetX — Warm** | **MGCA** | **$0.3835 \pm 0.0568$** | **$0.7313 \pm 0.0285$** | **$0.8559 \pm 0.0169$** | **$0.8400 \pm 0.0114$** |
| **KinetX — Drug-cold** | GraphDTA | **$0.5133 \pm 0.0293$** | **$0.6420 \pm 0.0213$** | **$0.8032 \pm 0.0142$** | $0.7748 \pm 0.0169$ |
| **KinetX — Drug-cold** | **MGCA** | $0.5219 \pm 0.0253$ | $0.6361 \pm 0.0152$ | $0.7988 \pm 0.0101$ | **$0.7787 \pm 0.0169$** |
| **KinetX — Protein-cold** | BiCoA-Net | $1.0412 \pm 0.0685$ | $0.1889 \pm 0.0533$ | $0.4957 \pm 0.0397$ | $0.4358 \pm 0.0422$ |
| **KinetX — Protein-cold** | **MGCA** | **$0.9147 \pm 0.0427$** | **$0.2874 \pm 0.0332$** | **$0.5963 \pm 0.0538$** | **$0.5595 \pm 0.0493$** |

All metrics above are from Tables 1–2 (source: Multigranularity_cross-attention_mixture-of-expert.pdf). Key takeaways:
- **Protein cold-start breakthrough**: MGCA reduces protein cold-start MSE by **42.5%** vs. BiCoA-Net ($1.0900$ vs. $1.8973$, and **31.4%** vs. the best non-MGCA baseline AttentionDTA $1.5881$) on Zhao—where it is the *only* model with a positive mean $R^2$ ($0.0707$)—and by **12.1%** vs. BiCoA-Net ($0.9147$ vs. $1.0412$) on KinetX (source: Multigranularity_cross-attention_mixture-of-expert.pdf).
- **Training speed**: On matched hardware, MoE-Kinetic and BiCoA-Net require $\sim 47\times$ and $\sim 189\times$ MGCA's mean training-loop time on Zhao ($\sim 2.7\times$ and $\sim 28\times$ on KinetX) (source: Multigranularity_cross-attention_mixture-of-expert.pdf).
- **Ablations**: Removing the protein anchor increases Zhao MSE by **9.2%** (warm), **3.8%** (drug-cold), and **32.6%** (protein-cold), confirming the protein anchor as the dominant contributor (source: Multigranularity_cross-attention_mixture-of-expert.pdf).

---

## Interpretability and Retrospective Case Studies

Across 10 external target series (6 K4DD-derived + 4 KinetX held-out) evaluated with a 5-seed refit ensemble on all 2,773 Zhao records, ranking performance was strongly target-dependent: C-index ranged from $0.900 \pm 0.002$ for HSP90$\alpha$ (117/155 compounds exposed in training) to $0.509 \pm 0.092$ for unseen DPP-4, while unseen Factor Xa recovered $4.00 \pm 0.00$ of the top-5 slowest-dissociating compounds (C-index $0.581 \pm 0.062$) (source: Multigranularity_cross-attention_mixture-of-expert.pdf).
- **Occlusion & dual-occlusion analysis**: Occluding 16-residue ESM2 blocks (stride 4) vs. largest-radius Morgan bits showed reproducible protein sensitivity (Factor Xa pairwise-refit Spearman $0.718$, Top-10 Jaccard $0.200$) vs. noisier ligand-bit attribution (Spearman $0.325$, Jaccard $0.092$) (source: Multigranularity_cross-attention_mixture-of-expert.pdf). Dual-occlusion non-additivity ($I = \hat{y}_p + \hat{y}_l - \hat{y}_0 - \hat{y}_{pl}$) was negligible ($|I| < 8.5 \times 10^{-4}$), showing near-additive marginal responses (source: Multigranularity_cross-attention_mixture-of-expert.pdf).
- **3D sequence-to-structure mapping**: Mapping Factor Xa occlusion sensitivity onto an audited AutoDock Vina pose in PDB 1NFU showed positive mean sensitivity on **16 of 17** experimental contact residues (source: Multigranularity_cross-attention_mixture-of-expert.pdf).

---

## Bio_V2 Implementation Notes

- **Runtime feasibility**: Open-source PyTorch code and datasets (`https://github.com/CSUBioGroup/MGCA-koff`, Zenodo DOI `10.5281/zenodo.22932383`) (source: Multigranularity_cross-attention_mixture-of-expert.pdf). Runs offline in Python using `RDKit` (multiradius Morgan fingerprints) and frozen `ESM2` (one-time sequence embedding cache); because it requires no 3D structure or MD trajectory, it can rapidly pre-screen thousands of docked hits for residence-time prioritization before running expensive [[enhanced-sampling]] MD ($\tau$-RAMD or [[metadynamics]]) (source: Multigranularity_cross-attention_mixture-of-expert.pdf).
- **Scientific guardrails**:
  - **Structure-blind limitations**: MGCA uses 2D Morgan topology and 1D ESM2 embeddings; it does not model pocket geometry, explicit hydration, induced fit, stereochemical conformer ensembles, or unbinding transition-state barriers (source: Multigranularity_cross-attention_mixture-of-expert.pdf).
  - **Target-shift uncertainty**: Even as the best protein cold-start model, $R^2$ remains modest ($0.071$ on Zhao, $0.287$ on KinetX) and sequence-unseen C-indices can drop near random ($0.509$ on DPP-4) (source: Multigranularity_cross-attention_mixture-of-expert.pdf). Always report training-set sequence similarity and avoid trusting absolute $\text{p}K_{\text{off}}$ magnitudes on novel target families without MD or SPR confirmation (source: Multigranularity_cross-attention_mixture-of-expert.pdf).
  - **Data & split caveats**: Curated kinetics datasets (2,773 / 5,446 records) sparsely sample chemical/protein space, lack assay-protocol metadata, have warm-start duplicate-pair overlap, and drug-cold splits are canonical-SMILES-disjoint rather than scaffold-disjoint (source: Multigranularity_cross-attention_mixture-of-expert.pdf).
  - **1024-token truncation**: ESM2 inputs are truncated at 1,024 residues; verify that the binding domain is not clipped for large multi-domain receptors (source: Multigranularity_cross-attention_mixture-of-expert.pdf).

## Related pages
- [[binding-kinetics]]
- [[enhanced-sampling]]
- [[metadynamics]]
- [[experimental-binding-assays]]
- [[machine-learning-scoring-functions]]
- [[structure-based-generative-design-and-kinetics-ml]]
