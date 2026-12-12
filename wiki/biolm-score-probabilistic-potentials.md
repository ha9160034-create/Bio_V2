# BioLM-Score: Language-Prior Conditioned Probabilistic Geometric Potentials

**Summary**: BioLM-Score extends residue–atom distance-likelihood scoring (GenScore/RTMScore) by fusing frozen ESM-C protein and Chemformer ligand language-model embeddings into a GatedGCN–MDN architecture, yielding endpoint-specific gains in virtual screening and pose discrimination while exposing clear trade-offs in affinity calibration.
**Category**: Docking
**Sources**: BioLM-Score_language-prior_conditioned_probabilist.pdf
**Last updated**: 2026-12-11

---

## Core Architecture and Formulation

BioLM-Score (*Bioinformatics*, 2026, 42(12), btag839; Yang et al.) evaluates the geometric compatibility $s(P, L) \in \mathbb{R}$ of a protein pocket $P$ and ligand pose $L$ using a dual-branch multimodal architecture (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).

### Graph and Sequence Encoding
- **Structural graphs**: The ligand is represented as an undirected covalent atom–bond graph $G_L = (V_L, E_L)$, and the protein pocket as a residue-level undirected graph $G_P = (V_P, E_P)$ with edges connecting residue pairs whose minimum inter-residue atomic distance is $< 10\text{ \AA}$ (source: BioLM-Score_language-prior_conditioned_probabilist.pdf). Both graphs are encoded with a **Gated Graph Convolutional Network (GatedGCN)** backbone using edge gates and residual edge updates (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).
- **Frozen protein language model (ESM-C)**: Encodes the complete prepared protein sequence (multichain structures joined in parser order with `|`, boundary/separator tokens stripped) before retrieving pocket residue embeddings via deterministic residue-key matching (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).
- **Frozen molecular language model (Chemformer)**: Encodes canonical ligand SMILES as full token sequences, selecting atom-bearing token positions aligned one-to-one with RDKit canonical atom order (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).
- **Node-level multimodal fusion**: Both language models remain frozen with embeddings precomputed offline; graph node features $h$ and aligned LM features $u$ are fused by concatenation through an MLP: $z_{\text{cat}} = \text{MLP}([h \parallel u])$ (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).

### Pairwise Distance-Likelihood Head (MDN) and Scoring
For each pocket residue $u$ and ligand atom $v$ with minimum Euclidean distance $d_{uv}$, concatenated representations $z_{uv} = [Z_P[u] \parallel Z_L[v]] \in \mathbb{R}^{2d}$ parameterize a $K$-component 1D Gaussian Mixture Density Network (MDN) (source: BioLM-Score_language-prior_conditioned_probabilist.pdf):
- Mixing weights: $\pi_{uv} = \text{softmax}(W_\pi z_{uv})$ (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).
- Means and standard deviations: $\mu_{uv} = \text{ELU}(W_\mu z_{uv}) + 1$ (strictly positive) and $\sigma_{uv} = \text{ELU}(W_\sigma z_{uv}) + 1.1$ (lower-bounded at $0.1\text{ \AA}$) (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).
- Complex-level score: Unnormalized sum of pairwise MDN density values over local pairs within a $5\text{ \AA}$ cutoff, $S(L, P) = \{(u, v) : d_{uv} \le 5\text{ \AA}\}$, i.e., $s(P, L) = \sum_{(u,v) \in S(L,P)} p(d_{uv} \mid z_{uv})$ (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).

### Training Objectives and Operating Points
The MDN is trained via negative log-likelihood $\mathcal{L}_{\text{MDN}}$ over pairs within $7\text{ \AA}$, combined with auxiliary ligand atom-type and bond-type reconstruction losses ($\mathcal{L}_{\text{geom}} = \mathcal{L}_{\text{MDN}} + \lambda_{\text{atom}}\mathcal{L}_{\text{atom}} + \lambda_{\text{bond}}\mathcal{L}_{\text{bond}}$) and an optional mini-batch Pearson affinity-alignment loss $\mathcal{L}_{\text{aff}} = -\rho_{\text{Pearson}}(\hat{s}, y_{\text{pK}})$ against PDBbind $\text{p}K_d/\text{p}K_i$ labels (source: BioLM-Score_language-prior_conditioned_probabilist.pdf). Three operating-point variants are defined (source: BioLM-Score_language-prior_conditioned_probabilist.pdf):
1. **$\text{BioLM-Score}_{\text{base}}$** ($\mathcal{L}_{\text{geom}}$, $\alpha = 0$): Strongest for native-pose-included docking and reverse screening (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).
2. **$\text{BioLM-Score}_{\text{joint}}$** ($\mathcal{L}_{\text{geom}} + \alpha \mathcal{L}_{\text{aff}}$, primary controlled reference with $\alpha = 1$): Strongest affinity scoring/ranking among BioLM variants (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).
3. **$\text{BioLM-Score}_{\text{ft}}$** (Stage 1 $\mathcal{L}_{\text{geom}} \to$ Stage 2 $\mathcal{L}_{\text{geom}} + \alpha \mathcal{L}_{\text{aff}}$): Strongest for native-pose-excluded docking and forward screening (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).

---

## Benchmark Results

### CASF-2016 (285 Complexes, 57 Targets; 3-Checkpoint Mean ± SD)
| Method | Scoring $R_p$ | Ranking $R_s$ | Dock $\text{SR}_1$ (no native) | Dock $\text{SR}_1$ (with native) | Forward $\text{EF}_{1\%}$ | Forward $\text{SR}_{1\%}$ | Reverse $\text{SR}_{1\%}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| AutoDock Vina | 0.604 | 0.528 | 0.846 | 0.902 | 7.70 | 0.298 | 0.137 |
| $\Delta\text{vinaRF}_{20}$ | 0.739 | 0.635 | 0.849 | 0.891 | 12.36 | 0.456 | – |
| RTMScore (GT backbone) | 0.456 | 0.539 | 0.930 | 0.961 | 25.63 | 0.596 | 0.361 |
| $\text{GenScore}_{\text{joint}}$ (repro.) | $0.834 \pm 0.006$ | $0.726 \pm 0.004$ | $0.891 \pm 0.007$ | $0.906 \pm 0.004$ | $17.44 \pm 1.129$ | $0.550 \pm 0.073$ | $0.150 \pm 0.004$ |
| $\text{BioLM-Score}_{\text{base}}$ | $0.496 \pm 0.007$ | $0.545 \pm 0.025$ | $0.934 \pm 0.003$ | **$0.964 \pm 0.003$** | $25.13 \pm 0.810$ | $0.585 \pm 0.023$ | **$0.372 \pm 0.009$** |
| $\text{BioLM-Score}_{\text{joint}}$ | **$0.841 \pm 0.009$** | **$0.737 \pm 0.006$** | $0.911 \pm 0.009$ | $0.932 \pm 0.005$ | $18.54 \pm 1.698$ | $0.596 \pm 0.063$ | $0.165 \pm 0.046$ |
| $\text{BioLM-Score}_{\text{ft}}$ | $0.809 \pm 0.002$ | $0.681 \pm 0.003$ | **$0.943 \pm 0.005$** | $0.957 \pm 0.002$ | **$29.51 \pm 0.324$** | **$0.772 \pm 0.018$** | $0.275 \pm 0.002$ |
| $\text{GenScore}_{\text{joint}}$ (time-split) | **$0.835 \pm 0.016$** | **$0.722 \pm 0.021$** | $0.890 \pm 0.008$ | $0.913 \pm 0.011$ | $18.41 \pm 1.92$ | $0.567 \pm 0.056$ | $0.160 \pm 0.018$ |
| $\text{BioLM-Score}_{\text{joint}}$ (time-split) | $0.797 \pm 0.009$ | $0.662 \pm 0.014$ | **$0.917 \pm 0.002$** | **$0.951 \pm 0.004$** | **$23.85 \pm 0.68$** | **$0.696 \pm 0.020$** | **$0.244 \pm 0.020$** |

All metrics above are from Table 1 (source: BioLM-Score_language-prior_conditioned_probabilist.pdf). Under pre-2019 time-split training (16,014 train / 942 validation complexes after removing CASF-2016 and post-2019 ligands), $\text{BioLM-Score}_{\text{joint}}$ is significantly lower in CASF scoring ($-0.0382$, 95% CI $[-0.0622, -0.0161]$) and ranking, while significantly improving docking ($p = 0.0442$ excluded, $p = 7.88 \times 10^{-4}$ included) and all three screening endpoints ($p \le 0.0060$) (source: BioLM-Score_language-prior_conditioned_probabilist.pdf). In a failure audit of 25 CASF complexes with top-ranked pose $\text{RMSD} > 2.0\text{ \AA}$, 17 were $2\text{--}3\text{ \AA}$ near-misses and 21 passed all non-RMSD PoseBusters validity checks (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).

### DEKOIS 2.0 Virtual Screening (81 Targets, 95,147 Compounds, 865,204 Glide SP Poses)
- **Standard PDBbind split**: $\text{BioLM-Score}_{\text{joint}}$ improves over reproduced $\text{GenScore}_{\text{joint}}$ across all three endpoints—AUROC $0.7616 \pm 0.0024$ vs. $0.7501 \pm 0.0037$ ($p = 0.0028$), $\text{BEDROC}_{80.5}$ $0.4439 \pm 0.0025$ vs. $0.4151 \pm 0.0106$ ($p = 0.0099$), and $\text{EF}_{1\%}$ $15.732 \pm 0.276$ vs. $14.218 \pm 0.227$ ($p = 4.8 \times 10^{-4}$)—and outperforms Glide SP ($0.747 / 0.385 / 12.470$) (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).
- **Time-split**: $\text{BioLM-Score}_{\text{joint}}$ achieves AUROC $0.7693 \pm 0.0027$, $\text{BEDROC}_{80.5}$ $0.4824 \pm 0.0003$, and $\text{EF}_{1\%}$ $17.086 \pm 0.071$, significantly exceeding $\text{GenScore}_{\text{joint}}$ ($0.7562 / 0.4320 / 14.891$, all $p \le 0.0146$) (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).
- **Geometry-only ($\alpha = 0$) secondary analysis**: With a Graph Transformer backbone, BioLM-Score reaches $0.773 / 0.515 / 18.249$ (surpassing published RTMScore $0.772 / 0.504 / 17.377$ and non-protocol-matched SurfDock $0.758 / 0.488 / 18.17$) (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).

### BDB2020+ External Benchmark (115 Post-2020 Complexes)
- Under random PDBbind training, $\text{BioLM-Score}_{\text{joint}}$ improves external affinity transfer over $\text{GenScore}_{\text{joint}}$ ($R = 0.439 \pm 0.010$ vs. $0.271 \pm 0.106$) (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).
- Under similarity-controlled LP-PDBBind retraining (removing $>0.50$ sequence similarity / $>0.99$ ligand similarity), $\text{GenScore}_{\text{joint}}$ rises to $R = 0.485 \pm 0.020$ and $\text{BioLM-Score}_{\text{joint}}$ to $R = 0.520 \pm 0.005$, narrowing the LM margin as training-set coverage improves (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).

---

## Ablations, Controls, and Mechanistic Findings

- **Modality roles**: Removing the ligand LM (`W/O ligand LM`) actually *improves* CASF docking ($\text{SR}_1 = 0.9123$), forward screening ($\text{EF}_{1\%} = 22.633$, $\text{SR}_{1\%} = 0.6550$), reverse screening ($0.2246$), and all three DEKOIS metrics, while lowering CASF affinity $R_p$ from $0.8407$ to $0.8109$ (source: BioLM-Score_language-prior_conditioned_probabilist.pdf). Chemformer acts as a global molecular-property prior that helps affinity correlation across diverse ligands but competes with target-specific geometry on property-matched decoys; conversely, ESM-C supports target discrimination (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).
- **Protein-LM shuffle controls**: At inference, within-pocket and cross-target shuffling of ESM-C vectors collapses DEKOIS $\text{EF}_{1\%}$ from $15.732$ to $5.752$ and $5.690$ (and zeroing all protein features drops it to $1.898$), proving inference-time dependence (source: BioLM-Score_language-prior_conditioned_probabilist.pdf). However, models *retrained* from scratch with shuffled protein-LM inputs recover substantial screening performance, meaning exact residue-level alignment is not established as strictly necessary for the gain over Graph-only (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).
- **Normalization and cutoff sensitivity**: The raw unnormalized sum is optimal ($R_p = 0.841$, DEKOIS $\text{EF}_{1\%} = 15.73$); per-contact ($R_p = 0.222$, $\text{EF}_{1\%} = 8.71$) and per-heavy-atom ($R_p = 0.153$, $\text{EF}_{1\%} = 7.26$) normalizations severely degrade performance (source: BioLM-Score_language-prior_conditioned_probabilist.pdf). A $5\text{ \AA}$ inference cutoff is sharply optimal ($\text{EF}_{1\%} = 19.14$ on CASF); extending to $6\text{ \AA}$ or $7\text{ \AA}$ collapses $\text{EF}_{1\%}$ to $7.84$ and $1.64$ due to unattenuated distant noise (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).
- **Pairwise attribution**: Both Full and Graph-only show statistically significant enrichment at PLIP-annotated contacts (Holm-adjusted $p \le 0.002$), but do not differ from each other ($p = 0.795$), indicating spatial inspectability without an LM-specific attribution advantage (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).
- **Exploratory conformational search (BSDock)**: BioLM-guided search outperforms GenScore-guided search in fixed-frame placement, but AutoDock Vina local refinement provides the main physical-validity improvement (making BSDock a BioLM/Vina hybrid) (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).

---

## Bio_V2 Implementation Notes

- **Runtime feasibility**: Open-source PyTorch implementation (`https://github.com/SZU-ADDG/BioLM-Score`, weights on Zenodo DOI `10.5281/zenodo.21878818`) (source: BioLM-Score_language-prior_conditioned_probabilist.pdf). Frozen ESM-C and Chemformer embeddings must be precomputed and cached offline (requiring GPU for fast batch embedding of large libraries, though the GatedGCN+MDN rescorer itself is lightweight at inference and does not execute the LMs during scoring) (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).
- **Scientific guardrails**:
  - **Not a binding free energy**: $s(P, L)$ is an additive statistical density sum with contact-count/size dependence and no explicit ligand strain, steric clash, or solvation terms; never interpret it as $\Delta G$ and always pair conformational search with physics-based refinement (e.g., Vina minimization) and PoseBusters checks (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).
  - **Strict $5\text{ \AA}$ inference cutoff**: Never expand the inference pair cutoff beyond $5\text{ \AA}$ or apply naive per-atom/per-contact normalization, which destroys predictive signal (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).
  - **Select task-matched operating points**: Use $\text{BioLM-Score}_{\text{ft}}$ or `W/O ligand LM` for virtual screening and decoy discrimination rather than $\text{BioLM-Score}_{\text{joint}}$; use $\text{BioLM-Score}_{\text{base}}$ for reverse screening (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).
  - **Generalization caveat**: Only 5 DEKOIS targets had $<90\%$ mean maximum training sequence identity, and ESM-C/Chemformer were not deduplicated against benchmarks, so treat gains as pretrained-representation-assisted transfer rather than guaranteed unseen-family generalization (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).

## Related pages
- [[scoring-functions]]
- [[machine-learning-scoring-functions]]
- [[deep-learning-docking]]
- [[virtual-screening]]
- [[docking-failure-modes]]
- [[benchmarking-datasets]]
- [[structure-based-generative-design-and-kinetics-ml]]
