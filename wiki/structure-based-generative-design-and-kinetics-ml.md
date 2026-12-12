# Structure-Based Generative Design, Language-Conditioned Scoring, and Kinetics ML

**Summary**: A unified conceptual and engineering synthesis of next-generation structure-based drug design (SBDD) components—proteome-scale structural search (SSAlign), pocket-conditioned 3D flow matching (PFM), language-prior probabilistic rescoring (BioLM-Score), and mixture-of-experts dissociation kinetics ML (MGCA)—highlighting their complementary roles, objective trade-offs, and deployment guardrails in Bio_V2.
**Category**: Docking
**Sources**: BioLM-Score_language-prior_conditioned_probabilist.pdf, Multigranularity_cross-attention_mixture-of-expert.pdf, PFM_perturbed_flow_matching_for_structure-based_dr.pdf, SSAlign_fast_and_sensitive_protein_structure_searc.pdf
**Last updated**: 2026-12-11

---

## The Modern Four-Stage AI-Driven SBDD Cascade

Classical [[structure-based-drug-design]] relies on static library screening, empirical [[scoring-functions]], and expensive [[enhanced-sampling]] MD for residence-time estimation. Recent 2026 methods establish a modular four-stage cascade that pairs frozen biomolecular foundation models with equivariant generative and probabilistic geometric models:

| Stage | Representative Method | Core Mechanism | Primary Output & Speed | Key Limitation / Guardrail |
| :--- | :--- | :--- | :--- | :--- |
| **1. Proteome-Scale Homolog / Template Search** | [[ssalign-protein-structure-search\|SSAlign]] | Frozen SaProt (33rd layer) + ERM whitening (512-d) + FAISS `IndexFlatIP` + Numba 3Di SAligner | Global fold homologs; $103.2\times$ (CPU) / $141.9\times$ (GPU) faster than Foldseek on 53.7M AFDB50 (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf) | 102.4 GiB raw RAM for 53.7M 512-d vectors; global fold match, not local pocket match (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf) |
| **2. De Novo 3D Pocket-Conditioned Generation** | [[pfm-perturbed-flow-matching-sbdd\|PFM / PFM-G]] | Simulation-free flow matching with perturbed conditional path ($\hat{X}, \hat{S}$) + multi-stage $k$-NN equivariant GNN + tailored CFG | 3D ligands directly in pocket; $-7.12$ (PFM) / $-8.70$ (PFM-G) avg. Vina Score; $21.3\times$ faster than IPDiff (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf) | Low SA ($0.51\text{--}0.55$); $17.6\text{--}20.4\%$ clashing molecules; rigid pocket; Vina-CFG lipophilicity drift (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf) |
| **3. Pose Selection & Virtual Screening Rescoring** | [[biolm-score-probabilistic-potentials\|BioLM-Score]] | GatedGCN + frozen ESM-C & Chemformer fusion + 1D Gaussian MDN residue–atom distance likelihood ($5\text{ \AA}$ sum) | Task-specific rescoring: DEKOIS $\text{EF}_{1\%}$ $15.73$ (std) / $17.09$ (time-split); CASF $\text{SR}_1$ up to $0.964$ (source: BioLM-Score_language-prior_conditioned_probabilist.pdf) | Not $\Delta G$; contact-count bias; collapses beyond $5\text{ \AA}$ cutoff; no explicit strain/solvation (source: BioLM-Score_language-prior_conditioned_probabilist.pdf) |
| **4. High-Throughput Dissociation Kinetics ($K_{\text{off}}$) Triage** | [[multigranularity-moe-dissociation-kinetics\|MGCA]] | Frozen 4-window ESM2 + 4-radius Morgan fingerprints + gated MoE + low-rank $4\times 4$ cross-attention + protein-anchored residuals | $\text{p}K_{\text{off}}$ ranking; $-42.5\%$ (Zhao) / $-12.1\%$ (KinetX) protein cold-start MSE vs. BiCoA-Net; $28\text{--}189\times$ faster training (source: Multigranularity_cross-attention_mixture-of-expert.pdf) | Structure-blind (no pocket/hydration/TS); modest novel-target $R^2$ ($0.071\text{--}0.287$); 1024-token cap (source: Multigranularity_cross-attention_mixture-of-expert.pdf) |

---

## Cross-Cutting Methodological Themes

### 1. Frozen Biomolecular Language Models as Transferability Priors
Three of the four frameworks leverage **frozen pretrained language models**—**SaProt** (SSAlign), **ESM-C + Chemformer** (BioLM-Score), and **ESM2** (MGCA)—rather than end-to-end fine-tuning, drastically reducing training cost while injecting evolutionary and chemical regularities (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf; BioLM-Score_language-prior_conditioned_probabilist.pdf; Multigranularity_cross-attention_mixture-of-expert.pdf).
- **Anisotropy and alignment caveats**: Raw PLM embeddings are anisotropic and require geometric calibration—e.g., ERM whitening raises SSAlign's Foldseek Top-1000 overlap from $53.32\%$ to $85.36\%$ (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf). Conversely, BioLM-Score's retrained shuffle controls show that exact residue-level alignment is not strictly proven necessary for screening gains over Graph-only, and its BDB2020+ margin narrows ($0.439$ vs. $0.271 \to 0.520$ vs. $0.485$) once training coverage improves under LP-PDBBind (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).
- **Asymmetric modality dominance**: In both BioLM-Score and MGCA, the **protein representation** is the primary driver of target discrimination and cold-start robustness—removing the protein anchor increases MGCA's protein cold-start MSE by $32.6\%$ (source: Multigranularity_cross-attention_mixture-of-expert.pdf), whereas removing BioLM-Score's ligand LM (`W/O ligand LM`) actually *improves* CASF docking ($\text{SR}_1 = 0.9123$), forward screening ($\text{EF}_{1\%} = 22.633$), and all DEKOIS metrics because global ligand priors compete with pocket geometry on property-matched decoys (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).

### 2. No Single Objective Optimizes All SBDD Endpoints
Across scoring, generation, and kinetics, optimizing one proxy systematically degrades orthogonal criteria:
- **Scoring vs. Screening vs. Docking**: In BioLM-Score, joint affinity alignment ($\alpha = 1$) maximizes CASF scoring ($R_p = 0.841$) but weakens forward screening ($\text{EF}_{1\%} = 18.54$) relative to two-stage fine-tuning ($\text{BioLM-Score}_{\text{ft}}$, $\text{EF}_{1\%} = 29.51$, $\text{SR}_1 = 0.943$) and reverse screening relative to geometry-only ($\text{BioLM-Score}_{\text{base}}$, reverse $\text{SR}_{1\%} = 0.372$) (source: BioLM-Score_language-prior_conditioned_probabilist.pdf). Replacing Pearson affinity loss with MSE preserves $R_p = 0.835$ but drops DEKOIS $\text{EF}_{1\%}$ from $15.7$ to $10.4$, whereas pairwise RankNet lifts $\text{EF}_{1\%}$ to $18.3$ at the expense of $R_p = 0.725$ (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).
- **Affinity Guidance vs. Diversity and Synthesizability**: In PFM-G, Vina-conditioned classifier-free guidance boosts High Affinity from $72.1\%$ to $89.6\%$ and redocking $\text{RMSD} < 2\text{ \AA}$ from $36.7\%$ to $54.4\%$ without inflating atom count ($22.6$ heavy atoms), yet reduces intra-pocket diversity ($0.73 \to 0.67$), increases LogP ($2.04 \to 3.11$), and leaves SA modest ($0.55$ vs. $0.73$ reference) (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf).
- **Warm-Start vs. Cold-Start Generalization**: In MGCA, warm-start $R^2$ exceeds $0.70$ on both Zhao and KinetX, but protein cold-start $R^2$ drops to $0.0707$ (Zhao) and $0.2874$ (KinetX), and unseen target C-indices span $0.509\text{--}0.678$—underscoring that warm-start benchmarks severely overestimate novel-target performance (source: Multigranularity_cross-attention_mixture-of-expert.pdf).

### 3. Flow Matching vs. Diffusion and Explicit Physical Regularization
Replacing stochastic diffusion with **perturbed flow matching** (PFM) enables deterministic ODE sampling ($21.3\times$ speedup over IPDiff) while explicitly coupling atom types, 3D coordinates, and pocket geometry through cross-modal reconstruction priors ($\hat{X}, \hat{S}$) rather than external affinity labels (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf). Crucially, velocity matching alone ($\mathcal{L}_M$) is insufficient: adding intramolecular bond-length loss ($\mathcal{L}_B$) and differentiable protein-surface clash loss ($\mathcal{L}_C$) synergistically improves average Vina Score from $-6.48$ to $-7.12$ and reduces molecule clash rates to $20.4\%$ ($17.6\%$ in PFM-G) (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf).

---

## Bio_V2 Implementation Notes

- **Runtime feasibility**: All four tools provide open-source PyTorch/Python implementations with archived checkpoints/indices on GitHub and Zenodo (source: BioLM-Score_language-prior_conditioned_probabilist.pdf; Multigranularity_cross-attention_mixture-of-expert.pdf; PFM_perturbed_flow_matching_for_structure-based_dr.pdf; SSAlign_fast_and_sensitive_protein_structure_searc.pdf). In Bio_V2, they naturally form a tiered offline workflow:
  1. **Target & Off-Target Discovery**: Run [[ssalign-protein-structure-search|SSAlign]] against a curated human/druggable FAISS index (avoiding the 102.4 GiB AFDB50 RAM footprint on workstations), then verify binding-site homology with TM-align and [[pocket-similarity]] (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf).
  2. **De Novo Ideation**: Generate pocket-conditioned candidates with [[pfm-perturbed-flow-matching-sbdd|PFM/PFM-G]], immediately filtering by SA score, PoseBusters validity, and Vina local minimization to resolve the $\sim 18\text{--}20\%$ clash rate (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf).
  3. **Orthogonal Rescoring**: Re-rank docked or generated poses using task-matched [[biolm-score-probabilistic-potentials|BioLM-Score]] checkpoints ($\text{BioLM-Score}_{\text{ft}}$ or `W/O ligand LM` for screening; strictly preserving the $5\text{ \AA}$ unnormalized cutoff) alongside physics-based [[scoring-functions]] (source: BioLM-Score_language-prior_conditioned_probabilist.pdf).
  4. **Kinetics Triage → MD Verification**: Use [[multigranularity-moe-dissociation-kinetics|MGCA]] to prioritize long-residence-time candidates ($\text{p}K_{\text{off}}$) at high throughput, then advance top hits to explicit-solvent [[enhanced-sampling]] MD ($\tau$-RAMD / InMetaD) and [[mm-pbsa-and-mm-gbsa]] / [[alchemical-free-energy-methods]] for mechanistic validation (source: Multigranularity_cross-attention_mixture-of-expert.pdf).
- **Scientific guardrails**:
  - **Never substitute statistical scores or sequence-only kinetics for physics**: BioLM-Score is not $\Delta G$, PFM assumes rigid pockets and optimizes Vina proxies, SSAlign retrieves global folds rather than local pockets, and MGCA ignores 3D hydration/unbinding barriers (source: BioLM-Score_language-prior_conditioned_probabilist.pdf; PFM_perturbed_flow_matching_for_structure-based_dr.pdf; SSAlign_fast_and_sensitive_protein_structure_searc.pdf; Multigranularity_cross-attention_mixture-of-expert.pdf).
  - **Audit training-set exposure and similarity**: Always surface target sequence identity and ligand similarity to PDBbind, CrossDocked2020, and Zhao/KinetX when displaying Bio_V2 confidence scores, since both screening transfer (BioLM-Score) and kinetics ranking (MGCA) degrade sharply outside high-similarity regimes (source: BioLM-Score_language-prior_conditioned_probabilist.pdf; Multigranularity_cross-attention_mixture-of-expert.pdf).

## Related pages
- [[biolm-score-probabilistic-potentials]]
- [[multigranularity-moe-dissociation-kinetics]]
- [[pfm-perturbed-flow-matching-sbdd]]
- [[ssalign-protein-structure-search]]
- [[scoring-functions]]
- [[machine-learning-scoring-functions]]
- [[deep-learning-docking]]
- [[binding-kinetics]]
- [[pocket-similarity]]
- [[virtual-screening]]
- [[enhanced-sampling]]
- [[docking-failure-modes]]
