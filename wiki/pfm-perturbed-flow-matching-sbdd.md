# PFM: Perturbed Flow Matching for Structure-Based Drug Design

**Summary**: Perturbed Flow Matching (PFM) generates 3D ligands directly inside protein binding pockets via simulation-free flow matching along a perturbed conditional probability path that couples atom types, 3D coordinates, and pocket geometry, achieving superior Vina scores and a 21.3× sampling speedup over diffusion baselines.
**Category**: Docking
**Sources**: PFM_perturbed_flow_matching_for_structure-based_dr.pdf
**Last updated**: 2026-12-11

---

## Generative Framework and Perturbed Probability Path

PFM (*Bioinformatics*, 2026, 42(11), btag811; Yu et al.) formulates pocket-conditioned de novo 3D ligand generation $q(M \mid P)$ over atomic coordinates $X \in \mathbb{R}^{N_M \times 3}$ and continuousized atom types $S \in \mathbb{R}^{N_M \times D}$ (mapped via soft one-hot logits $s_i[j] = +K$ if $j = a_i$ else $-K$, with priors $q(X_0) = \mathcal{N}(0, I)$ and $q(S_0) = \mathcal{N}(0, K^2 I)$ centered at the pocket centroid to handle translational invariance) (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf).

### Perturbed Conditional Probability Path
Standard diffusion and basic flow-matching paths interpolate coordinates and atom types independently, neglecting intramolecular type–coordinate coupling and pocket interactions during intermediate states (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf). PFM perturbs the Gaussian conditional path using frozen predictors $\hat{X}(S_1, X_0, P)$ and $\hat{S}(X_1, S_0, P)$ pretrained via cross-modal reconstruction ($\mathcal{L}_{\hat{X}} = \|\hat{X}(S, X_0, P) - X\|_F^2$ and $\mathcal{L}_{\hat{S}} = \|\hat{S}(X, S_0, P) - S\|_F^2$) on CrossDocked2020 without external affinity labels (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf):
$$p_t(M \mid M_0, M_1, P) = \mathcal{N}\Big([X, S] \;\Big|\; [tX_1 + (1-t)X_0 + \xi t(1-t)\hat{X},\; tS_1 + (1-t)S_0 + \xi t(1-t)\hat{S}],\; \sigma^2 I\Big)$$
with exact conditional vector field $u_t^*(M \mid M_0, M_1, P) = [X_1 - X_0 + \xi(1 - 2t)\hat{X},\; S_1 - S_0 + \xi(1 - 2t)\hat{S}]$ (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf). Because $\xi t(1-t)$ vanishes at $t = 0$ and $t = 1$, endpoint marginals are preserved (converging to exact source/target marginals as $\sigma \to 0$) (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf).

### Full-Atom Multi-Stage Equivariant Network and Auxiliary Losses
- **Multi-stage k-NN equivariant GNN**: Constructs three atom-level $k$-NN graphs—protein $G_P$, ligand $G_M$, and protein–ligand interaction $G_I$ (with distinct $k$ values, reducing expensive protein-graph edges without hurting quality) (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf). Each layer updates protein node features on $G_P$, then updates intramolecular ligand features and coordinates on $G_M$ (Stage 1), followed by intermolecular ligand–protein features and ligand coordinate shifts on $G_I$ (Stage 2) (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf).
- **Composite loss**: $\mathcal{L}_{\text{PFM}} = \mathcal{L}_M + \mu \mathcal{L}_B + \nu \mathcal{L}_C$, combining velocity-field matching ($\mathcal{L}_M$), an intramolecular bond-length L1 loss ($\mathcal{L}_B = \sum_{i=1}^{N_B} \|\tilde{l}_B - l_B\|$), and a differentiable protein-surface steric clash penalty ($\mathcal{L}_C = \sum_{i=1}^{N_M} \max(0, \gamma - S(\tilde{x}_i^M))$ where $S(x) = -\tilde{\sigma}\ln \sum_{j=1}^{N_P} \exp(-\|x - x_j^P\|^2 / \tilde{\sigma})$) (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf).

### Tailored Classifier-Free Guidance (PFM-G)
Because the perturbed path is non-affine, standard classifier-free guidance (CFG) does not apply directly; in the $\sigma \to 0$ limit, PFM-G adds a perturbation-expectation correction term conditioned on Vina score $y$ (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf):
$$\tilde{v}_t^\theta(x \mid P, y) = (1 - w)v_t^\theta(x \mid P, \emptyset) + w v_t^\theta(x \mid P, y) + (1 - w)c_t \big(\mathbb{E}[\hat{X} \mid M_t, P, y] - \mathbb{E}[\hat{X} \mid M_t, P, \emptyset]\big)$$

---

## Benchmark Performance

### CrossDocked2020 (99,900 Train Complexes, 100 Novel Test Proteins @ ≤30% Seq. Identity; 100 Ligands/Pocket)
| Model | Vina Score Avg / Med ($\downarrow$) | Vina Min Avg / Med ($\downarrow$) | Vina Dock Avg / Med ($\downarrow$) | High Affinity Avg / Med ($\uparrow$) | Clash Ratio $C_{\text{CA}}$ / $C_M$ ($\downarrow$) | RMSD $<2\text{ \AA}$ ($\uparrow$) | QED Avg ($\uparrow$) | SA Avg ($\uparrow$) | Validity ($\uparrow$) | Diversity Avg ($\uparrow$) | # Atoms/mol |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Reference | $-6.36 / -6.46$ | $-6.71 / -6.49$ | $-7.45 / -7.26$ | – | – | $34.0\%$ | 0.48 | 0.73 | 1.00 | – | 22.8 |
| Pocket2Mol | $-5.14 / -4.70$ | $-6.42 / -5.82$ | $-7.15 / -6.79$ | $48.4\% / 51.0\%$ | $0.0576 / 0.4499$ | $30.8\%$ | 0.56 | 0.74 | 0.75 | 0.69 | 17.7 |
| TargetDiff | $-5.47 / -6.30$ | $-6.64 / -6.83$ | $-7.80 / -7.91$ | $58.1\% / 59.1\%$ | $0.0483 / 0.4920$ | $29.4\%$ | 0.48 | 0.58 | 0.96 | 0.72 | 24.2 |
| DecompDiff$^\ddagger$ | $-5.67 / -6.04$ | $-7.04 / -7.09$ | $-8.39 / -8.43$ | $64.4\% / 71.0\%$ | $0.0462 / 0.5248$ | $23.9\%$ | 0.45 | 0.61 | 0.89 | 0.68 | 29.4 |
| IPDiff$^\ddagger$ | $-6.42 / -7.01$ | $-7.45 / -7.48$ | $-8.57 / -8.51$ | $69.5\% / 75.5\%$ | $0.0313 / 0.3463$ | – | 0.52 | 0.61 | 0.88 | 0.74 | 24.5 |
| MolCRAFT | $-6.55 / -6.95$ | $-7.21 / -7.14$ | $-7.67 / -7.82$ | – | $0.0264 / 0.2691$ | $41.8\%$ | 0.50 | 0.67 | 0.95 | 0.70 | 22.7 |
| **PFM (unguided)** | **$-7.12 / -7.18$** | **$-7.58 / -7.32$** | $-8.32 / -8.26$ | **$72.1\% / 76.5\%$** | **$0.0145 / 0.2040$** | $36.7\%$ | 0.49 | 0.51 | 0.95 | 0.73 | 22.6 |
| MolJO$^\dagger$ | $-7.52 / -8.02$ | $-8.33 / -8.34$ | $-9.05 / -9.13$ | – | – | $43.5\%$ | 0.56 | 0.78 | – | 0.66 | 23.0 |
| **PFM-G$^\dagger$ (CFG)** | **$-8.70 / -8.80$** | **$-9.10 / -8.93$** | **$-9.55 / -9.33$** | **$89.6\% / 100.0\%$** | **$0.0104 / 0.1759$** | **$54.4\%$** | 0.52 | 0.55 | 0.96 | 0.67 | 22.6 |

All values above are from Tables 1 and 3 (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf). Key highlights:
- **Best unguided & guided Vina Scores without atom-count inflation**: PFM achieves $-7.12$ average Vina Score (improving over Pocket2Mol by 38.5% and IPDiff by 10.9%) at 22.6 heavy atoms/mol (matching reference 22.8, avoiding molecular-weight inflation seen in DecompDiff at 29.4 or DecompOpt at 32.9) (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf). PFM-G reaches $-8.70$ Vina Score, $89.6\%$ High Affinity (median $100.0\%$), $54.4\%$ redocking RMSD $< 2\text{ \AA}$, and $0.0104$ atom clash ratio ($C_{\text{CA}}$) (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf).
- **Sampling speed**: ODE sampling plus the multi-stage graph design yields a **21.3× speedup** over IPDiff (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf).
- **Bond-length geometry (JSD)**: Competitive or best on double/polar bonds—e.g., $\text{C=C}$ $0.172$ (vs. IPDiff $0.245$), $\text{C=N}$ $0.147$ (vs. $0.238$), $\text{C-N}$ $0.266$, $\text{C-O}$ $0.317$ (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf).
- **Ablations**: Replacing the perturbed path with basic flow matching (`BFM`) worsens average Vina Score from $-7.12$ to $-5.77$, and using an endpoint-only reference perturbation (`BFM-Ref`) achieves $-6.48$ (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf). Removing both $\mathcal{L}_B$ and $\mathcal{L}_C$ drops Vina Score to $-6.48$; $\mathcal{L}_B$ alone improves it to $-6.88$, whereas $\mathcal{L}_C$ alone gives $-6.45$ but synergizes with $\mathcal{L}_B$ to reach $-7.12$ (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf).
- **Cross-dataset generalization**: On **BindingMOAD**, PFM improves `Vina(All)` from $-6.893$ (BFM) to $-8.649$, outperforming DiffSBDD-cond ($-7.171$) and DiffSBDD-joint ($-7.309$); on **QM9**, adding PFM perturbation to SimplexFlow improves molecular stability ($69.7\% \to 72.7\%$), validity ($71.9\% \to 73.8\%$), and energy JSD ($0.82 \to 0.33$) (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf).

---

## Bio_V2 Implementation Notes

- **Runtime feasibility**: Open-source PyTorch implementation (`https://github.com/kurisu92725/PFM`, pretrained checkpoints on Zenodo DOI `10.5281/zenodo.23921893`), requiring Open Babel for post-generation bond reconstruction and RDKit/AutoDock Vina for scoring (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf). Requires a GPU for practical ODE sampling, though its 21.3× speedup over diffusion models makes generating 100 ligands per pocket feasible in interactive design loops (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf).
- **Scientific guardrails**:
  - **Low Synthetic Accessibility (SA) bottleneck**: PFM's average SA score ($0.51$, rising to $0.55$ in PFM-G) is substantially lower than reference ligands ($0.73$), Pocket2Mol ($0.74$), and MolJO ($0.78$) (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf). Generated candidates should be filtered by SA/retrosynthesis tools and treated as early-stage ideation scaffolds rather than directly synthesizable leads (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf).
  - **Vina-guidance proxy risk & diversity drop**: PFM-G conditions solely on [[autodock-vina]] score, which reduces intra-pocket diversity ($0.73 \to 0.67$) and inherits [[docking-failure-modes]] (e.g., Vina's empirical MW/lipophilicity bias—note LogP rises from $2.04$ in PFM to $3.11$ in PFM-G) (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf).
  - **Residual steric clashes & rigid receptor**: Despite beating diffusion baselines, $20.4\%$ (PFM) and $17.6\%$ (PFM-G) of generated molecules still exhibit clashes ($C_M$), and the receptor pocket is held completely rigid (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf). Always run local energy minimization, PoseBusters validity checks, and orthogonal rescoring (e.g., [[biolm-score-probabilistic-potentials]] or [[mm-pbsa-and-mm-gbsa]]) before advancing designs (source: PFM_perturbed_flow_matching_for_structure-based_dr.pdf).

## Related pages
- [[structure-based-drug-design]]
- [[deep-learning-docking]]
- [[autodock-vina]]
- [[docking-failure-modes]]
- [[biolm-score-probabilistic-potentials]]
- [[structure-based-generative-design-and-kinetics-ml]]
