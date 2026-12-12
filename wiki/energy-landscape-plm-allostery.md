# Riedlová et al. (2026) — Energy Landscape-Guided Explainable AI for Allosteric Binding Sites

**Summary**: A JCTC study combining a fine-tuned ESM2-650M protein language model, structure-based P2Rank, and local energy-landscape frustration analysis across 453 human kinases (KinCoRe), demonstrating that orthosteric sites are minimally frustrated and highly predictable whereas allosteric sites occupy neutrally frustrated zones causing systematic precision collapse.
**Category**: Pocket-Classification
**Sources**: ct6c00427.pdf
**Last updated**: 2026-12-11

---

## Citation and scope

Kamila Riedlová, Vít Škrhák, William G. Gatlin, Max Ludwick, Lucas Turano, Marian Novotný, David Hoksza, and Gennady M. Verkhivker, "Predicting and Decoding Allosteric Binding Sites Using Protein Language Models and Structure-Based Machine Learning: An Energy Landscape-Guided Explainable AI Framework," *Journal of Chemical Theory and Computation*, 2026, 22, 5326–5347, doi:10.1021/acs.jctc.6c00427 (source: ct6c00427.pdf).

Code and checkpoints are publicly available at `https://github.com/skrhakv/LBS-pLM` and `https://github.com/kiarka7/plm-vs-p2rank-kinases` (source: ct6c00427.pdf).

## Leakage-controlled benchmark and kinase site taxonomy

- **Training set (`LIGYSIS_SI30`)**: Human subset of LIGYSIS (3,006 sequences) filtered with **MMseqs2** (bidirectional coverage ≥ 0.8, sensitivity 7.5) to remove all sequences with **>30% sequence identity** to any test kinase in KinCoRe, retaining **2,949 sequences** (57 removed) (source: ct6c00427.pdf).
- **Evaluation sets (`KinCoRe` and `KinCoRe-UNQ`)**: **10,301 complexes** spanning **453 of 518 human kinases** (resolution ≤ 3.0 Å, ligand atom occupancy ≥ 0.5, biological assembly only), plus a non-redundant variant **KinCoRe-UNQ** (**708 complexes**, one random structure per UniProt accession) (source: ct6c00427.pdf). Ground-truth binding residues are defined as any protein residue with a heavy atom within **4.0 Å** of a ligand heavy atom (source: ct6c00427.pdf).
- **Five KinCoRe mechanistic classes**:
  - **Type I** (7,604 complexes; 4.75% positive residues): Orthosteric ATP-competitive, active DFG-in / αC-in;
  - **Type I.5** (775 complexes; 6.15% positives): Orthosteric ATP-competitive, DFG-in / αC-out extending into back pocket;
  - **Type II** (553 complexes; 6.67% positives): Orthosteric ATP-competitive, inactive DFG-out;
  - **Type III** (294 complexes; 5.40% positives): Proximal allosteric (>6.0 Å from hinge, ≥3 contacts in back pocket);
  - **Type IV / ALLO** (675 complexes; **3.22% positives**, 66 kinases): Distal allosteric (>6.5 Å from both hinge and αC-helix-Glu(+4), e.g., ABL myristoyl pocket) (source: ct6c00427.pdf).

## Dual predictors and quantitative predictability gap

- **Fine-tuned PLM (`ESM2-650M`, 33 layers, 20 heads, 1280-d embeddings)**: Full end-to-end two-phase hierarchical fine-tuning (Phase I: frozen encoder, head-only for 2 epochs, lr = $10^{-3}$; Phase II: full unfreeze for 1 epoch, lr = $10^{-4}$; weighted BCE loss, AdamW, effective batch size 8, ~18 h on 1× A100 40GB; decision threshold $t = 0.75$ maximizing validation MCC). Full fine-tuning outperformed LoRA/PEFT on allosteric AUPR (source: ct6c00427.pdf).
- **Structure-based baseline (`P2Rank v2.5`)**: Evaluated using "ANY-pocket" residue aggregation (maximum score across predicted pockets containing the residue) at default threshold (source: ct6c00427.pdf).

| Kinase Site Class | Positive Prevalence | PLM AUROC | PLM AUPR | PLM Micro-MCC | P2Rank Micro-MCC | Dominant Frustration Class |
|---|---|---|---|---|---|---|
| **Type I (Orthosteric)** | 4.75% | 0.968 | 0.629 | 0.58–0.69 | 0.43–0.50 | Minimally frustrated (source: ct6c00427.pdf) |
| **Type I.5 (Orthosteric)** | 6.15% | 0.975 | 0.749 | 0.58–0.69 | 0.43–0.50 | Minimally frustrated (source: ct6c00427.pdf) |
| **Type II (Orthosteric)** | 6.67% | 0.941 | 0.680 | 0.58–0.69 | 0.43–0.50 | Minimally frustrated (source: ct6c00427.pdf) |
| **Type III (Proximal Allo)** | 5.40% | 0.910 | 0.363 | ~0.42 | 0.39–0.50 | Neutrally frustrated (source: ct6c00427.pdf) |
| **Type IV / ALLO (Distal)** | 3.22% | **0.676** | **0.077** | **~0.14** | Low / overlapping | Neutrally frustrated (source: ct6c00427.pdf) |

- **Statistical invisibility of distal allosteric sites**: Even though Type III (5.40%) and Type I.5 (6.15%) have similar residue prevalence, Type III AUPR (0.363) is less than half of Type I.5 (0.749), proving that **intrinsic signal quality—not merely class imbalance—drives the collapse**. Distal Type IV ALLO sites show moderate ROC ranking (AUROC 0.676) but complete precision collapse (AUPR 0.077; 0.072 on KinCoRe-UNQ), and threshold optimization (`PLM bestMCC`) cannot rescue precision (source: ct6c00427.pdf).
- **Convergence of sequence and structure limits**: PLM markedly beats P2Rank on orthosteric pockets (macro MCC ~0.69 vs. ~0.45), but both converge to poor, overlapping performance on allosteric sites (macro MCC PLM 0.40–0.54 vs. P2Rank 0.38–0.51 across combined allosteric classes), demonstrating a representation-independent biophysical ceiling (source: ct6c00427.pdf).

## Local energy-landscape frustration as an explainable AI layer

Computed blindly on KinCoRe structures using **`frustratometeR` v2.0** (contacts within $C_\alpha\text{–}C_\alpha \le 10\text{ \AA}$, residue-level density within $5\text{ \AA}$ radius, 50% majority rule) via configurational (1,000 randomized geometry+identity decoys) and mutational ($20 \times 20$ amino acid substitutions) frustration Z-scores (source: ct6c00427.pdf):
- **Thresholds**:
  - **Minimally frustrated**: $Z > 0.78$ (strongly stabilized native contacts, high evolutionary constraint);
  - **Neutrally frustrated**: $-1.0 \le Z \le 0.78$ (energetically permissive, conformational plasticity);
  - **Highly frustrated**: $Z < -1.0$ (local energetic conflict/strain, e.g., αC-helix and activation/P+1 loop switch regions) (source: ct6c00427.pdf).
- **Global fold baseline**: Across the entire kinase fold (~50–60% neutral, ~30% minimal, ~10% highly frustrated), orthosteric and allosteric complexes share nearly identical global frustration scaffolds (source: ct6c00427.pdf).
- **Binding-site energetic dichotomy**:
  - **Orthosteric ATP sites** are strongly skewed toward **minimal conformational and minimal mutational frustration** (substitutions are destabilizing; strong coevolutionary and geometric signatures make them highly visible to PLMs and P2Rank) (source: ct6c00427.pdf).
  - **Allosteric sites (Types III & IV)** are overwhelmingly dominated by **neutral conformational and neutral mutational frustration** (with minimal frustration nearly absent and a minor enrichment of high frustration), blending statistically into the background of non-functional neutrally frustrated surface residues (source: ct6c00427.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: `ESM2-650M` fine-tuned checkpoints (`LBS-pLM`) and `P2Rank v2.5` CLI run offline on a single GPU/CPU; `frustratometeR` v2.0 runs offline in R/CLI (can be wrapped as an optional biophysical explainability module in Python).
- **Scientific guardrails**: (1) **Never interpret a low PLM or P2Rank score as evidence against an allosteric pocket**—distal allosteric sites suffer severe precision collapse (AUPR 0.077) precisely because they occupy neutrally frustrated, evolutionarily permissive regions; (2) Use **frustration profiling** ($Z > 0.78$ minimal vs. $-1.0 \le Z \le 0.78$ neutral vs. $Z < -1.0$ high) as a biophysical diagnostic layer to separate conserved orthosteric basins from conformationally plastic regulatory/allosteric zones; (3) Remember these quantitative results were established on human protein kinases (KinCoRe) and should be validated before assuming identical frustration–predictability ratios in rigid non-kinase enzyme families.

## Related pages
- [[allosteric-site-prediction]]
- [[p2rank-pocket-detection]]
- [[cryptic-and-allosteric-pockets]]
- [[vora-2025-fantastic-allosteric-sites]]
- [[ml-protein-allostery-review]]
- [[binding-site-detection]]
- [[active-site-classification-mcsa]]
