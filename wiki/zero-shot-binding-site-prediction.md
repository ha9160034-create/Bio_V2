# Pourmirzaei et al. (2026) — Zero-Shot Protein–Ligand Binding Site Prediction from Sequence and SMILES

**Summary**: A Bioinformatics study presenting a BioLiP2-derived three-regime ligand-aware benchmark (overrepresented, underrepresented, and zero-shot ligands) and a progressive PLM + CLM cross-attention architecture for residue-level binding-site prediction directly from protein sequence and ligand SMILES.
**Category**: Pocket-Classification
**Sources**: Zero-shot_protein-ligand_binding_site_prediction_f.pdf
**Last updated**: 2026-12-11

---

## Citation and scope

Mahdi Pourmirzaei, Salhuldin Alqarghuli, Kai Chen, Mohammadreza Pourmirzaei, and Dong Xu, "Zero-shot protein–ligand binding site prediction from protein sequence and SMILES," *Bioinformatics*, 2026, 42(11), btag826, doi:10.1093/bioinformatics/btag826 (source: Zero-shot_protein-ligand_binding_site_prediction_f.pdf).

Source code and weights are released at `https://github.com/mahdip72/ProteinLigand`, and datasets on Zenodo (`10.5281/zenodo.23042604`) (source: Zero-shot_protein-ligand_binding_site_prediction_f.pdf).

## BioLiP2 three-regime benchmark design

Built from **BioLiP2** using within-ligand **CD-HIT clustering at 40% sequence identity** to reduce redundancy, the released modified Stage 3 dataset comprises **5,749 distinct ligand IDs** (19,274 train, 4,237 validation, and 17,701 test protein–ligand rows) partitioned into three data-availability regimes (source: Zero-shot_protein-ligand_binding_site_prediction_f.pdf):
- **Overrepresented ligands**: **45 ligand IDs** (≥100 samples each; 17,753 train / 2,666 val / 5,527 test rows) (source: Zero-shot_protein-ligand_binding_site_prediction_f.pdf).
- **Underrepresented (few-shot) ligands**: **121 ligand IDs** (20–99 samples each; 1,521 train / 1,571 val / 1,809 test rows) (source: Zero-shot_protein-ligand_binding_site_prediction_f.pdf).
- **Zero-shot ligands**: **5,583 ligand IDs** (1–19 samples each; 0 train / 0 val / 10,365 test rows; **71.7%** are singleton ligands), excluded completely from supervised training and validation (source: Zero-shot_protein-ligand_binding_site_prediction_f.pdf).

## Progressive three-stage architecture

All stages use a pretrained Protein Language Model (**ESM-2**, with the **final 3 transformer blocks fine-tuned** and earlier blocks frozen), binary cross-entropy loss with an exponential moving average (smoothing = 0.9) positive-class weight to handle residue class imbalance, AdamW (`lr = 5e-5` cosine-annealed, weight decay 0.01), and default probability threshold $\tau = 0.5$ (source: Zero-shot_protein-ligand_binding_site_prediction_f.pdf):
- **Stage 1 (Single-ligand baseline)**: Separate ESM-2 650M + linear classification head per overrepresented ligand; takes protein sequence only (no ligand input) (source: Zero-shot_protein-ligand_binding_site_prediction_f.pdf).
- **Stage 2 (Multiligand with learned ligand embeddings)**: Shared ESM-2 650M + trainable ligand-identity lookup table $E_\eta(\ell)$ fused via a bidirectional transformer cross-attention decoder $T_\psi$ + linear head; handles seen ligands only (source: Zero-shot_protein-ligand_binding_site_prediction_f.pdf).
- **Stage 3 (Zero-shot with pretrained CLM)**: Replaces lookup embeddings with a frozen pretrained Chemical Language Model (**MolFormer**, max 128 tokens, or **UniMol-2** 84M/570M) encoding ligand **SMILES**, aligned to protein dimension $d$ via a learnable linear projector $P_\rho$ before cross-attention in $T_\psi$ (source: Zero-shot_protein-ligand_binding_site_prediction_f.pdf).

## Quantitative benchmark results

Three-seed test performance (ESM-2 650M + MolFormer for Stage 3) (source: Zero-shot_protein-ligand_binding_site_prediction_f.pdf):

| Stage / Model | Training Set | Overrepresented (Ligand-Macro F1) | Underrepresented (Ligand-Macro F1) | Zero-Shot (Ligand-Macro F1) | Zero-Shot (Pooled F1) |
|---|---|---|---|---|---|
| **Stage 1** | Overrepresented (per-ligand) | 0.4769 | — | — | — |
| **Stage 2** | Overrep + Underrep | **0.5832 ± 0.0014** | **0.3752 ± 0.0049** | — | — |
| **Stage 3** | Overrep + Underrep | 0.5526 ± 0.0012 | 0.3603 ± 0.0029 | **0.2338 ± 0.0051** | **0.3109 ± 0.0087** |

- **Precision vs. recall (single Stage 3 checkpoint)**: Overrepresented P=0.7072 / R=0.6150 (pooled F1 0.6579); Underrepresented P=0.4774 / R=0.3975 (pooled F1 0.4338); Zero-shot **P=0.3722 / R=0.2796** (pooled F1 0.3193), showing missed binding residues (low recall) dominate zero-shot error (source: Zero-shot_protein-ligand_binding_site_prediction_f.pdf).
- **Comparison to baselines**: On the Top 40 overrepresented ligands, Stage 2 (0.6144) and Stage 3 (0.5828) outperform **Prot2Token** (0.5114) (source: Zero-shot_protein-ligand_binding_site_prediction_f.pdf). On four metal ions ($\text{Ca}^{2+}, \text{Mg}^{2+}, \text{Zn}^{2+}, \text{Mn}^{2+}$), Stage 2 achieves **Zn²⁺ F1 = 0.8180 / MCC = 0.8151** (vs. **Boltz-2x** single-sequence without MSA: Zn²⁺ F1 = 0.557; Prot2Token: 0.7594; LMetalSite re-eval: 0.8299) (source: Zero-shot_protein-ligand_binding_site_prediction_f.pdf).
- **Ligand-input control experiments (Stage 3 pooled F1)**: Replacing native SMILES with constant, mismatched, or character-scrambled SMILES consistently degrades performance across all regimes (95% bootstrap CI > 0 across all 9 comparisons):
  - Overrepresented: Native **0.6579** vs. Constant 0.3610 / Mismatched 0.2622 / Scrambled 0.5357;
  - Underrepresented: Native **0.4338** vs. Constant 0.3381 / Mismatched 0.2799 / Scrambled 0.3210;
  - Zero-shot: Native **0.3193** vs. Constant 0.1335 / Mismatched 0.2393 / Scrambled 0.2583 (source: Zero-shot_protein-ligand_binding_site_prediction_f.pdf).
- **PLM vs. CLM scaling ablations**: Scaling ESM-2 (8M → 35M → 150M → 650M → 3B) generally improves pooled F1, though non-monotonically (zero-shot MolFormer peaks at **ESM-2 650M: 0.3109** and dips at **ESM-2 3B: 0.2979**). Scaling CLM (UniMol-2 84M → 570M or partially unfreezing 2–4 blocks) yields smaller, inconsistent gains (source: Zero-shot_protein-ligand_binding_site_prediction_f.pdf).

## Key limitations and methodological caveats

- **Not global receptor-split zero-shot**: CD-HIT (40%) was applied within each ligand's receptor set, so the same receptor sequence or global cluster can appear across splits under different ligands; furthermore, "zero-shot" means unseen ligand IDs in supervised training, not guaranteed absence from MolFormer pretraining (source: Zero-shot_protein-ligand_binding_site_prediction_f.pdf).
- **Poor performance on sugars/small polar ligands**: Ligands such as BMA and MAN exhibited near-zero F1 even in Stage 1 due to class imbalance and binding-site variability (source: Zero-shot_protein-ligand_binding_site_prediction_f.pdf).
- **SMILES truncation**: MolFormer truncates inputs at **128 tokens** (affecting 3 underrepresented and 72 zero-shot ligands) (source: Zero-shot_protein-ligand_binding_site_prediction_f.pdf).
- **Localization only, not binder discrimination**: Predicts candidate binding residues given a protein–ligand pair, without generating a 3D complex or distinguishing true binders from non-binders (source: Zero-shot_protein-ligand_binding_site_prediction_f.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Runs fully offline in Python/PyTorch (`ESM-2 650M` + `MolFormer`, open weights on GitHub); requires a GPU for fast batch inference on large proteomes, and needs no 3D protein structure or MSA—ideal as a sequence-only prior when only UniProt sequences and candidate drug SMILES are available.
- **Scientific guardrails**: (1) Because zero-shot recall is modest (**0.2796**, pooled F1 **0.3109**), NEVER use Stage 3 alone to exclude a binding pocket or judge whether a compound binds; (2) Use predicted residue probabilities to prioritize or disambiguate 3D cavities detected by [[p2rank-pocket-detection]] or [[fpocket-and-mdpocket]] when docking a novel query ligand; (3) Flag ligands whose SMILES exceed 128 tokens or represent sugars/small polar carbohydrates where predictions are unreliable.

## Related pages
- [[binding-site-detection]]
- [[p2rank-pocket-detection]]
- [[fpocket-and-mdpocket]]
- [[active-site-classification-mcsa]]
- [[active-sites-in-silico-review-2022]]
- [[benchmarking-datasets]]
