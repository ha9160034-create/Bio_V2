# Wang et al. (2016) — Improving Chemical Similarity Ensemble Approach (SEA) in Target Prediction

**Summary**: Benchmarks and extends the Similarity Ensemble Approach (SEA) across ChEMBL19/20 using five 2D fingerprints (Atom Pair, Topological Torsion, Morgan, MACCS, Pharmacophore), three activity thresholds (10, 1, 0.1 μM), a flexible 1-to-5-vote multi-fingerprint ensemble, and a kinase-specific SEA model.
**Category**: Toxicity-OffTarget
**Sources**: 13321_2016_Article_130.pdf
**Last updated**: 2026-12-11

---

## Mathematical mechanics of SEA

Originally developed by Keiser et al. (2007) by analogy to BLAST sequence statistics, **SEA** relates protein targets to each other (or a query ligand to target ligand sets) via the statistical significance of summed pairwise chemical similarities rather than protein sequence homology (source: 13321_2016_Article_130.pdf):

1. **Thresholded Raw Score (RS)**: For ligand sets $A$ and $B$, sum all pairwise Tanimoto coefficients ($T_c$) exceeding a fingerprint-specific cutoff $T_S$:
   $$\text{Rawscore}(A, B) = \sum_{i \in A} \sum_{j \in B} \begin{cases} T_c(A_i, B_j) & \text{if } T_c(A_i, B_j) \ge T_S \\ 0 & \text{otherwise} \end{cases}$$
   $T_S$ is optimized across $[0.00, 0.99]$ (step $0.01$) via $\chi^2$ goodness-of-fit to an **Extreme Value Distribution (EVD)** over 4,950 randomly sampled background set-size pairs ($10\text{–}1000$, step 10, repeated 100 times) (source: 13321_2016_Article_130.pdf).
2. **Z-score normalization**: Corrects for set-size product $s = |A|\cdot|B|$ using fitted background functions $F_{\text{mean}}(s) = \mu s$ and $F_{\text{sd}}(s) = \phi s^\eta$:
   $$Z = \frac{\text{Rawscore}(A,B) - F_{\text{mean}}(s)}{F_{\text{sd}}(s)}$$
3. **EVD $P$-value (and numerical stability)**:
   $$x(z) = -\exp\!\left(-\frac{z\pi}{\sqrt{6}} - 0.577215665\right), \quad P(z) = \begin{cases} 1 - e^{x(z)} & z \le 28 \\ -x(z) - \frac{x(z)^2}{2} - \frac{x(z)^3}{6} & z > 28 \end{cases}$$
   where the 3rd-order Taylor expansion prevents floating-point overflow for $z > 28$ (source: 13321_2016_Article_130.pdf).

## Datasets and curation (ChEMBL19 $\rightarrow$ ChEMBL20 time-split)

- Curated `SINGLE PROTEIN` targets ($\ge 5$ ligands, $\text{MW} \le 1000$, salts stripped, geometric mean for replicates, capped at 3,000 diverse ligands/target) from **ChEMBL19** at three potency cutoffs: `pChEMBL >= 5` ($10\,\mu\text{M}$: **2,809 targets, 393,090 compounds, 666,313 pairs**), `>= 6` ($1\,\mu\text{M}$: 2,297 targets), and `>= 7` ($0.1\,\mu\text{M}$: 1,711 targets) (source: 13321_2016_Article_130.pdf).
- **Time-split test set** (new records in **ChEMBL20**): **1,190 targets, 26,498 molecules, 80,066 pairs** (**37,138 positives**, **42,928 negatives** at $\text{pChEMBL} \ge 5$). A **kinase-specific** subset comprised 429 training targets (101,502 pairs) and 259 test targets (3,010 pairs; 2,192 positives) (source: 13321_2016_Article_130.pdf).

## Key experimental findings

- **Activity threshold trade-off** (Morgan SEA at $P \le 0.05$):
  - **$0.1\,\mu\text{M}$** ($T_S = 0.69$): Precision **95.8%**, Specificity **99.7%**, but Sensitivity collapses to **7.2%** ($F_{0.5} = 0.278$).
  - **$1\,\mu\text{M}$** ($T_S = 0.69$): Precision **94.0%**, Sensitivity **12.9%** ($F_{0.5} = 0.417$).
  - **$10\,\mu\text{M}$** ($T_S = 0.62$): Best overall balance—Precision **82.6%**, Sensitivity **38.2%**, Specificity **93.0%**, **$F_{0.5} = 0.670$, $F_{0.25} = 0.772$** (at $P \le 0.01$: Precision rises to **91.6%**, $F_{0.25} = 0.883$, Sensitivity **33.9%**) (source: 13321_2016_Article_130.pdf).
- **Fingerprint ranking** (at $10\,\mu\text{M}$, $P \le 0.05$): **Atom Pair $\approx$ Topological Torsion $>$ Morgan $>$ MACCS $>$ 2D Pharmacophore** (SHED 10D descriptors failed with 45.4% precision and Gaussian rather than EVD Z-scores; overly fuzzy 2-point pharmacophores failed with 47.9% precision) (source: 13321_2016_Article_130.pdf):

| SEA Model ($P \le 0.05$) | Accuracy | Precision | Sensitivity | Specificity | $F_{0.5}$ | $F_{0.25}$ |
|---|---|---|---|---|---|---|
| **Atom Pair** | **0.692** | 0.817 | 0.432 | 0.916 | **0.694** | 0.777 |
| **Topological Torsion** | 0.682 | **0.837** | 0.390 | **0.934** | 0.681 | **0.784** |
| **Morgan** | 0.676 | 0.826 | 0.382 | 0.930 | 0.670 | 0.773 |
| **MACCS** | 0.682 | 0.802 | 0.417 | 0.911 | 0.677 | 0.760 |
| **Pharmacophore** (2–3 pt) | 0.667 | 0.752 | 0.420 | 0.880 | 0.650 | 0.719 |
| **Multi-voting (1-vote)** | 0.681 | 0.710 | **0.529** | 0.813 | 0.664 | 0.696 |
| **Multi-voting (3-vote)** | 0.684 | 0.837 | 0.396 | 0.933 | 0.684 | 0.786 |
| **Multi-voting (5-vote)** | 0.669 | **0.906** | 0.320 | **0.971** | 0.663 | **0.817** |

(source: 13321_2016_Article_130.pdf)

- **Multi-voting flexibility**: At $P \le 0.01$, 5-vote consensus achieved **94.1%** precision/accuracy; 1-vote maximizes recall (**52.9%**, 19,644 TPs) while 5-vote maximizes precision (**90.6%**) (source: 13321_2016_Article_130.pdf).
- **Kinase-specific SEA**: Achieved **100% precision** (vs. 94.8% for global Morgan-SEA) on the kinase test set (at lower $F_{0.5}$: 0.326 vs. 0.667), and uncovered **105 of 202** high-significance ($P \le 10^{-80}$) cross-subfamily pharmacological links invisible to sequence homology (e.g., STE kinase `PAK7` and CAMK kinase `AMPK α2` sharing 374 active ligands) (source: 13321_2016_Article_130.pdf).

## Limitations

- Inherits the **activity cliff** limitation of all 2D similarity methods (structurally similar pairs with large potency shifts) (source: 13321_2016_Article_130.pdf).
- Because the ChEMBL bioactivity matrix is sparse, many unconfirmed positive predictions are untested rather than proven negatives, so precision/FPR estimates on historical benchmarks are optimistic (source: 13321_2016_Article_130.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: The complete SEA algorithm (RDKit Atom Pair, Topological Torsion, Morgan, MACCS fingerprints + EVD background fitting + Taylor-expanded $P$-value for $z > 28$) is **100% offline-implementable in Python** (`RDKit` + `numpy`/`scipy`) using curated ChEMBL single-protein ligand sets ($\text{pChEMBL} \ge 5$) (source: 13321_2016_Article_130.pdf).
- **Scientific guardrails**: Use multi-voting across Atom Pair + Topological + Morgan fingerprints to tune Bio_V2's precision/recall operating point (e.g., 1–2 votes for broad Safety44 hazard discovery; 4–5 votes at $P \le 0.01$ for high-confidence off-target flags), and avoid SHED or overly coarse 2-point pharmacophore fingerprints in SEA (source: 13321_2016_Article_130.pdf).

## Related pages
- [[off-target-prediction-sea-and-safety44]]
- [[daina-2019-swisstargetprediction]]
- [[target-prediction-similarity-ml-2020]]
- [[bowes-2012-safety44-profiling]]
- [[chembl-bioactivity-curation]]
