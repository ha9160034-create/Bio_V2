# AlloPred: Prediction of Allosteric Pockets Using Normal Mode Perturbation Analysis

**Summary**: Summary of Greener & Sternberg (*BMC Bioinformatics*, 2015), introducing AlloPred—an SVM-based allosteric pocket predictor that combines Fpocket geometric/physicochemical descriptors with elastic network model (ENM) normal mode perturbation effects measured at the active site.
**Category**: Pocket-Classification
**Sources**: `12859_2015_Article_771.pdf`
**Last updated**: 2026-12-11

---

## Citation & Overview

- **Authors**: Joe G. Greener and Michael J. E. Sternberg (Centre for Integrative Systems Biology and Bioinformatics, Imperial College London) (source: 12859_2015_Article_771.pdf).
- **Publication**: *BMC Bioinformatics* (2015) 16:335 (`doi:10.1186/s12859-015-0771-1`) (source: 12859_2015_Article_771.pdf).
- **Availability**: Web server (`http://www.sbg.bio.ic.ac.uk/allopred/home`), standalone Python source code, and dataset files; web backend built with Django + SQLite + JSmol + Bootstrap (source: 12859_2015_Article_771.pdf).
- **Core Idea**: Models effector binding at a candidate pocket by stiffening harmonic springs in a C-alpha elastic network model (ENM) for all pairs involving pocket residues, quantifies the resulting perturbation in normal mode displacements at the known active site, and combines these dynamic coupling features with Fpocket descriptors in an RBF-kernel SVM (source: 12859_2015_Article_771.pdf).

## Dataset & Pocket Generation

- **Benchmark source**: Derived from the **ASBench Core-Diversity set** (147 structurally diverse allosteric sites across 127 proteins), with active-site annotations supplemented from UniProt and the Catalytic Site Atlas (CSA) (source: 12859_2015_Article_771.pdf).
- **Filtering**: Retained only the chain(s) containing the active and allosteric sites (plus linking chains). Seven proteins were removed because the PDB lacked the active site and one failed Fpocket execution, yielding **119 proteins** randomly split into **79 training** and **40 test** proteins (source: 12859_2015_Article_771.pdf).
- **Pocket detection**: Run with **Fpocket v2.0** using default parameters, generating **2,201 pockets** across 119 proteins (average **18.5 pockets/protein**, covering an average of **41%** of protein residues) (source: 12859_2015_Article_771.pdf).
- **Labeling**: **389 pockets (18%, average 3.3/protein)** contained at least one allosteric modulator-binding residue and were labeled positive (average 4.3 allosteric residues per positive pocket; on average 86% of allosteric binding residues fell inside Fpocket pockets; all but 5 proteins had at least one allosteric residue captured) (source: 12859_2015_Article_771.pdf).

## Normal Mode Perturbation Algorithm

1. **Elastic Network Model (ENM)**: Built on C-alpha atoms using **ProDy** in Python, with potential energy $V = \sum_{r_{ij}^0 < R_c, i<j} k (r_{ij} - r_{ij}^0)^2$, where baseline spring constant $k = 1\text{ kcal mol}^{-1}\text{ \AA}^{-2}$ and cutoff distance $R_c = 15\text{ \AA}$ (source: 12859_2015_Article_771.pdf).
2. **Pocket Stiffening Perturbation**: For each candidate pocket, the normal modes are recalculated with $k$ increased to **$1.5\text{ kcal mol}^{-1}\text{ \AA}^{-2}$** ($1.5\times$ baseline, selected after testing $1.2\text{--}2.5\text{ kcal mol}^{-1}\text{ \AA}^{-2}$) for any atom pair $(i, j)$ containing at least one residue in that pocket. Active-site residues are excluded from stiffening to prevent direct perturbation of the readout site (source: 12859_2015_Article_771.pdf).
3. **Active-Site Displacement Metric ($v_i$)**: For each normal mode $i$, the perturbation effect at the active site ($N_a$ residues) is:
   $$v_i = \frac{1}{N_a} \sum_{j=1}^{N_a} \|p_j - u_j\|$$
   where $p_j$ and $u_j$ are perturbed and unperturbed displacements of active-site residue $j$ (source: 12859_2015_Article_771.pdf).
4. **Frequency-Weighted Mode Aggregation ($C_m$ and $E_m$)**:
   - $C_m = \sum_{i=1}^{m} \frac{v_i}{\omega_i}$, where $\omega_i = \sqrt{E_i}$ is the mode frequency, emphasizing low-frequency global modes across $m \in \{20, 50, 100, 200, \text{all}\}$ (source: 12859_2015_Article_771.pdf).
   - Size-normalized per-residue effect: $E_m = \frac{C_m}{N_p}$, where $N_p$ is the number of residues in the perturbed pocket (source: 12859_2015_Article_771.pdf).

## Feature Selection & SVM Model

- **Initial feature pool (65 features)**: $C_m$ and $E_m$ ($m = 20, 50, 100, 200, \text{all}$), 20 Fpocket descriptors (rank, score, druggability score, number of alpha spheres, total/polar/apolar SASA, volume, mean local hydrophobic density, mean alpha sphere radius, mean alpha sphere solvent accessibility, apolar alpha sphere proportion, hydrophobicity/volume/polarity/charge scores, proportion of polar atoms, alpha sphere density, center-of-mass to alpha-sphere max distance, flexibility), distance to active site (centroid-to-centroid), pocket residue count, and total pocket count—each represented as both globally normalized (**raw**) and per-protein 0–1 scaled (**ranked**) values (except total pocket count) (source: 12859_2015_Article_771.pdf).
- **Feature selection**: Ranked in **Weka** using the `ChiSquared` attribute evaluator and `Ranker` search; only the **top 7 features** were retained (in descending order of descriptive power) (source: 12859_2015_Article_771.pdf):
  1. Number of alpha spheres (raw)
  2. $E_{200}$ (ranked)
  3. Fpocket score (raw)
  4. $E_{\text{all}}$ (ranked)
  5. Distance to active site (raw)
  6. Pocket size (raw)
  7. Fpocket rank (raw)
- **Classifier**: **SVM-Light** with a Gaussian (RBF) kernel, positive-class error cost factor $= 6.19$ (negative-to-positive ratio in training set), and leave-one-protein-out grid search over $C \in \{0.01, 0.1, 1, 10\}$ and $\gamma \in \{10^{-3}, 10^{-4}, 10^{-5}\}$, selecting **$C = 1, \gamma = 10^{-4}$** (source: 12859_2015_Article_771.pdf).

## Quantitative Benchmark Results

Evaluated on the 40-protein held-out test set (where 18% of pockets are allosteric) (source: 12859_2015_Article_771.pdf):

| Method | Top-1 Correct (out of 40) | Top-2 Correct (out of 40) | Notes |
|---|---|---|---|
| **AlloPred** | **23 / 40 (57.5%)** | **28 / 40 (70.0%)** | 20 random 79/40 splits averaged **23.6 / 40 (59.0%)** Top-1; made 4 unique correct predictions missed by AlloSite and PARS (source: 12859_2015_Article_771.pdf) |
| **AlloSite** | 21 / 40 (52.5%) | — | Uses Fpocket features alone; every AlloSite top prediction matched Fpocket's #1 pocket (source: 12859_2015_Article_771.pdf) |
| **PARS** | 10 / 40 (25.0%) | — | Predicts single points (counted correct if within 10 Å of an allosteric modulator atom) using flexibility + structural conservation (source: 12859_2015_Article_771.pdf) |

- **Speed**: Analyzes a ~400-residue protein (~15 pockets) in **< 5 minutes** on the web server, and faster in standalone local mode (source: 12859_2015_Article_771.pdf).

## Limitations

- **Active-site prerequisite**: Requires prior knowledge of the active-site residues (manually provided or retrieved from CSA) to measure perturbation impact $v_i$ and distance to active site (source: 12859_2015_Article_771.pdf).
- **Mechanistic scope**: Coarse-grained C-alpha ENM stiffening cannot capture allosteric mechanisms driven by oligomeric rigid-body reorganization (e.g., hemoglobin cooperativity), pure side-chain dynamics, local unfolding, or intrinsically disordered proteins (IDPs) (source: 12859_2015_Article_771.pdf).
- **No pathway output**: Measures endpoint coupling at the active site but does not trace the residue-level signal propagation pathway (source: 12859_2015_Article_771.pdf).

## Bio_V2 Implementation Notes

- **Runtime feasibility**: Can be reproduced **100% offline in Python** using `fpocket` (CLI binary) + `ProDy` (for C-alpha ENM Hessian diagonalization and pocket spring stiffening $k = 1.0 \to 1.5\text{ kcal mol}^{-1}\text{ \AA}^{-2}$, $R_c = 15\text{ \AA}$) + `scikit-learn` RBF-SVM (`C=1`, `gamma=1e-4`, `class_weight` matching negative/positive ratio) (source: 12859_2015_Article_771.pdf).
- **Scientific guardrails**:
  - Always gate AlloPred-style NMA perturbation behind an active-site annotation step (e.g., [[active-site-classification-mcsa]] or UniProt active-site lookup); if no active site is known, fall back to active-site-agnostic predictors such as PASSer (source: 12859_2015_Article_771.pdf).
  - Do not trust C-alpha ENM perturbation scores for oligomeric cooperativity targets (e.g., hemoglobin) or disordered regions; flag multi-chain assemblies and IDPs for full-atom MD or ensemble analysis (source: 12859_2015_Article_771.pdf).
  - Because AlloPred lacks evolutionary conservation features, it can discover non-conserved or synthetic allosteric sites and provides complementary signal when combined with Fpocket-only or conservation-based predictors (source: 12859_2015_Article_771.pdf).

## Related pages

- [[allosteric-site-prediction]]
- [[fpocket-and-mdpocket]]
- [[active-site-classification-mcsa]]
- [[cryptic-and-allosteric-pockets]]
- [[binding-site-detection]]
- [[pocket-druggability]]
- [[benchmarking-datasets]]
- [[molecular-dynamics-simulation]]
