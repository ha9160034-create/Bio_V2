# Pires et al. (2015) — pkCSM: Predicting Small-Molecule Pharmacokinetic and Toxicity Properties Using Graph-Based Signatures

**Summary**: Introduces pkCSM, a freely accessible web server implementing 30 ADMET predictive models (14 regression, 16 binary classification) trained on RDKit physicochemical/toxicophore features combined with Cutoff Scanning distance-based molecular graph signatures.
**Category**: QSAR-ADMET
**Sources**: jm5b00104.pdf
**Last updated**: 2026-12-11

---

## Feature Representation: Graph-Based Signatures

pkCSM encodes each small molecule using two complementary descriptor sets computed with RDKit and a molecular graph representation (atoms as nodes, covalent bonds as unit-weight edges) (source: jm5b00104.pdf):

1. **General Molecular Properties**:
   - **Toxicophore fingerprint**: SMARTS substructure matching derived from Kazius et al. (2005) mutagenicity alerts (source: jm5b00104.pdf).
   - **Atomic pharmacophore frequency counts**: 6 non-exclusive pharmacophore classes—**hydrophobic, aromatic, hydrogen bond acceptor, hydrogen bond donor, positive ionizable, and negative ionizable** (source: jm5b00104.pdf).
   - **Physicochemical properties**: $\log P$, molecular weight, surface area, rotatable bonds, etc. (source: jm5b00104.pdf).
2. **Distance-Based Graph Signatures (Cutoff Scanning)**:
   - Adapts the Cutoff Scanning Matrix (CSM) algorithm to small molecules by computing all-pairs shortest path distances (in number of covalent bonds) using **Johnson's algorithm** (source: jm5b00104.pdf).
   - Summarizes the cumulative distribution of atom pairs (categorized by pharmacophore type) within distance cutoffs into a fixed-length signature vector (source: jm5b00104.pdf).

## 30 ADMET Predictors and Benchmark Performance

pkCSM covers **5 ADMET classes**: Absorption (7 models), Distribution (4), Metabolism (7), Excretion (2), and Toxicity (10)—comprising **14 quantitative regression models** and **16 binary classification models** trained on datasets up to >10,000 compounds (rat acute toxicity) and up to 18,000 compounds (metabolism classifiers) (source: jm5b00104.pdf).

### Regression Models (14 Endpoints)
Performance is reported as full dataset $R^2$ / $R^2$ after removing the worst 10% prediction-error outliers (source: jm5b00104.pdf):

| Endpoint | pkCSM Std Error (Full / -10%) | pkCSM $R^2$ (Full / -10%) | Reference Benchmark ($R^2$) |
|---|---|---|---|
| **Water solubility** | 0.692 / 0.497 | **0.943 / 0.967** | admetSAR (0.810) |
| **Caco-2 permeability** | 0.605 / 0.466 | **0.733 / 0.828** | admetSAR (0.564) |
| **Human intestinal absorption** | 12.80 / 9.51 | 0.846 / 0.902 | Hou et al. (0.890) |
| **Skin permeability** | 0.758 / 0.539 | 0.683 / 0.801 | Alves et al. (0.720 at 0.77 coverage) |
| **VDss (steady-state)** | 1.104 / 0.803 | 0.637 / 0.706 | Berellini et al. (0.613) |
| **Fraction unbound (human, $F_u$)** | 0.248 / 0.189 | 0.693 / 0.824 | Del Amo et al. (0.737) |
| **BBB permeability** | 0.379 / 0.287 | 0.807 / 0.862 | Suenderhauf et al. (0.900) |
| **CNS permeability** | 0.825 / 0.665 | 0.690 / 0.794 | — |
| **Total clearance** | 0.300 / 0.245 | 0.600 / 0.755 | Yap et al. (0.636) |
| **MRTD (human)** | 0.885 / 0.641 | 0.633 / 0.741 | Liu et al. (0.790) |
| **Oral rat acute toxicity ($\text{LD}_{50}$)** | 0.683 / 0.470 | **0.663 / 0.779** | admetSAR (0.613) |
| **Oral rat chronic toxicity (LOAEL)** | 0.744 / 0.591 | **0.683 / 0.776** | Mazzatorta et al. (0.500) |
| ***T. pyriformis* toxicity** | 0.535 / 0.349 | **0.855 / 0.933** | admetSAR (0.761) |
| **Flathead minnow toxicity ($\text{LC}_{50}$)** | 0.836 / 0.587 | **0.743 / 0.853** | admetSAR (0.574) |

### Classification Models (16 Endpoints)
Evaluated by overall accuracy ($Q$) and ROC-AUC (source: jm5b00104.pdf):

| Endpoint | pkCSM $Q$ | pkCSM AUC | Reference Benchmark (AUC / $Q$) |
|---|---|---|---|
| **P-gp substrate** | 0.780 | 0.814 | admetSAR (0.768 / 0.735) |
| **P-gp inhibitor I** | 0.844 | **0.906** | admetSAR (0.853 / 0.786) |
| **P-gp inhibitor II** | 0.898 | **0.948** | admetSAR (0.922 / 0.866) |
| **CYP1A2 inhibitor** | 0.802 | **0.876** | admetSAR (0.815) |
| **CYP2C19 inhibitor** | 0.808 | **0.879** | admetSAR (0.805) |
| **CYP2C9 inhibitor** | 0.807 | **0.868** | admetSAR (0.802) |
| **CYP2D6 inhibitor** | 0.853 | 0.843 | admetSAR (0.855) |
| **CYP3A4 inhibitor** | 0.780 | 0.847 | admetSAR (0.848 / 0.645) |
| **CYP2D6 substrate** | 0.766 | 0.787 | admetSAR (0.759) |
| **CYP3A4 substrate** | 0.656 | 0.676 | admetSAR (0.638) |
| **hERG I inhibitor** | 0.853 | 0.881 | admetSAR (0.820 / 0.870) |
| **hERG II inhibitor** | 0.813 | 0.876 | admetSAR (0.849 / 0.784) |
| **Renal OCT2 substrate** | 0.797 | 0.810 | admetSAR (0.807 / 0.795) |
| **AMES mutagenicity** | 0.838 | 0.909 | admetSAR (0.908 / 0.851); ToxTree ($Q=0.758$) |
| **Hepatotoxicity** | 0.658 | 0.687 | Fourches et al. ($Q=0.639$) |
| **Skin sensitization** | 0.810 | 0.850 | Alves et al. (AUC 0.820) |

pkCSM showed statistically significant improvements over previous benchmarks on 11 endpoints (water solubility, Caco-2, rat acute/chronic, *T. pyriformis*, minnow toxicity, P-gp inhibitors I/II, CYP1A2, CYP2C19, and CYP2C9 inhibitors) (source: jm5b00104.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: The official pkCSM platform is an **external web server** (no open-source model weights released); however, its underlying **Cutoff Scanning graph signature** (RDKit pharmacophore typing + Johnson's shortest-path distance histograms + Kazius SMARTS toxicophores + RDKit descriptors) can be re-implemented cleanly offline in Python (`rdkit` + `networkx`/`scipy`) and trained on open TDC/ChEMBL datasets (source: jm5b00104.pdf).
- **Scientific guardrails**:
  - Beware of interpreting pkCSM's "-10% outlier removed" $R^2$ metrics as expected prospective performance—always inspect the **full-dataset** metrics (e.g., hepatotoxicity AUC = 0.687, CYP3A4 substrate AUC = 0.676, total clearance $R^2 = 0.600$) (source: jm5b00104.pdf).
  - pkCSM does not report an explicit per-prediction Applicability Domain score or calibrated uncertainty interval in the published paper; pair it with local AD/Tanimoto checks and newer platforms like [[admetlab-3-2024]] (source: jm5b00104.pdf).

## Related pages
- [[admet-prediction-platforms]]
- [[daina-2017-swissadme]]
- [[admetlab-3-2024]]
- [[applicability-domain-and-splitting]]
- [[qsar-modeling-and-oecd-principles]]
