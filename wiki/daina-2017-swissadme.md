# Daina et al. (2017) — SwissADME: Pharmacokinetics, Drug-Likeness, and Medicinal Chemistry Friendliness

**Summary**: Presents SwissADME (`http://www.swissadme.ch`), a login-free web platform evaluating small molecules across physicochemical properties, 5 lipophilicity predictors (including physics-based iLOGP), 3 solubility models, BOILED-Egg passive HIA/BBB + P-gp efflux graphics, 6 balanced SVM classifiers (P-gp + 5 CYP isoforms), 6 drug-likeness rules, PAINS/Brenk alerts, and a ZINC-derived Synthetic Accessibility score.
**Category**: QSAR-ADMET
**Sources**: srep42717.pdf
**Last updated**: 2026-12-11

---

## Platform Architecture and Core Modules

SwissADME processes SMILES inputs (canonicalized with OpenBabel v2.3.0; kekulized, neutralized, and 3D-cleaned via ChemAxon JChem Web Services) in 1–5 seconds per drug-like molecule and integrates one-click interoperability with SwissTargetPrediction, SwissSimilarity, SwissDock, SwissBioisostere, and SwissParam (source: srep42717.pdf).

### 1. Bioavailability Radar (Oral Drug-Likeness)
Six axes define the optimal oral bioavailability "pink zone" (source: srep42717.pdf):
- **Lipophilicity (XLOGP3)**: $-0.7$ to $+5.0$ (note: Methods text on page 9 cites $-0.7$ to $+6.0$, whereas Fig. 3 caption specifies $-0.7$ to $+5.0$)
- **Size (MW)**: $150$ to $500\text{ g/mol}$
- **Polarity (TPSA, Ertl et al. including S & P)**: $20$ to $130\text{ \AA}^2$
- **Solubility ($\log S$, ESOL)**: $\le 6$ (i.e., not lower than $-6$ in $\log S$ units / $|\log S| \le 6$)
- **Saturation ($\text{Fraction } C_{sp^3}$)**: $\ge 0.25$
- **Flexibility**: $\le 9$ rotatable bonds

### 2. Lipophilicity ($\log P_{o/w}$) and Water Solubility ($\log S$)
- **5 Lipophilicity Predictors + Arithmetic Consensus**:
  1. **iLOGP**: In-house physics-based GB/SA solvation free-energy model (CHARMM GBMV2, Model 9 trained on 11,993 molecules: $r = 0.72$, $\text{MAE} = 0.89$, $\text{RMSE} = 1.14$, 5-fold $q^2_{\text{CV}} = 0.52$) (source: srep42717.pdf).
  2. **XLOGP3** (atomistic + knowledge-based corrections, v3.2.2) (source: srep42717.pdf).
  3. **WLOGP** (Wildman–Crippen purely atomistic fragmental method) (source: srep42717.pdf).
  4. **MLOGP** (Moriguchi topological linear model, 13 descriptors) (source: srep42717.pdf).
  5. **SILICOS-IT** (hybrid 27 fragments + 7 topological descriptors) (source: srep42717.pdf).
- **3 Solubility Models ($\log S$)** + qualitative scale (`insoluble < -10 < poorly < -6 < moderately < -4 < soluble < -2 < very < 0 < highly`):
  - **ESOL** (Delaney, using XLOGP3 instead of CLOGP; $R^2 = 0.69$), **Ali et al.** (Model 3 using XLOGP3 & TPSA; $R^2 = 0.81$), and **SILICOS-IT** (FILTER-IT; $R^2 = 0.75$) (source: srep42717.pdf).

### 3. Pharmacokinetics: BOILED-Egg, Skin Permeability, and Balanced SVM Classifiers
- **Skin permeability ($\log K_p$, cm/s)**: Potts & Guy linear QSPR ($R^2 = 0.67$) using MW and XLOGP3 (source: srep42717.pdf).
- **BOILED-Egg** (WLOGP vs. TPSA graphical classifier): Predicts passive **HIA** ("white", trained on 660 molecules; 10-fold $\text{ACC}_{\text{CV}} = 92\%$, $\text{MCC}_{\text{CV}} = 0.65$) and passive **BBB permeation** ("yolk", trained on 260 molecules; 10-fold $\text{ACC}_{\text{CV}} = 88\%$, $\text{MCC}_{\text{CV}} = 0.75$), overlaid with P-gp efflux color coding (blue dot = `PGP+`, red dot = `PGP-`) (source: srep42717.pdf).
- **6 Balanced RBF-Kernel SVM Models (`libSVM`)**: Trained exclusively on **50 global physicochemical descriptors** (deliberately omitting molecular fingerprints/graphs to reduce scaffold overfitting and improve generalization across chemical space), filtered for $>20\%$ non-zero variance, $\text{CV} \ge 3\%$, and collinearity pruning ($r > 0.9$ via F-score), with class balancing via Ward/RNN clustering (source: srep42717.pdf):

| Model | Train / Test ($n$) | 10-Fold $\text{ACC}_{\text{CV}}$ | 10-Fold $\text{AUC}_{\text{CV}}$ | External $\text{ACC}_{\text{ext}}$ | External $\text{AUC}_{\text{ext}}$ |
|---|---|---|---|---|---|
| **P-gp substrate** (Metrabase) | 1,033 / 415 | 0.72 | 0.77 | 0.89 | 0.94 |
| **CYP1A2 inhibitor** (Veith/PubChem) | 9,145 / 3,000 | 0.83 | 0.90 | 0.84 | 0.91 |
| **CYP2C19 inhibitor** | 9,272 / 3,000 | 0.80 | 0.86 | 0.80 | 0.87 |
| **CYP2C9 inhibitor** | 5,940 / 2,075 | 0.78 | 0.85 | 0.71 | 0.81 |
| **CYP2D6 inhibitor** | 3,664 / 1,068 | 0.79 | 0.85 | 0.81 | 0.87 |
| **CYP3A4 inhibitor** | 7,518 / 2,579 | 0.77 | 0.85 | 0.78 | 0.86 |

### 4. Drug-Likeness & Medicinal Chemistry Friendliness
- **5 Drug-likeness filters**: **Lipinski** (Pfizer, $\text{MLOGP} < 4.15$), **Ghose** (Amgen, WLOGP), **Veber** (GSK), **Egan** (Pharmacia, WLOGP), and **Muegge** (Bayer, XLOGP3), plus the **Abbott Bioavailability Score** (4 probability classes: 11%, 17%, 56%, 85% for $\ge 10\%$ rat oral bioavailability or Caco-2 permeability) (source: srep42717.pdf).
- **Structural Alerts & Lead-likeness**: **481 PAINS SMARTS** (Baell & Holloway, via Filter-it), **105 Brenk structural alerts**, and Teague et al. **lead-likeness** (using XLOGP3) (source: srep42717.pdf).
- **Synthetic Accessibility (SA) Score** (1 = very easy to 10 = very difficult): Open fragmental method based on 1024-bit OpenBabel FP2 bit occupancy frequencies across **12,782,590** immediately deliverable ZINC v12 compounds, modulated by Ertl & Schuffenhauer size/complexity penalties (chiral centers, spiro, bridged rings, macrocycles $> 8$ atoms). Benchmarked against medicinal chemist scores on Test Set 1 ($n=40$, 9 chemists: $\text{MAE}=0.63$, $\text{RMSE}=0.81$, $r=0.96$) and Test Set 2 ($n=114$, 4 chemists: $\text{MAE}=1.02$, $\text{RMSE}=1.33$, $r=0.62$) (source: srep42717.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: SwissADME itself is a **web-only tool** (no public REST API; ~1,560 s per 1,000 molecules in ADMETlab 3.0's benchmark), and its iLOGP backend depends on CHARMM. However, almost all core rules—WLOGP (`Crippen.MolLogP`), TPSA, ESOL, Ali solubility, BOILED-Egg coordinates, Lipinski/Ghose/Veber/Egan/Muegge, PAINS/Brenk SMARTS (`FilterCatalog`), and Ertl SA Score (`rdkit.Contrib.SA_Score`)—can be executed **100% offline in RDKit** in milliseconds (source: srep42717.pdf).
- **Scientific guardrails**:
  - SwissADME covers **0 toxicity endpoints** (beyond PAINS/Brenk structural alerts), so it must be paired with toxicity models (e.g., hERG, DILI, AMES, LD50) in `Bio_V2` (source: srep42717.pdf; gkae236.pdf).
  - BOILED-Egg evaluates **passive** diffusion only; active influx/efflux transporters beyond P-gp are not modeled (source: srep42717.pdf).
  - Notice SwissADME's design choice to omit fingerprints in CYP/P-gp SVMs to limit scaffold overfitting—an important counterpoint to pure fingerprint/GNN models when evaluating novel scaffolds (source: srep42717.pdf).

## Related pages
- [[admet-prediction-platforms]]
- [[pires-2015-pkcsm]]
- [[admetlab-3-2024]]
- [[chemical-screening-artifacts]]
- [[qsar-modeling-and-oecd-principles]]
