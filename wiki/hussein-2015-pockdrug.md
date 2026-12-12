# Hussein et al. (2015) — PockDrug-Server: Predicting Pocket Druggability on Holo and Apo Proteins

**Summary**: Introduces `PockDrug-Server`, a web server wrapping the 7-model consensus Linear Discriminant Analysis (LDA) `PockDrug` druggability predictor that remains accurate across diverse holo and apo pocket estimation methods (`prox4`, `prox5.5`, `fpocket`, `DoGSite`) and reports both mean druggability probability and cross-model standard deviation.
**Category**: Pocket-Classification
**Sources**: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf
**Last updated**: 2026-12-11

---

## Citation & Overview

- **Authors**: Hiba Abi Hussein (equal first author), Alexandre Borrel (equal first author), Colette Geneix, Michel Petitjean, Leslie Regad, and Anne-Claude Camproux (corresponding author; INSERM UMRS-973, MTi, Université Paris Diderot) (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).
- **Journal / Year**: *Nucleic Acids Research*, 2015, Vol. 43, Web Server issue, pp. W436–W442, doi:10.1093/nar/gkv462 (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).
- **Availability**: Public web server at `http://pockdrug.rpbs.univ-paris-diderot.fr` (pre-computed across the entire RCSB PDB for `prox4` and `fpocket`, with monthly automatic updates) (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).
- **Core Problem Addressed**: Prior druggability predictors (`DrugPred`, Desaphy's model, `fpocket` druggability score, `SiteMap`, `DoGSiteScorer`) were tightly coupled to a single pocket-definition algorithm, causing performance degradation when pocket boundaries change—especially on **apo** structures where ligand proximity cannot be used (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).

## Model Construction & Descriptors

The underlying `PockDrug` model (originally developed in Borrel et al., *J. Chem. Inf. Model.* 2015) was built in three statistical steps (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf):
1. **Descriptor selection & LDA training**: Optimized Linear Discriminant Analysis (LDA) models via cross-validation from a pool of **52 geometrical and physicochemical descriptors** on the `NRDLD` training split estimated by `fpocket` (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).
2. **Cross-method stability filtering**: Selected the **7 most stable and efficient LDA models** on the independent `NRDLD` test set across four pocket estimation methods: ligand-proximity `prox4` (atoms within 4 Å of ligand), `prox5.5` (within 5.5 Å), `fpocket`, and `DoGSite` (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).
3. **Consensus prediction with uncertainty**: Averages the 7 models' probabilities to produce a **druggability probability** $P \in [0, 1]$ and its **standard deviation (SD)** across the 7 models (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).
- **Key descriptor families**: The 7 consensus models combine **hydrophobicity** and **pocket volume** descriptors, complemented by **aromaticity** or **hydroxyl-group pocket composition** (17 descriptors are computed in `PockDrug-Server`, with 6 displayed in the summary table) (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).
- **Backend dependencies**: Python, Bash, R (LDA models), `fpocket`, `RADI` (Petitjean), `NACCESS v2.1.1`, `Open Babel`, and Jmol for 3D visualization (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).

## Druggability Thresholds & Size Guardrails

- **Classification cutoff**: A pocket with average druggability probability **$> 0.5$** is classified as **druggable** (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).
- **Class separation on NRDLD**: Druggable pockets average **$0.87 \pm 0.15$** vs. **$0.18 \pm 0.15$** for less-druggable pockets across all four pocket estimation methods (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).
- **Pocket residue-count guardrails** (built directly into the server's two-table output):
  - **$\ge 14$ residues**: Large enough to bind a drug-like ligand; druggability probability can be interpreted directly (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).
  - **10–13 residues**: Flagged in grey for careful inspection—corresponds to only ~10% of NRDLD and Perola druggable pockets and may represent either very small druggable pockets or **decoy pockets** (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).
  - **$< 10$ residues**: Too small to be considered genuine drug-binding pockets (marked in grey italic with `°`), consistent with Gao & Skolnick (2013) (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).

## Datasets & Quantitative Benchmarks

### Datasets
- **NRDLD** (Non-Redundant dataset of Druggable and Less Druggable binding sites, Krasowski et al.): **113 non-redundant complexes** ($< 60\%$ pairwise sequence identity): **71 druggable** (non-covalently binding orally bioavailable drug-like molecules, excluding prodrugs) and **42 less-druggable** pockets (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).
- **Apo139** (from Druggable Cavity Directory, DCD, Schmidtke et al.): **139 apo protein structures** with matched holo equivalents, of which **132 are druggable** (7 less-druggable) (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).

### NRDLD Independent Test Set Performance (across `prox4`, `prox5.5`, `fpocket`, `DoGSite`)
- **Accuracy**: **$> 83\%$ up to $94.6\%$** across all four pocket estimation methods (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).
- **MCC**: **$> 0.650$ up to $0.885$** across all four estimation methods (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).
- Outperformed ligand-independent models (`fpocket` druggability score and `DoGSiteScorer`) by **at least +10 percentage points in accuracy** and **+0.2 in MCC** on identically estimated test pockets (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).

### Apo139 Benchmark (Table 1)

| Druggability Model | Pocket Method | Accuracy (%) | Sensitivity (%) | Specificity (%) | MCC |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **PockDrug** | `fpocket` | 91.4 | 92.4 | 71.4 | 0.450 |
| **PockDrug** | `DoGSite` | **93.5** | **94.7** | 71.4 | **0.515** |
| **fpocket score** | `fpocket` | 47.5 | 44.7 | **100.0** | 0.198 |
| **DoGSiteScorer** | `DoGSite` | 79.1 | 78.8 | 85.7 | 0.328 |

- On `Apo139`, `PockDrug` averaged **92.5% accuracy** and **0.48 MCC**, improving accuracy by **$> 20$ percentage points** and MCC by **$> 0.20$** over `fpocket` score and `DoGSiteScorer` on identically estimated apo pockets (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).

### Case Study: Acetylcholinesterase (AChE, PDB `1EVE`, 534 residues, unseen in training)
- **E20 (Aricept / donepezil) active site**: `PockDrug-Server` consistently scored it as highly druggable across all four estimation methods—**$0.98 \pm 0.01$** (`DoGSite`), **$0.95 \pm 0.06$** (`prox4`), **$0.97 \pm 0.02$** (`prox5.5`), and **$0.86 \pm 0.04$** (`fpocket`, pocket `P0`)—whereas `DoGSiteScorer` gave an ambiguous **0.56** ("potentially/difficult druggable") (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).
- **Secondary / co-ligand sites**: Out of 16 `fpocket` cavities, 5 additional pockets scored $> 0.63$; a secondary N-acetyl-D-glucosamine (`NAG2`) pocket scored **$0.64 \pm 0.10$** (`prox4`) and **$0.70 \pm 0.02$** (`fpocket`) (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).
- **Runtime**: ~50 s for 1EVE (~1 minute typical for a medium-sized protein via the web server) (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).

## Bio_V2 Implementation Notes

- **Runtime feasibility**: `PockDrug-Server` is an **external web server** (no standalone pip/CLI distribution released in this paper; relies internally on `NACCESS v2.1.1`, `RADI`, `Open Babel`, `fpocket`, and R LDA scripts). For offline `Bio_V2` execution, either re-implement the published 7-model LDA descriptor pipeline using open-source SASA/geometry tools (`FreeSASA`/`MDTraj` + `RDKit` + `fpocket`) or use modern open-source offline druggability models (e.g., `PocketBagger`, `fpocket` druggability score with calibrated thresholds) (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).
- **Scientific guardrails**:
  - **Enforce residue-count filters in Bio_V2**: Adopt `PockDrug`'s validated size tiers—flag pockets with **$< 10$ residues** as non-druggable decoys and require manual/confidence review for **10–13 residues** ($\ge 14$ residues for standard interpretation) (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).
  - **Beware `Apo139` class imbalance**: `Apo139` contains 132 druggable vs. only 7 less-druggable pockets; high accuracy (91–93%) is driven heavily by sensitivity, while specificity is 71.4% (2/7 false positives) (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).
  - **Boundary-robustness principle**: Always report an uncertainty estimate (ensemble SD) alongside druggability probability when pocket boundaries come from automated apo detectors (`fpocket`, `P2Rank`) (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf).

## Related pages
- [[pocket-druggability]]
- [[pocketbagger-2026-druggability]]
- [[leguilloux-2009-fpocket]]
- [[fpocket-and-mdpocket]]
- [[binding-site-detection]]
- [[benchmarking-datasets]]
- [[protein-ligand-docking]]
