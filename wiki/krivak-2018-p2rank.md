# Krivák & Hoksza (2018) — P2Rank: Machine Learning Based Tool for Rapid and Accurate Prediction of Ligand Binding Sites

**Summary**: Introduces `P2Rank`, a standalone, template-free, open-source Java/Groovy CLI tool and library that predicts ligand binding sites in under 1 second per protein by scoring local 3D chemical neighborhoods around Solvent Accessible Surface (SAS) points using a Random Forest classifier and clustering high-ligandability surface points.
**Category**: Pocket-Classification
**Sources**: 13321_2018_Article_285.pdf
**Last updated**: 2026-12-11

---

## Citation & Overview

- **Authors**: Radoslav Krivák and David Hoksza (Department of Software Engineering, Charles University, Prague, Czech Republic) (source: 13321_2018_Article_285.pdf).
- **Journal / Year**: *Journal of Cheminformatics*, 2018, 10:39, doi:10.1186/s13321-018-0285-8 (algorithm initially introduced in 2015 conference proceedings) (source: 13321_2018_Article_285.pdf).
- **Availability & Requirements**: MIT license; Groovy/Java binary and Java library requiring only JRE 8+ (Java 1.8), no external bioinformatics tools or structural/sequence databases; source at `http://github.com/rdk/p2rank`, datasets at `http://github.com/rdk/p2rank-datasets` (source: 13321_2018_Article_285.pdf).
- **CLI Usage & Outputs**: Single-command execution `prank predict -f protein.pdb` (handles single-chain and multi-chain complexes automatically, enabling detection of inter-chain/multimer binding sites). Outputs an ordered CSV of predicted pockets (center coordinates, scores, solvent-exposed protein atoms, constituent residues), optional PDB with labeled SAS points, optional PyMOL visualization script, and supports training custom Random Forest models on user datasets (source: 13321_2018_Article_285.pdf).

## Algorithm & Model Architecture

`P2Rank` is a **pocket-centric**, **template-free** machine learning method that predicts the intrinsic ligandability of local surface neighborhoods rather than memorizing templates or classifying residues directly (source: 13321_2018_Article_285.pdf):

1. **SAS point generation**: Evenly distributes points on the protein's Solvent Accessible Surface (SAS) using the double cubic lattice numerical algorithm (Eisenhaber et al., 1995) implemented in the CDK library (source: 13321_2018_Article_285.pdf).
2. **Feature extraction (35 numerical features per SAS point)**:
   - Computes physico-chemical property vectors for solvent-exposed protein atoms (source: 13321_2018_Article_285.pdf).
   - Projects nearby protein atomic properties within a **6 Å neighborhood** onto each SAS point using linear distance weighting $w(d) = 1 - d/6$ (source: 13321_2018_Article_285.pdf).
   - Computes direct neighborhood geometric/statistical features; the **single most important feature** is **protrusion**—the count of protein atoms within a **10 Å sphere** around the SAS point (a proxy for buriedness) (source: 13321_2018_Article_285.pdf).
3. **Random Forest classification**: Assigns a ligandability score $[0, 1]$ to each SAS point using a pre-trained Random Forest (**200 trees**, unlimited depth, **6 features** per split) (source: 13321_2018_Article_285.pdf).
4. **Clustering**: Groups high-ligandability SAS points into predicted pockets via **single-linkage clustering with a 3 Å cut-off** (source: 13321_2018_Article_285.pdf).
5. **Pocket ranking**: Ranks clusters by the **cumulative sum of squared ligandability scores** of all SAS points belonging to the pocket (source: 13321_2018_Article_285.pdf).
- *Design insight*: Preliminary experiments showed that classifying SAS points significantly outperformed classifying regular 3D grid points or protein atoms (source: 13321_2018_Article_285.pdf).

## Datasets & Evaluation Methodology

- **Training set (`CHEN11`)**: 251 non-redundant proteins (at most one representative per SCOP family) harboring 476 ligands; ligands from close PDB homologs were superimposed onto each structure to reduce false-negative ("unmarked") binding sites—since the authors conjecture **1/3 to 1/2 of true binding sites** are unannotated in raw PDB entries (source: 13321_2018_Article_285.pdf).
- **Development/validation set (`JOINED`)**: Union of `B48/U48`, `B210`, `DT198`, and `ASTEX` (85 proteins), used to tune cut-offs, protrusion radius, and Random Forest hyperparameters (source: 13321_2018_Article_285.pdf).
- **Unbiased test sets** (strictly disjunct from `CHEN11` and `JOINED`):
  - `COACH420`: 420 single-chain structures (avg. 2,179 atoms, avg. 1.2 true sites) containing drug targets and natural ligands (source: 13321_2018_Article_285.pdf).
  - `HOLO4K`: ~4,000 mostly multi-chain holo complexes directly from PDB (avg. 3,908 atoms, avg. 2.4 true sites) (source: 13321_2018_Article_285.pdf).
- **Criterion**: Ligand-centric **DCC (Distance from pocket Center to Closest ligand atom) $\le 4\text{ \AA}$**, evaluated at **Top-$n$** and **Top-$(n+2)$**, where $n$ is the number of biologically relevant ligands in the structure (filtered via custom filter / Binding MOAD) (source: 13321_2018_Article_285.pdf).

## Quantitative Benchmarks

### Predictive Accuracy (Table 3, DCC $\le 4\text{ \AA}$ Success Rate %)

| Method | COACH420 Top-$n$ | COACH420 Top-$(n+2)$ | HOLO4K Top-$n$ | HOLO4K Top-$(n+2)$ | Avg. Sites (COACH420 / HOLO4K) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **P2Rank** | **72.0** | **78.3** | **68.6** | **74.0** | 6.3 / 12.6 |
| P2Rank\[protrusion\] (1 feature) | 64.2 | 73.0 | 59.3 | 67.7 | — |
| Fpocket + PRANK (re-scored) | 63.6 | 76.5 | 62.0 | 71.0 | — |
| MetaPocket 2.0 (consensus, web) | 63.4 | 74.6 | 57.9 | 68.6 | 6.3 / 6.4 |
| Fpocket (geometric) | 56.4 | 68.9 | 52.4 | 63.1 | 14.6 / 27.0 |
| DeepSite (3D-CNN, web) | 56.4 | 63.4 | 45.6 | 48.2 | 3.2 / 2.8 |
| SiteHound (energetic) | 53.0 | 69.3 | 50.1 | 62.1 | 66.2 / 99.5 |

- Remarkably, even the single-feature geometric ablation (`P2Rank[protrusion]`) outperformed `Fpocket`, `SiteHound`, `DeepSite`, and `MetaPocket 2.0` (Top-$n$) on both datasets (source: 13321_2018_Article_285.pdf).
- `P2Rank` and `Fpocket` naturally scale the number of predicted pockets with protein size (single-chain `COACH420` vs. multimeric `HOLO4K`), whereas `MetaPocket 2.0` and `DeepSite` do not (source: 13321_2018_Article_285.pdf).

### Prediction Speed (Table 2, ~2,500-atom proteins on single 3.7 GHz CPU core)
- **Fpocket** (standalone): **0.2 ± 0.01 s** (source: 13321_2018_Article_285.pdf).
- **P2Rank** (standalone): **0.9 s** in batch mode (**6.8 ± 0.2 s** cold start due to JVM + model loading), multi-threaded with ~1 GB RAM footprint; 40,000 proteins take **< 12 h** on a single core vs. ~30 years for standalone `COACH` (source: 13321_2018_Article_285.pdf).
- **SiteHound** (standalone): 12 ± 0.5 s; **DeepSite** (web): 38 ± 0.03 s; **MetaPocket 2.0** (web): 2.8 ± 0.4 min; **FTSite / LISE** (web): 39 min; **COACH** (standalone): 6.4 ± 2 h; **COACH** (web): ~15 h (source: 13321_2018_Article_285.pdf).

## Key Limitations & Methodological Insights

- **No exact volumetric boundaries**: `P2Rank` outputs irregularly spaced SAS points rather than a volumetrically enclosed 3D cavity mesh; therefore it does not natively report exact pocket volumes or support volumetric overlap criteria (source: 13321_2018_Article_285.pdf).
- **No sequence conservation or energetic probes**: The 2018 default model relies purely on local structural/physicochemical features without evolutionary conservation or energetic probe grids (source: 13321_2018_Article_285.pdf).
- **No native druggability or functional-class label**: Outputs a ligandability score (capacity to bind a biologically relevant ligand), not a clinical druggability probability or orthosteric vs. allosteric label—though the authors highlight its template-free nature as particularly advantageous for predicting **novel allosteric sites** (source: 13321_2018_Article_285.pdf).
- **Dataset noise & leakage warning**: Because 1/3–1/2 of true sites are unannotated in raw PDB benchmarks, reported Top-1/Top-$n$ rates near or above **95%** on noisy datasets are suspicious and likely reflect data leakage, overfitting, or unexcluded query templates (source: 13321_2018_Article_285.pdf).

## Bio_V2 Implementation Notes

- **Runtime feasibility**: `P2Rank` is a lightweight, offline, cross-platform CLI binary (`prank predict -f protein.pdb`, MIT license, requires JRE 8+, ~1 GB RAM) running at < 1 s/protein in batch mode—making it the strongest primary ligand-binding-site detector for `Bio_V2`'s automated pipeline (source: 13321_2018_Article_285.pdf).
- **Scientific guardrails**:
  - **Pair with `fpocket` for volume/druggability**: Because `P2Rank` does not compute exact 3D pocket volumes or druggability probabilities, `Bio_V2` can either pair `P2Rank` pocket centers/residues with `fpocket` descriptors (`dpocket`) or use `P2Rank`'s built-in `PRANK` re-scoring mode on `fpocket` pockets (`Fpocket+PRANK` lifts COACH420 Top-$n$ from 56.4% to 63.6%) (source: 13321_2018_Article_285.pdf).
  - **Batch invocation**: Avoid spawning a fresh JVM per MD frame (6.8 s cold-start overhead); pass a `.ds` list file to `prank predict` to amortize JVM/model loading down to ~0.9 s/structure (source: 13321_2018_Article_285.pdf).
  - **Multi-chain preservation**: Feed full biological assemblies rather than split single chains so `P2Rank` captures inter-subunit/allosteric interface pockets (source: 13321_2018_Article_285.pdf).

## Related pages
- [[p2rank-pocket-detection]]
- [[binding-site-detection]]
- [[leguilloux-2009-fpocket]]
- [[fpocket-and-mdpocket]]
- [[pocket-druggability]]
- [[allosteric-site-prediction]]
- [[benchmarking-datasets]]
- [[protein-ligand-docking]]
