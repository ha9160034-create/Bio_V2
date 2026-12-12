# Le Guilloux et al. (2009) — Fpocket: An Open Source Platform for Ligand Pocket Detection

**Summary**: Introduces `fpocket` 1.0, an open-source C package based on Voronoi tessellation (`Qhull`) and alpha-sphere clustering for rapid ligand-binding pocket detection, along with `tpocket` for large-scale benchmarking and `dpocket` for pocket descriptor extraction.
**Category**: Pocket-Classification
**Sources**: Fpocket An open source platform for ligand pocket detection.pdf
**Last updated**: 2026-12-11

---

## Citation & Overview

- **Authors**: Vincent Le Guilloux (equal contributor), Peter Schmidtke (equal contributor), and Pierre Tufféry (corresponding author) (source: Fpocket An open source platform for ligand pocket detection.pdf).
- **Journal / Year**: *BMC Bioinformatics*, 2009, 10:168, doi:10.1186/1471-2105-10-168 (source: Fpocket An open source platform for ligand pocket detection.pdf).
- **License & Implementation**: Written in C on top of `Qhull` (`qvoronoi`), freely available under the GNU GPL license at `http://fpocket.sourceforge.net` (source: Fpocket An open source platform for ligand pocket detection.pdf).
- **Core Package Suite**:
  1. `fpocket` (**Finding pockets**): Identifies and ranks candidate pockets from single or batch PDB structures (source: Fpocket An open source platform for ligand pocket detection.pdf).
  2. `tpocket` (**Testing pockets**): Benchmarks pocket detection and custom scoring functions on collections of apo/holo protein–ligand complexes (requires pre-superimposed apo/holo pairs and 3-letter ligand residue codes); verified against an independent MOE SVL script with identical results (source: Fpocket An open source platform for ligand pocket detection.pdf).
  3. `dpocket` (**Describing pockets**): Extracts atom-, residue-, alpha-sphere-, and volume-based descriptors across collections of co-crystallized complexes (outputs separate files for ligand-adjacent alpha spheres, correctly identified pockets, and other detected pockets) (source: Fpocket An open source platform for ligand pocket detection.pdf).

## Algorithm & Default Parameters

### 1. Voronoi Tessellation & Alpha-Sphere Detection
- **Alpha sphere definition**: A sphere contacting exactly four protein heavy atoms on its boundary and containing no internal atoms; its center is a Voronoi vertex computed by `Qhull` (`qvoronoi`) (source: Fpocket An open source platform for ligand pocket detection.pdf).
- **Input filtering**: Hydrogen atoms and most `HETATM` records (solvent, ligands) are discarded by default, while structurally/biologically important cofactors (e.g., hemes, zinc) are retained via an internal cofactor list (source: Fpocket An open source platform for ligand pocket detection.pdf).
- **Radius filtering**: Small spheres lie buried inside the protein core and large spheres lie at the exterior; intermediate radii capture clefts and cavities. Standard radius bounds are **min = 3.0 Å**, **max = 6.0 Å** (source: Fpocket An open source platform for ligand pocket detection.pdf).
- **Polarity typing**:
  - **Apolar (`APOL`)** alpha sphere: contacts at least 3 atoms with electronegativity $< 2.8$ (typically C and S) (source: Fpocket An open source platform for ligand pocket detection.pdf).
  - **Polar (`POL`)** alpha sphere: contacts 2 or more polar atoms (typically O or N) (source: Fpocket An open source platform for ligand pocket detection.pdf).

### 2. Three-Stage Alpha-Sphere Clustering & Pruning
Parameters were semi-combinatorially/empirically optimized on a non-redundant (50% sequence identity via PDB `blastclust`) manually curated subset of 307 proteins derived from An et al. (2005) (source: Fpocket An open source platform for ligand pocket detection.pdf):
1. **Rough segmentation (Step 1)**: Groups Qhull-connected Voronoi vertices within connection distance 1 = **1.73 Å**; single-sphere clusters are removed and cluster barycenters are computed (source: Fpocket An open source platform for ligand pocket detection.pdf).
2. **Barycenter aggregation (Step 2)**: Merges small clusters whose centers of mass lie within connection distance 2 = **2.5 Å** (source: Fpocket An open source platform for ligand pocket detection.pdf).
3. **Multiple-linkage fine clustering (Step 3)**: Merges two clusters if sufficient alpha spheres from one lie within connection distance 3 = **4.0 Å** of alpha spheres in the other (source: Fpocket An open source platform for ligand pocket detection.pdf).
4. **Pocket pruning**: Removes clusters with fewer than **35 alpha spheres** (default minimum). A minimum apolar-sphere ratio filter is exposed to users but was not used in the 1.0 benchmark study (source: Fpocket An open source platform for ligand pocket detection.pdf).

### 3. Pocket Ranking (PLS Scoring Function)
- `fpocket` 1.0 uses a 3-component Partial Least Squares (PLS) scoring function trained on `dpocket` descriptors with **ligand coverage** as the dependent variable (source: Fpocket An open source platform for ligand pocket detection.pdf).
- **Five descriptors** (with normalized descriptors scaled to $[0, 1]$ per protein):
  1. Normalized number of alpha spheres.
  2. Normalized mean local hydrophobic density.
  3. Normalized proportion of apolar alpha spheres.
  4. Polarity score (sum of binary residue polarity: 1 for polar, 0 for non-polar).
  5. Alpha-sphere density (mean pairwise distance among all alpha spheres in the pocket) (source: Fpocket An open source platform for ligand pocket detection.pdf).
- **Important scope note**: The authors explicitly state that the `fpocket` 1.0 ranking score reflects putative capacity to bind a small molecule (drug-like, sugar, cofactor, or coactivator), **not druggability** (source: Fpocket An open source platform for ligand pocket detection.pdf).

### 4. Outputs
- Combined PDB containing retained protein atoms plus alpha-sphere centers as `HETATM` records with residue name `STP` (SiTePoint), residue number = pocket rank, and atom type `APOL` or `POL` (source: Fpocket An open source platform for ligand pocket detection.pdf).
- PQR file containing alpha-sphere centers and radii, per-pocket PDB/PQR files, pocket statistics text file, and PyMOL/VMD visualization scripts (source: Fpocket An open source platform for ligand pocket detection.pdf).

## Evaluation Criteria & Benchmark Results

### Identification Criteria
- **PocketPicker Criterion (PPc)**: Pocket geometric center is within **4 Å** of any ligand atom (source: Fpocket An open source platform for ligand pocket detection.pdf).
- **Mutual Overlap Criterion (MOc)**: Introduced to overcome PPc failures on tiny non-overlapping clusters (e.g., PDB `1esa`) and very large/non-globular pockets where the ligand sits off-center (e.g., PDB `1w1p`, or Astex pockets with 116–281 atoms vs. dataset mean 91 atoms). A pocket succeeds if **$\ge 50\%$ of ligand atoms lie within 3 Å of at least one alpha sphere** AND **$\ge 20\%$ of pocket alpha spheres lie within 3 Å of the ligand** (source: Fpocket An open source platform for ligand pocket detection.pdf).

### Quantitative Benchmarks (Table 1)
Success rates (%) using PPc (with MOc in parentheses for `fpocket`) across three datasets: PocketPicker (48 apo/holo pairs), Cheng et al. (20 non-redundant pharmaceutical targets), and Astex Diverse Set (82 filtered high-resolution drug-like complexes) (source: Fpocket An open source platform for ligand pocket detection.pdf):

| Dataset | Algorithm | Rank 1 Unbound | Rank 1 Bound | Rank 3 Unbound | Rank 3 Bound |
| :--- | :--- | :---: | :---: | :---: | :---: |
| PocketPicker (48) | **Fpocket** | 69 (67) | **83** (85) | **94** (92) | **92** (92) |
| PocketPicker (48) | PocketPicker | 69 | 72 | 85 | 85 |
| PocketPicker (48) | LIGSITE(CSC) | **71** | 79 | — | — |
| PocketPicker (48) | LIGSITE(CS) | 60 | 69 | 77 | 87 |
| PocketPicker (48) | LIGSITE | 58 | 69 | 75 | 87 |
| PocketPicker (48) | CAST | 58 | 67 | 75 | 83 |
| PocketPicker (48) | PASS | 60 | 63 | 71 | 81 |
| PocketPicker (48) | SURFNET | 52 | 54 | 75 | 78 |
| Cheng et al. (20) | **Fpocket** | — | **75** (70) | — | **95** (90) |
| Cheng et al. (20) | PocketPicker | — | 70 | — | 80 |
| Astex Diverse (82) | **Fpocket** | — | **67** (73) | — | **82** (88) |
| Astex Diverse (82) | PocketPicker | — | 59 | — | 67 |

*(Note: The paper abstract states "94% and 92% of the pockets within the best three ranked pockets from the holo and apo proteins respectively", whereas Table 1 and Results text report Rank 3 bound = 92% and Rank 3 unbound = 94% on the PocketPicker set (source: Fpocket An open source platform for ligand pocket detection.pdf).)*

### Computational Performance
- Benchmarked on an Intel Celeron M 1.6 GHz, 1 GB RAM machine: **< 1 to 3 seconds per structure**, compared to **5 s** for LIGSITE, **4–5 s** for PASS, and **several hours** for PocketPicker (source: Fpocket An open source platform for ligand pocket detection.pdf).

### Qualitative Cases & Limitations
- Successfully detects both solvent-exposed and deeply buried sites across diverse ligands (e.g., $\alpha$-amylase `7taa` with acarbose, HIV-1 protease `1dmp` with DMP450, COX-2 `4cox` with indomethacin—producing a tighter envelope than PocketPicker) (source: Fpocket An open source platform for ligand pocket detection.pdf).
- **Conformational sensitivity**: On deeply buried sites such as acetylcholinesterase (holo `1acj` vs. apo `1qif`), entry closure in the apo form changes pocket shape/elongation, causing PPc failure even when the detected envelope overlaps the holo site (source: Fpocket An open source platform for ligand pocket detection.pdf).

## Bio_V2 Implementation Notes

- **Runtime feasibility**: `fpocket` is a standalone compiled C binary (GPL) with sub-second runtime on modern CPUs and zero external database dependencies, making it ideal for offline, high-throughput pocket enumeration and feature extraction (`dpocket`) in `Bio_V2` (source: Fpocket An open source platform for ligand pocket detection.pdf).
- **Scientific guardrails**:
  - **Rank 1 vs. Rank 3**: Because apo Rank-1 accuracy drops to 69% while Rank-3 reaches 94%, `Bio_V2` should not blindly take only Pocket 1—it should evaluate at least the top 3–5 pockets or re-score them with a druggability/ML classifier (e.g., `P2Rank`, `PockDrug`, or `fpocket`'s later druggability score) (source: Fpocket An open source platform for ligand pocket detection.pdf).
  - **Scoring is NOT druggability**: The original 5-descriptor PLS score measures generic small-molecule ligandability (including sugars/cofactors), not drug-likeness or functional role (orthosteric vs. allosteric) (source: Fpocket An open source platform for ligand pocket detection.pdf).
  - **Cofactor handling**: Verify whether catalytic cofactors (heme, NAD, metal ions) are retained or stripped before running `fpocket`, as default `HETATM` stripping only preserves an internal cofactor whitelist (source: Fpocket An open source platform for ligand pocket detection.pdf).

## Related pages
- [[schmidtke-2010-fpocket-mdpocket]]
- [[fpocket-and-mdpocket]]
- [[binding-site-detection]]
- [[p2rank-pocket-detection]]
- [[pocket-druggability]]
- [[protein-ligand-docking]]
- [[benchmarking-datasets]]
- [[cryptic-and-allosteric-pockets]]
