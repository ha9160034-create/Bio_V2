# Luciano et al. (2025) — pyCAST: A Python Package for the Detection of Cavities on Surface Proteins

**Summary**: Introduces `pyCAST` (distributed on PyPI as `pycasta` under the MIT license), an open-source Python reimplementation of Edelsbrunner's CAST alpha-shape and discrete-flow cavity detection algorithm enhanced with persistent-homology alpha selection, solvent-accessible surface (SAS) filtering, covariance-eigenvalue shape ranking, and adaptive clustering.
**Category**: Pocket-Classification
**Sources**: main.pdf
**Last updated**: 2026-12-11

---

## Citation & Overview

- **Authors**: Giorgio Luciano, Ulderico Fugacci, and Silvia Biasotti (National Research Council of Italy — SCITEC & IMATI, Genova, Italy) (source: main.pdf).
- **Journal / Year**: *Computational and Structural Biotechnology Journal*, Vol. 27 (2025), pp. 3589–3597, doi:10.1016/j.csbj.2025.07.054 (available online 5 August 2025) (source: main.pdf).
- **Availability**: Open-source MIT license via PyPI (`pip install pycasta`), GitHub (`https://github.com/giorgioluciano/pycasta`), and Zenodo (`https://doi.org/10.5281/zenodo.15130898`) (source: main.pdf).
- **Motivation**: Although CAST (Liang, Edelsbrunner & Woodward, 1998) and its web server CASTp / CASTp 3.0 are mathematically foundational geometric methods, no open-source implementation of CAST was previously available. `pyCAST` provides a faithful, modular Python implementation with structured JSON outputs and PyMOL integration (source: main.pdf).

## Mathematical Foundation & Algorithm

### Classical CAST Theory
- **Weighted Voronoi & Delaunay complex**: Atoms form a weighted point set $\mathcal{P} \subseteq \mathbb{R}^3$ with atomic radii $r_p$ and power distance $\pi_p(x) := \|x - p\|_2^2 - r_p^2$. The dual of the weighted Voronoi diagram is the weighted Delaunay tetrahedral complex $T$ (plus a dummy exterior tetrahedron $\tau_\infty$) (source: main.pdf).
- **Alpha complex**: For radius $\alpha \ge 0$, the alpha complex $\mathcal{A}$ retains simplices $\sigma$ of the Delaunay complex for which $\bigcap_{i=0}^k B_{p_i}(\alpha) \neq \emptyset$, where $B_{p_i}(\alpha) = \{x \in \mathbb{R}^3 \mid \pi_{p_i}(x) \le \alpha^2\}$ (source: main.pdf).
- **Discrete flow relation ($\prec$)**: A tetrahedron $\tau \neq \tau_\infty$ flows to an adjacent tetrahedron $\tau'$ sharing triangle $\sigma$ if the interior of $\tau$ and its orthocenter $z_\tau$ lie on opposite sides of the plane of $\sigma$. Pockets are the connected components of empty tetrahedra (not in $\mathcal{A}$) that are not ancestors of $\tau_\infty$ (source: main.pdf).

### `pyCAST` Pipeline (Algorithm 1) & Enhancements over CAST
1. Load protein (and optional ligand) coordinates from PDB and assign element-based atomic radii (source: main.pdf).
2. Compute weighted Delaunay triangulation and extract tetrahedra $T$ (source: main.pdf).
3. Determine optimal $\alpha$ via **persistent homology** (benchmark runs used fixed $\alpha = 2.8\text{ \AA}$) and define alpha complex $\mathcal{A} = \{\tau \in T \mid \text{circumradius}(\tau) \le \alpha\}$ and empty tetrahedra $\mathcal{E} = T \setminus \mathcal{A}$ (source: main.pdf).
4. **SAS-based filtering**: Computes the solvent-accessible surface (after ligand removal) to filter overly solvent-exposed tetrahedra and retain topologically robust cavities (source: main.pdf).
5. **Discrete flow & adaptive clustering**: For each empty tetrahedron $\tau \in \mathcal{E}$, assigns `FlowTarget(τ)` to the face-sharing neighbor in $\mathcal{E}$ with minimal average edge length (minimizing circumsphere radius in CAST flow); groups tetrahedra sharing a flow target using an **adaptive clustering threshold** adjusted by pocket size and shape to prevent over-segmentation or erroneous merging (source: main.pdf).
6. **Enhanced ranking**: Combines pocket **total volume** with **shape-quality descriptors** (including compactness from covariance-matrix eigenvalue ratios) to penalize elongated, fragmented, or disconnected tetrahedral clusters (source: main.pdf).
7. Prune pockets below a minimum size threshold, map tetrahedron indices back to protein atom indices, and export structured **JSON** outputs (atom indices, ranking scores, ligand proximity, geometric descriptors) plus integrated real-time **PyMOL** visualization (progressive alpha-complex filtration and rank-color-coded top-$N$ pockets) (source: main.pdf).

## Benchmark Results

### Experimental Setup
- **Dataset**: PocketPicker dataset (48 bound and unbound protein structures), chosen specifically to verify fidelity against historical CAST/CASTp benchmarks (source: main.pdf).
- **Parameters**: $\alpha = 2.8\text{ \AA}$, ligand proximity threshold = $4.0\text{ \AA}$ (source: main.pdf).
- **Success criterion**: Pocket-Perceived Containment (PPc) / Euclidean distance to nearest ligand atom ($\le 4.0\text{ \AA}$); the paper also notes a SASA-based containment check ensuring the ligand lies within the extruded pocket volume (source: main.pdf).

### Quantitative Performance on PocketPicker Dataset (Tables 3 & 6)
- **Bound summary (Table 3, 48 complexes)**: Top-1 = **60.42%** (note discrepancy with Table 6 text below), Top-3 = **89.58%**, Top-5 = **93.75%**, Top-All = **93.75%** (3 complexes failed: `2h4n`, `2pk4`, `2ypi`) (source: main.pdf).
- **Comparative benchmark (Table 6, % success rate)**:

| Algorithm | Top 1 Unbound | Top 1 Bound | Top 3 Unbound | Top 3 Bound |
| :--- | :---: | :---: | :---: | :---: |
| **pyCAST** | 60 | **83** | 90\* | 89\* |
| **Fpocket** | 69 | **83** | **94** | **92** |
| **CAST (original)** | 58 | 67 | 75 | 83 |
| **PocketPicker** | 69 | 72 | 85 | 85 |
| **LIGSITEcsc** | **71** | 79 | — | — |
| **LIGSITEcs** | 60 | 69 | 77 | 87 |
| **LIGSITE** | 58 | 69 | 75 | 87 |
| **PASS** | 60 | 63 | 71 | 81 |
| **SURFNET** | 52 | 54 | 75 | 78 |

*(Asterisk \* indicates that several PDB entries in the modern PDB differ from historical benchmark versions, causing large RMSDs in preliminary apo–holo superimposition for pairs such as `1phd/1phc` at 24.07 Å and `1inc/1esa` at 13.59 Å. Note also an internal inconsistency in the paper: Table 3 lists Bound Top-1 as 60.42%—which matches 29/48 "Yes" entries in Tables 1–2—while Section 4.2 text and Table 6 report Top-1 bound = 83% and Top-1 unbound = 60%.)* (source: main.pdf).

- **Preliminary HOLO4K test**: Authors report a preliminary run on `HOLO4K` yielding results "in line with those produced by fpocket," though exact HOLO4K numbers are not tabulated (source: main.pdf).

## Limitations & Future Work

- **Purely geometric**: Does not incorporate physicochemical, electrostatic, or evolutionary conservation descriptors for ranking or druggability prediction (source: main.pdf).
- **Pocket overestimation**: Visual examples (`1ack`, `1gpd`, `1pii`, `1rob`, `1tde`, `2abk`, `2npx`, `2por`, `3bcl`) show that while pocket mouths are accurately detected, pocket volumes are sometimes overestimated (source: main.pdf).
- **Performance optimization pending**: Current Python version does not yet include planned `Numba` acceleration for triangulation, flow grouping, and ranking, limiting speed on very large datasets compared to C/Java tools (`fpocket`, `P2Rank`) (source: main.pdf).
- **Limited modern benchmarking**: Primary evaluation is restricted to the small, historical 48-protein PocketPicker set (source: main.pdf).

## Bio_V2 Implementation Notes

- **Runtime feasibility**: Pure Python package installable offline via `pip install pycasta` (MIT license) with structured JSON output, making integration into `Bio_V2`'s Python backend straightforward—though without Numba acceleration it will be slower than `fpocket` or `P2Rank` for batch/MD workloads (source: main.pdf).
- **Scientific guardrails**:
  - **Best role in Bio_V2**: Useful as a transparent, pure-Python geometric baseline or cross-check for mouth/cavity topology (analogous to CASTp) rather than a primary ligandability/druggability ranker, since it lacks physicochemical/ML scoring (source: main.pdf).
  - **Benchmark caveat**: Treat the reported 83% bound Top-1 figure with caution due to the internal mismatch with Table 3 (60.42% on the 48 bound entries in Tables 1–2) and lack of full `HOLO4K`/`COACH420` numbers (source: main.pdf).

## Related pages
- [[binding-site-detection]]
- [[leguilloux-2009-fpocket]]
- [[fpocket-and-mdpocket]]
- [[krivak-2018-p2rank]]
- [[p2rank-pocket-detection]]
- [[benchmarking-datasets]]
- [[protein-ligand-docking]]
