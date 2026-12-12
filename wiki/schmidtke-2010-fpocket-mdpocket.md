# Schmidtke et al. (2010) — fpocket Online Tools for Protein Ensemble Pocket Detection and Tracking (mdpocket & hpocket)

**Summary**: Introduces the fpocket web server suite comprising standalone `fpocket` for static structures, `mdpocket` for tracking conserved and transient pockets across molecular dynamics trajectories, and `hpocket` for analyzing pocket conservation across homologous structural families via a unified 1 Å 3D grid-based alpha-sphere density tracking algorithm.
**Category**: Pocket-Classification
**Sources**: fpocket online tools for protein ensemble pocket detection and tracking.pdf
**Last updated**: 2026-12-11

---

## Citation & Overview

- **Authors**: Peter Schmidtke, Vincent Le Guilloux, Julien Maupetit, and Pierre Tufféry (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).
- **Journal / Year**: *Nucleic Acids Research*, 2010, Vol. 38, Web Server issue, pp. W582–W589, doi:10.1093/nar/gkq383 (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).
- **Availability**: Freely accessible web server at `http://bioserv.rpbs.univ-paris-diderot.fr/fpocket`, offered via both a classical CGI ("default") interface and a Mobyle portal ("advanced") interface that supports user sessions, data bookmarking for large trajectories, and direct pipelining (e.g., `mdpocket` Mode 1 to Mode 2) (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).
- **Motivation**: Static PDB snapshots provide only an approximate view of binding sites, missing apo–holo conformational transitions (e.g., HSP90, P38 MAP kinase), ligand-induced vs. conformational-selection changes, transient pockets on protein–protein interaction (PPI) surfaces, and pocket conservation across evolutionary families (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).

## Unified Grid-Based Ensemble Pocket Tracking Algorithm

The ensemble tracking methodology iteratively runs `fpocket` (Voronoi tessellation and alpha-sphere detection) on each aligned conformer/frame and aggregates results on a 3D grid (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf):

1. **Grid generation**: A 1 Å-spaced 3D grid is generated to encompass all previously aligned conformers/snapshots (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).
2. **Local alpha-sphere density**: At each grid point $(x, y, z)$, the alpha-sphere density is computed over an $8\text{ \AA}^3$ cubic volume (a $2\text{ \AA}$-edge box, i.e., $(x, y, z) \pm 1.0\text{ \AA}$) averaged over $n$ analyzed conformations (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf):
   $$\text{density}(x,y,z) = \frac{1}{n} \sum_{i=1}^{n} f_{\alpha\text{-spheres}}(x,y,z), \quad f_{\alpha\text{-spheres}}(x,y,z) = \text{card}\big(\alpha\text{-spheres}_{xyz} \cap \{(x,y,z) \pm 1.0\}\big)$$
3. **Pocket score grid**: The associated `fpocket` pocket score is similarly tracked at each grid point (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf):
   $$\text{score}(x,y,z) = \frac{1}{n} \sum_{i=1}^{n} \sum \text{pocketscore}\big(\alpha\text{-spheres}_{xyz} \cap \{(x,y,z) \pm 1.0\}\big)$$
   - Grid **densities** analyze void space and putative small-molecule migration pathways, whereas grid **scores** highlight conserved cavities likely to bind small molecules (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).
   - Grids can be visualized as iso-volumes at a threshold isovalue $v$ (default isovalue = 3, corresponding to grid points with $\ge 3$ Voronoi vertices within the $8\text{ \AA}^3$ box per snapshot) (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).
4. **Atom-level mapping & B-factor coloring**: Grid scores are mapped onto a reference protein structure's atoms by averaging scores of all grid points $g_{\text{at2}}$ within $< 2\text{ \AA}$ of each atom (where $p$ is the count of such grid points), and transformed to a B-factor-like scale for visualization in PyMOL or VMD (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf):
   $$\text{densityscore}(\text{atom}) = \frac{1}{p} \sum_{g_{\text{at2}}} \text{score}(\text{grid}_i), \quad \text{color}(\text{atom}) = \log\big(1 + 12 \cdot \text{densityscore}(\text{atom})\big)$$

## Core Suite Components

### 1. `fpocket` (Static Structure)
- Accepts a single standard PDB file or concatenated PDB files (each bracketed by `HEADER` and `END` records) (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).
- Outputs standalone `fpocket` files (PyMOL/VMD scripts, structure with embedded alpha-sphere centers, per-pocket PQR files with explicit van der Waals radii), plus six orthographic cube-side snapshots and embedded Jmol / OpenAstexViewer applets (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).
- References the original benchmark accuracy of 94% (holo) and 92% (apo) within the top 3 ranked pockets (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).

### 2. `mdpocket` (MD Trajectory Tracking)
- Applies the grid-based pocket tracking method to aligned MD trajectory snapshots; the authors recommend using at least 200 snapshots in practice (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).
- **Mode 1 (Exploratory discovery)**: Identifies both conserved (high-density) and transient (lower-density) pockets across snapshots; outputs (i) the full `mdpocket` density grid, (ii) grid points above a chosen isovalue (default = 3), and (iii) alpha-sphere density stored in the B-factor column of the first snapshot PDB (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).
- **Mode 2 (Targeted descriptor tracking)**: Takes a user-defined subset of grid points from Mode 1 plus the trajectory snapshots, merges all alpha spheres neighboring the selected grid points into one pocket per frame, and outputs a frame-by-frame text table of all `fpocket` pocket descriptors (e.g., volume) for downstream statistical analysis (e.g., in R) (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).

### 3. `hpocket` (Homologous Structural Family Tracking)
- Transposes the `mdpocket` grid-tracking approach to collections of homologous PDB structures to measure pure geometry-based cavity conservation across structural families (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).
- **Homolog retrieval**: Supports sequence-based search via `CS-Blast` against the PDB (filtered by e-value, coverage, identity, and maximum count) or structure-based search via `ASTRAL/SCOP` at the family level (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).
- **Superposition**: Homologous structures are structurally superimposed using `TM-align` prior to grid tracking (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).
- Outputs the same density grids/visualizations as `mdpocket` plus the BLAST report, sequence alignment of PDB hits, and superimposed structures (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).

## Validation Use Cases

1. **Arabidopsis thaliana Hemoglobin Ahb1 (FB10L mutant) — Transient Channels & Internal Cavities**:
   - **Mode 1**: Submitted 17 equally spaced MD snapshots to the server; within seconds, `mdpocket` reproduced the primary findings of a prior 800-snapshot study (Faggiano et al., 2009), showing that the CO exit pathway is closed in the FB10L mutant while a secondary cavity exists beneath the heme group (absent in wild-type) that retains CO without altering geminate rebinding rates (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).
   - **Mode 2**: Tracked 267 snapshots across the channel connecting the upper and lower heme cavities; smoothed volume increased after ~100 snapshots, directly correlating with side-chain torsion flipping of residue **Y145** (measured by the distance between the Y145 hydroxyl group and the heme), confirming transient closed → open → closed gating of the internal channel (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).
2. **P38 MAP Kinase — Binding Site Volume Dynamics**:
   - Analyzed 1,000 equally spaced snapshots from a 50 ns explicit-solvent MD trajectory in Mode 2 (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).
   - Tracked binding-site volume rose to ~1,000 $\text{\AA}^3$ around snapshot 200 and subsequently decreased to a mean volume of ~600 $\text{\AA}^3$, demonstrating how `mdpocket` isolates open vs. closed conformations to select representative MD frames for ensemble docking (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).

## Bio_V2 Implementation Notes

- **Runtime feasibility**: Although this 2010 paper presents the RPBS web server (CGI/Mobyle), the underlying `fpocket` and `mdpocket` C binaries are open-source CLI tools that run offline and scale rapidly (seconds for dozens of snapshots; minutes for 200–1,000 frames) (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf). `hpocket` relies on external sequence/structure databases (`CS-Blast`/PDB or `ASTRAL/SCOP`) plus `TM-align`, so local replication requires local PDB/SCOP mirrors or API queries.
- **Scientific guardrails**:
  - **Pre-alignment is mandatory**: All MD snapshots or homologous structures MUST be structurally superimposed (and PBC-unwrapped for MD trajectories) before running `mdpocket`, because the 1 Å grid is fixed in Cartesian space (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).
  - **Sampling density**: While coarse persistent cavities can be detected with as few as 17 snapshots, capturing transient/cryptic openings reliably requires denser sampling (authors recommend $\ge 200$ snapshots) (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).
  - **Isovalue sensitivity**: Default isovalue 3 highlights conserved cavities; lower isovalues are needed to surface transient or cryptic pockets, which increases false-positive surface noise and requires Mode 2 descriptor tracking (volume, druggability, gating residue distances) to confirm true pocket opening (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).

## Related pages
- [[leguilloux-2009-fpocket]]
- [[fpocket-and-mdpocket]]
- [[binding-site-detection]]
- [[cryptic-and-allosteric-pockets]]
- [[molecular-dynamics-simulation]]
- [[protein-ligand-docking]]
- [[pocket-druggability]]
- [[allosteric-site-prediction]]
