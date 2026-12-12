# Pocket Similarity and Comparison

**Summary**: Protein pocket comparison quantifies 3D geometric and pharmacophoric resemblance between binding cavities independent of sequence or fold homology—supporting off-target and polypharmacology prediction, side-effect elucidation, target deorphanization, and local subpocket fragment repurposing.
**Category**: Pocket-Classification
**Sources**: ijms-23-12462.pdf; molecules-27-07103-v2.pdf; Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf
**Last updated**: 2026-12-11

---

## Why pocket similarity matters beyond sequence homology

Global sequence and fold conservation do not reliably predict whether local ligand-binding cavities are conserved; conversely, evolutionarily unrelated proteins can share convergent 3D binding motifs or subpockets that recognize the same chemical scaffolds (source: ijms-23-12462.pdf; Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf). Pocket comparison bridges structural biology and pharmacology for off-target safety profiling, polypharmacology, selectivity design, and functional annotation of uncharacterized structures (source: ijms-23-12462.pdf).

## The three-step comparison pipeline

Every cavity comparison workflow coordinates three coupled choices (source: ijms-23-12462.pdf):

### 1. Pocket representation
- **Granularity**: Single representative atoms ($C_\alpha/C_\beta$: `APoc`, `FuzCav`, `G-LoSA`, `SMAP`, `SOIPPA`), pharmacophoric **pseudocenters** (`CavBase`, `KRIPO`, `PocketMatch`, `RAPMAD`, `SiteEngine`, `SuMo`), **surface/volume points or 0.5–1.5 Å voxels** (`VolSite`/`Shaper`, `ProCare`, `IsoMIF`, `DeepDrug3D`, `DeeplyTough`), or **all heavy atoms** (`ProBiS`, `SiteHopper`, `TIPSA`, `P.A.R.I.S`). Coarse representations tolerate coordinate noise better but are more sensitive to single-residue mutations (source: ijms-23-12462.pdf).
- **Viewpoint**: Either **protein-centric** (surface atoms/pseudocenters) or **ligand-centric** (projecting complementary pharmacophores onto cavity-filling points/voxels, e.g., `VolSite`/`ProCare`, `IsoMIF`, `SiteAlign`) (source: ijms-23-12462.pdf).
- **Chemical encoding**: Shape alone is insufficient; state-of-the-art tools annotate **5–8 pharmacophoric features** (`KRIPO`, `SiteEngine`, `VolSite`) or up to **>40 atom types** (`PocketFEATURE`), optionally adding polar directionality vectors (`CavBase`, `RAPMAD`, `SOIPPA`, `SuMo`) (source: ijms-23-12462.pdf).

### 2. Search algorithms (alignment-based vs. alignment-free)

| Paradigm | Representative Tools | Mechanism | Speed & Interpretability |
|---|---|---|---|
| **Geometric / Gaussian alignment** | `SiteHopper`, `Shaper`, `APoc`, `ProCare`, `SiteEngine`, `TrixP` | Gaussian shape overlap (ROCS), Hungarian assignment, or triplet/quadruplet hashing / RANSAC + ICP | Visual 3D superposition & ligand transposition; moderate speed (source: ijms-23-12462.pdf) |
| **Graph maximum clique** | `CavBase`, `ProBiS`, `SMAP`, `SOIPPA`, `IsoMIF`, `G-LoSA` | Product-graph clique detection (Bron–Kerbosch) with distance tolerances (e.g., 1.5–2.5 Å in `G-LoSA`) | Captures local/partial matches; expensive on dense grids (0.5 Å) (source: ijms-23-12462.pdf) |
| **Alignment-free fingerprints & histograms** | `FuzCav`, `KRIPO`, `BSSF`, `RAPMAD`, `SiteAlign` | Binned pharmacophore triplet fingerprints or pairwise distance histograms (14 histograms in `RAPMAD`) | Ultra-fast proteome-wide screening; no native 3D superposition (unless reconstructed) (source: ijms-23-12462.pdf) |
| **Deep learning / ML** | `DeepDrug3D`, `DeeplyTough`, `Site2Vec` | 3D voxel CNNs or autoencoder + Random Forest binary similarity classifiers | Fast inference; lower interpretability and training-set sensitivity (source: ijms-23-12462.pdf) |

### 3. Size-normalized scoring & local subpocket matching
- Raw match counts bias toward large cavities; robust methods use **Tanimoto** (`IsoMIF`, `KRIPO`, `TIPSA`, `Shaper`, `SiteHopper`), **asymmetric Tversky** (`ProCare`, `Shaper`—ideal when a small subpocket sits inside a larger cavity), matched-feature proportions (`FuzCav`, `PocketMatch`), RMSD composites (`CavBase R2`), or **Kolmogorov–Smirnov / Jensen–Shannon** divergences (`BSSF`, `RAPMAD`) (source: ijms-23-12462.pdf).
- **Local (subpocket) comparison (~3–4 Å radius)**: Comparing subpockets (`KRIPO`, `ProCare`, `G-LoSA`) handles induced-fit conformational changes and captures shared binding across unrelated folds (e.g., COX-2 inhibitor celecoxib binding carbonic anhydrase), though smaller subpockets carry higher proteome-wide background promiscuity (source: ijms-23-12462.pdf).

## Benchmarks and prospective medicinal chemistry reality

- **Benchmarks**: Move beyond nucleotide-biased sets like **Kahraman** (100/972 sites) toward realistic suites—especially **ProSPECCTs** (D1 identical sequences, D2 NMR flexibility, D3/D4 mutations, D7 115 experimentally validated applications vs. 56,284 decoys), **TOUGH-M1** (505k/557k pairs), **Vertex refined** (338/338 potency-anchored pairs), and **sc-PDB** subsets (source: ijms-23-12462.pdf).
- **Prospective track record & limits**: Experimentally validated cross-target hits include quercetagetin (Pim-1 → Synapsin I, $IC_{50} = 0.15\text{ }\mu\text{M}$, `SiteAlign`), pazopanib (RTKs → AChE, $IC_{50} = 0.93\text{ }\mu\text{M}$, `TM-align`), tamoxifen (ER-α → SERCA, $IC_{50} = 5\text{ }\mu\text{M}$, `SOIPPA`), gefitinib (EGFR → β-secretase, $IC_{50} = 20\text{ }\mu\text{M}$, `SMAP`), and efavirenz (HIV-1 RT → TNF-α trimer, $K_d = 24\text{ }\mu\text{M}$, `ProCare`). However, secondary-target affinities are usually weak (μM–mM) and driven by **local hydrophobic subpockets** (COX-1, HIV-1 RT, PPARγ, ER-α), so pocket similarity is best applied to **fragment repurposing** and **off-target/side-effect hypothesis generation** rather than immediate clinical drug repurposing (source: ijms-23-12462.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Two-tier offline architecture in `Bio_V2`—(1) fast Python **alignment-free pharmacophore triplet/distance histograms** (`FuzCav`/`KRIPO`/`RAPMAD`-style using `RDKit` + `NumPy`/`SciPy`) to screen a query pocket against a local pocket library (sc-PDB / PDB / AlphaFold); (2) **3D alignment rescoring** (`ProCare`, `ProBiS`, or `APoc` CLI) on top hits to superpose pockets, inspect pharmacophore overlap, and transpose reference ligands for docking/off-target triage.
- **Scientific guardrails**: (1) Always use **size-normalized (Tanimoto) or asymmetric subpocket (Tversky) scoring** rather than raw matched-point counts; (2) Remember that pocket similarity is a *structural hypothesis*, not proof of potent binding—confirm cross-target hits via docking/MD and experimental competition or enzymatic assays (biophysical thermal-shift/NMR alone does not prove binding-site location) (source: ijms-23-12462.pdf); (3) Evaluate custom pocket-similarity pipelines on **ProSPECCTs D2 (flexibility)** and **D7 (real medicinal chemistry applications)** rather than cofactor-only benchmarks.

## Related pages
- [[pocket-similarity-review-2022]]
- [[binding-site-detection]]
- [[pocket-druggability]]
- [[fpocket-and-mdpocket]]
- [[p2rank-pocket-detection]]
- [[active-site-classification-mcsa]]
- [[benchmarking-datasets]]
