# Eguida & Rognan (2022) — Estimating the Similarity between Protein Pockets

**Summary**: A comprehensive IJMS review covering pocket detection, structural druggability, pocket representation granularities, alignment-based vs. alignment-free cavity comparison algorithms, benchmarking datasets (ProSPECCTs, TOUGH-M1, Kahraman), and prospective medicinal chemistry validations for polypharmacology and off-target prediction.
**Category**: Pocket-Classification
**Sources**: ijms-23-12462.pdf
**Last updated**: 2026-12-11

---

## Citation and scope

Merveille Eguida and Didier Rognan, "Estimating the Similarity between Protein Pockets," *International Journal of Molecular Sciences*, 2022, 23, 12462, doi:10.3390/ijms232012462 (source: ijms-23-12462.pdf).

Because 3D structural conservation does not mirror 1D sequence homology, comparing protein binding cavities enables off-target / polypharmacology prediction, target deorphanization, selectivity optimization, and fragment-based library design across unrelated folds (source: ijms-23-12462.pdf).

## Pocket detection and structural druggability

Binding-site detection methods divide into ligand-centric (e.g., all residues within ~6 Å of a bound ligand's heavy atoms; crystallization additives can even flag potential allosteric sites) and ligand-free structure-based classes (source: ijms-23-12462.pdf):
- **Geometric**: Grid-based (LIGSITE, POCKET, DoGSite, CAVIAR, VolSite, KVFinder, PocketPicker—sensitive to grid resolution/orientation), alpha-shape / Delaunay (CAST, CASTp, Fpocket, APROPOS—orientation-independent), and spherical-probe methods (SURFNET, PASS, DEPTH, HOLE) (source: ijms-23-12462.pdf).
- **Energetic**: Potential energy probes (Lennard-Jones / hydrophobic probes from 1 carbon probe in DrugSite to 16 probes in FTSite, plus AutoLigand, Q-SiteFinder, SiteMap, SITEHOUND—sensitive to force field) (source: ijms-23-12462.pdf).
- **Data-driven**: Classical ML (P2Rank, PRANK, GRaSP, SCREEN) and 3D deep learning (DeepSite, DeepPocket, PUResNet, DeepSurf, BiteNet, PointSite) (source: ijms-23-12462.pdf).
- **Structural druggability ("ligandability")**: Pockets bound to pharmacological ligands typically have an average volume of **200–800 Å³**, a balanced hydrophobic/polar atom ratio for binding specificity, and sufficient buriedness (source: ijms-23-12462.pdf).

## Three-step pocket comparison architecture

Every cavity comparison method coordinates three steps: (1) **representation**, (2) **similarity search**, and (3) **scoring** (source: ijms-23-12462.pdf):

### 1. Pocket representation
- **Discretization granularity**: Ranges from single representative atoms ($C_\alpha/C_\beta$: APoc, eMatchSite, FuzCav, G-LoSA, SMAP, SOIPPA), to pharmacophoric **pseudocenters** (CavBase, KRIPO, PocketMatch, RAPMAD, SiteEngine, SuMo, Site2Vec), to **surface/volume points or voxels** (VolSite/Shaper, ProCare, IsoMIF, Patch-Surfer, DeepDrug3D, DeeplyTough; typical grid spacing **0.5–1.5 Å**), to **all heavy atoms** (ProBiS, SiteHopper, TIPSA, P.A.R.I.S) (source: ijms-23-12462.pdf). Coarse-grained models resist atomic-coordinate noise but are sensitive to single-residue mutations; fine-grained models capture local detail at higher computational cost (source: ijms-23-12462.pdf).
- **Viewpoint**: Most methods represent the **protein surface** (FuzCav, SMAP), whereas others project protein properties into the **ligand/cavity volume** (VolSite/ProCare, IsoMIF, SiteAlign) to mirror an imaginary bound ligand (source: ijms-23-12462.pdf).
- **Chemical features**: Shape alone is insufficient; state-of-the-art methods typically encode **5–8 pharmacophoric features** (KRIPO, SiteEngine, VolSite) or up to **>40 atom types** (PocketFEATURE), plus optional directionality vectors (CavBase, RAPMAD, SOIPPA, SuMo) (source: ijms-23-12462.pdf).

### 2. Similarity search algorithms
- **Alignment-based geometric / shape matching**: Global Gaussian overlap (SiteHopper, Shaper via OpenEye ROCS; P.A.R.I.S), combinatorial assignment via Hungarian algorithm (APoc, eMatchSite, PocketShape, TIPSA), or triplet/quadruplet geometric hashing / RANSAC + ICP refinement (SiteEngine, TrixP, ProCare using 41-bin shape+pharmacophore histograms) (source: ijms-23-12462.pdf).
- **Graph-based maximum clique detection**: Nodes = pocket atoms/pseudocenters, edges = pairwise distances within tolerances (e.g., G-LoSA explores **1.5, 2.0, and 2.5 Å**); solved via Bron–Kerbosch algorithm (CavBase, ProBiS, SMAP, SOIPPA, IsoMIF, G-LoSA) (source: ijms-23-12462.pdf).
- **Alignment-free fingerprints & histograms**: Ultra-fast proteome-wide screening via pharmacophore distance-triplet fingerprints (FuzCav, BSSF, KRIPO) or pairwise distance histograms (RAPMAD: 14 histograms across 7 pharmacophoric features; SiteAlign: 80-face polyhedron), trading visual 3D interpretability for speed (source: ijms-23-12462.pdf).
- **Deep learning / ML binary classifiers**: 3D voxel CNNs (DeepDrug3D, DeeplyTough) and autoencoder + Random Forest (Site2Vec) (source: ijms-23-12462.pdf).
- **Global vs. local (subpocket) comparison**: True local comparison examines subpockets of **~3–4 Å radius** (e.g., KRIPO, ProCare, G-LoSA subsite decomposition). Local matching explains cross-family binding (e.g., COX-2 inhibitor celecoxib inhibiting carbonic anhydrase) and handles induced-fit flexibility, though smaller subpockets carry higher proteome-wide promiscuity (source: ijms-23-12462.pdf).

### 3. Scoring functions
- Must normalize for cavity size to avoid large-pocket bias: **Tanimoto** (IsoMIF, KRIPO, TIPSA, Shaper, SiteHopper shape+color), **Tversky** (ProCare, Shaper—asymmetric for subpocket containment), matched-feature proportions (FuzCav, PocketMatch), **RMSD** composites (CavBase R2, PocketAlign), or distribution divergences (**Kolmogorov–Smirnov** in BSSF, **Jensen–Shannon** in RAPMAD) (source: ijms-23-12462.pdf).

## Benchmarking datasets and prospective reality check

- **Major benchmarks**: **Kahraman** (100/972 cofactor sites—often overly easy due to nucleotide bias), **APoc** (38,066 pos / 38,066 neg), **TOUGH-M1** (505,116 pos / 556,810 neg), **Vertex / Vertex refined** (proteins sharing ≥3 ligands with potency < 100 nM vs. divergent affinities; 338/338 balanced), **sc-PDB subsets**, and the systematic **ProSPECCTs** suite (D1 identical sequences, D2 NMR ensembles, D3/D4 artificial mutations, D7 115 experimentally validated successful applications vs. 56,284 decoys) (source: ijms-23-12462.pdf).
- **Prospective medicinal chemistry validations**: Verified cross-target predictions include tamoxifen on ER-α / SERCA ($IC_{50} = 5\text{ }\mu\text{M}$, SOIPPA), entacapone on COMT / InhA ($IC_{50} = 80\text{ }\mu\text{M}$, SOIPPA), quercetagetin on Pim-1 / Synapsin I ($IC_{50} = 0.15\text{ }\mu\text{M}$, SiteAlign), gefitinib on EGFR / β-secretase ($IC_{50} = 20\text{ }\mu\text{M}$, SMAP), pazopanib/sunitinib on RTKs / AChE ($IC_{50} = 0.93 / 5.87\text{ }\mu\text{M}$, TM-align), and efavirenz/delavirdine on HIV-1 RT / TNF-α trimer ($K_d = 24 / 49\text{ }\mu\text{M}$, ProCare) (source: ijms-23-12462.pdf).
- **Core translational conclusion**: Direct full-drug repurposing across unrelated targets rarely yields clinical potency because secondary-target affinities are usually weak (high-μM) and shared similarity is almost always **local (subpocket-level)**, especially in hydrophobic subpockets (COX-1, HIV-1 RT, PPARγ, ER-α). Pocket comparison is most powerful for **fragment repurposing**, **side-effect / off-target mechanism elucidation**, and **selectivity optimization** (source: ijms-23-12462.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Alignment-free fingerprint/histogram methods (FuzCav, KRIPO, RAPMAD-style pharmacophore distance binning) can be implemented cleanly and run offline in Python (`RDKit` + `SciPy`/`NumPy`) for rapid proteome-scale off-target screening; 3D alignment tools (`ProCare`, `ProBiS`, `IsoMIF`, `APoc`) run via CLI binaries for visual inspection and ligand transposition.
- **Scientific guardrails**: (1) Use **size-normalized or asymmetric Tversky scores** rather than raw matched-point counts to avoid favoring large cavities and to detect local subpocket (3–4 Å) matches; (2) Never equate pocket similarity directly with high-affinity full-drug repurposing—treat cross-family hits as off-target/fragment hypotheses requiring docking/MD and experimental competition or enzymatic validation; (3) Benchmark any custom `Bio_V2` pocket comparator on **ProSPECCTs** (especially D2 NMR flexibility and D7 real applications) rather than nucleotide-biased sets like Kahraman.

## Related pages
- [[pocket-similarity]]
- [[binding-site-detection]]
- [[pocket-druggability]]
- [[fpocket-and-mdpocket]]
- [[p2rank-pocket-detection]]
- [[benchmarking-datasets]]
