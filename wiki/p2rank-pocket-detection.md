# P2Rank Pocket Detection

**Summary**: P2Rank is a standalone, template-free, open-source Java CLI tool that predicts ligand-binding sites in under 1 second per protein by scoring 35 local geometric and physicochemical features on Solvent Accessible Surface (SAS) points with a Random Forest classifier—serving as a high-precision orthosteric detector with well-characterized limits on distal allosteric and cryptic sites.
**Category**: Pocket-Classification
**Sources**: 13321_2018_Article_285.pdf; 12_Fantastic_Allosteric_Bindin.pdf; ct6c00427.pdf; ijms-23-12462.pdf
**Last updated**: 2026-12-11

---

## Algorithm and feature representation

Introduced by Krivák & Hoksza (*J. Cheminform.* 2018; MIT license, Java 8+, `prank predict -f protein.pdb`), `P2Rank` predicts local surface ligandability without requiring sequence alignments, templates, or external databases (source: 13321_2018_Article_285.pdf):
1. **SAS point tessellation**: Places evenly distributed points on the protein's Solvent Accessible Surface via the double cubic lattice method (CDK library). Scoring SAS points significantly outperformed scoring 3D grid voxels or raw protein atoms (source: 13321_2018_Article_285.pdf).
2. **Local 3D neighborhood features (35 features/point)**: Projects physicochemical properties of solvent-exposed protein atoms within **6 Å** onto each SAS point using linear distance decay $w(d) = 1 - d/6$, combined with geometric features. The **single most predictive feature is protrusion**—the number of protein atoms within a **10 Å sphere** around the SAS point (measuring local buriedness) (source: 13321_2018_Article_285.pdf).
3. **Random Forest scoring & clustering**: A 200-tree Random Forest (unlimited depth, 6 features/split, trained on `CHEN11`—251 non-redundant SCOP-family proteins with homolog-superimposed ligands to reduce unmarked-site false negatives) assigns a $[0, 1]$ ligandability score to each SAS point. High-scoring points are grouped via **single-linkage clustering (3 Å cutoff)** and pockets are ranked by the **cumulative sum of squared SAS-point scores** (source: 13321_2018_Article_285.pdf).

## Cross-study benchmark performance

- **Standard holo/multimer benchmarks (DCC ≤ 4 Å)** (source: 13321_2018_Article_285.pdf):
  - **`COACH420`** (420 single-chain structures): **72.0% Top-$n$ / 78.3% Top-$(n+2)$** (avg. 6.3 predicted sites), outperforming `Fpocket + PRANK` (63.6%/76.5%), `MetaPocket 2.0` (63.4%/74.6%), `Fpocket` (56.4%/68.9%), `DeepSite` (56.4%/63.4%), and `SiteHound` (53.0%/69.3%).
  - **`HOLO4K`** (~4,000 mostly multi-chain complexes): **68.6% Top-$n$ / 74.0% Top-$(n+2)$** (avg. 12.6 sites), beating `Fpocket` (52.4%/63.1%), `MetaPocket 2.0` (57.9%/68.6%), and `DeepSite` (45.6%/48.2%). Even the 1-feature `P2Rank[protrusion]` ablation beat `Fpocket` and `DeepSite` on both benchmarks.
  - **Speed**: **0.9 s/protein** in batch mode (~6.8 s cold start due to JVM + model load; ~1 GB RAM), scaling to 40,000 proteins in <12 h on a single core (source: 13321_2018_Article_285.pdf).
- **Orthosteric vs. allosteric sites (Vora & Yadav, ICLR 2025)**: Across 60 human proteins (58 orthosteric, 94 allosteric sites), `P2Rank` achieved **1.000 (100%) orthosteric recall** and **0.659 allosteric recall**—dramatically beating deep learning predictors (`PUResNetV2.0` 0.223, `VNEGNN` 0.096) on allosteric sites, though trailing `Fpocket`'s exhaustive geometric recall (0.936) (source: 12_Fantastic_Allosteric_Bindin.pdf).
- **Kinome-scale residue-level benchmark & energy-landscape limits (Riedlová et al., JCTC 2026)**: On 10,301 human kinase complexes (`KinCoRe`, 453 kinases, `P2Rank v2.5` ANY-pocket residue aggregation), `P2Rank` achieved micro-MCC **0.43–0.50** (macro ~0.45) on orthosteric ATP sites (trailing a fine-tuned ESM2-650M PLM at 0.58–0.69 because P2Rank is optimized for whole pockets rather than residue-level boundaries and uses no evolutionary conservation), and converged with the PLM to low, overlapping precision on proximal/distal allosteric sites (macro MCC 0.38–0.51; Type IV distal pockets reside in neutrally frustrated, geometrically heterogeneous zones) (source: ct6c00427.pdf).
- **Cryptic sites**: On `CryptoBench`, `P2Rank` exhibits noticeable performance degradation on closed apo structures because local surface geometry has not yet opened (source: ct6c00427.pdf).

## Key limitations

- **No exact 3D pocket volume**: Outputs SAS point clouds and residue lists rather than enclosed volumetric meshes, so it cannot natively report pocket volume in Å³ (source: 13321_2018_Article_285.pdf).
- **No druggability probability or functional class**: Scores generic ligandability without distinguishing drug-like druggability from cofactor/ion binding or orthosteric from allosteric roles (source: 13321_2018_Article_285.pdf).
- **Static-structure dependence**: Misses closed cryptic pockets in apo structures and shallow, conformationally plastic distal allosteric sites (source: ct6c00427.pdf; 12_Fantastic_Allosteric_Bindin.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Standalone MIT-licensed CLI binary (`prank predict -f protein.pdb`, JRE 8+, ~1 GB RAM, 0.9 s/protein in batch mode via `.ds` file lists to amortize the 6.8 s JVM startup). Runs 100% offline with zero GPU or external database dependencies—ideal as `Bio_V2`'s **primary high-precision orthosteric pocket detector**.
- **Scientific guardrails**: (1) **Always pair P2Rank with `fpocket`** in `Bio_V2`: P2Rank delivers 100% orthosteric recall and clean Top-$n$ ranking, whereas `fpocket` supplies exact volumetric descriptors (`Å³`) and 0.936 allosteric cavity recall for downstream druggability and allosteric scoring; (2) Pass **full biological assemblies** (multi-chain complexes) to `prank predict` so inter-chain/allosteric interface pockets are detected (source: 13321_2018_Article_285.pdf); (3) Never treat a low P2Rank score as proof that no allosteric or cryptic site exists—check [[allosteric-site-prediction]] and [[cryptic-and-allosteric-pockets]] workflows.

## Related pages
- [[krivak-2018-p2rank]]
- [[binding-site-detection]]
- [[fpocket-and-mdpocket]]
- [[pocket-druggability]]
- [[allosteric-site-prediction]]
- [[vora-2025-fantastic-allosteric-sites]]
- [[energy-landscape-plm-allostery]]
- [[benchmarking-datasets]]
