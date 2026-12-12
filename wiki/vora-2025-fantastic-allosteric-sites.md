# Fantastic Allosteric Binding Sites and Why Deep Learning Cannot Find Them

**Summary**: Summary of Vora & Yadav (ICLR 2025 *I Can't Believe It's Not Better* Workshop), benchmarking Fpocket, P2Rank, PUResNetV2.0, and VNEGNN on 60 human proteins (152 binding sites: 58 orthosteric, 94 allosteric) and showing that deep learning binding-site predictors severely underperform geometry-based Fpocket and ML-geometry P2Rank on allosteric sites.
**Category**: Pocket-Classification
**Sources**: `12_Fantastic_Allosteric_Bindin.pdf`
**Last updated**: 2026-12-11

---

## Citation & Overview

- **Authors**: Dhvani S. Vora (Department of Biochemistry and Molecular Biology, Mayo Clinic, Rochester, MN) and Shashank Yadav (Department of Biomedical Engineering, University of Arizona, Tucson, AZ) — equal contribution (source: 12_Fantastic_Allosteric_Bindin.pdf).
- **Venue**: *I Can't Believe It's Not Better (ICBINB) Workshop @ ICLR 2025* (Tiny Papers Track) (source: 12_Fantastic_Allosteric_Bindin.pdf).
- **Data Availability**: All 60 proteins, ground-truth binding sites, and predicted pockets are released as PyMOL session files on Zenodo (`https://doi.org/10.5281/zenodo.14977798`) (source: 12_Fantastic_Allosteric_Bindin.pdf).
- **Key Question**: Do modern deep learning (DL) ligand-binding site (LBS) predictors outperform classical geometry-based and hybrid geometry/ML methods on **allosteric** binding sites? (source: 12_Fantastic_Allosteric_Bindin.pdf).

## Benchmark Dataset & Evaluation Protocol

- **Dataset construction**: Compiled human proteins with known allosteric sites from **ASD2023** (He et al., 2024) plus **22 additional recent PDB structures** with experimentally reported orthosteric and allosteric sites not yet in ASD, yielding **60 human proteins** containing **152 ligand-binding sites**: **58 orthosteric** and **94 allosteric** sites (covering both monomeric and multimeric structures, e.g., ABL1 `5MO4`, $\beta_2$AR `5X7D`, Caspase-1 `2FQQ`, MOR `8K9L`, GPR40/FFAR1 `5KW2`) (source: 12_Fantastic_Allosteric_Bindin.pdf).
- **Preprocessing**: Downloaded co-complexes from RCSB PDB, stripped water molecules, ions, and bound ligands to produce clean apo-like input PDBs (note: coordinates remain holo-conformation structures with ligands removed) (source: 12_Fantastic_Allosteric_Bindin.pdf).
- **Methods evaluated** (source: 12_Fantastic_Allosteric_Bindin.pdf):
  1. **Fpocket** (Le Guilloux et al., 2009) — geometry-based (Voronoi tessellation / alpha spheres), run locally from GitHub.
  2. **P2Rank** (Krivák & Hoksza, 2018) — geometry + Random Forest ML ensemble on solvent-accessible surface points, run locally from GitHub.
  3. **PUResNetV2.0** (Jeevan et al., 2024) — 3D sparse-representation deep learning model, run via web server.
  4. **VNEGNN** (Sestak et al., 2024) — $E(3)$-equivariant graph neural network with virtual nodes, run locally from GitHub.
- **Metric & Verification**: Evaluated by **recall** (since true negatives cannot be established without exhaustive experimental validation of the entire protein surface). A prediction was manually verified as a **true positive** if the predicted pocket completely or partially overlapped the ground-truth ligand in the reference PDB structure (source: 12_Fantastic_Allosteric_Bindin.pdf).

## Quantitative Benchmark Results

| Model | Paradigm | All Sites Recall (n=152) | Orthosteric Recall (n=58) | Allosteric Recall (n=94) |
|---|---|---|---|---|
| **Fpocket** | Geometry-based | **0.954** | 0.983 | **0.936** |
| **P2Rank** | Geometry + RF ML | 0.789 | **1.000** | 0.659 |
| **PUResNetV2.0** | Deep learning (3D sparse CNN) | 0.460 | 0.845 | 0.223 |
| **VNEGNN** | Deep learning ($E(3)$-equivariant GNN) | 0.328 | 0.707 | 0.096 |

(All metrics from Table 1, source: 12_Fantastic_Allosteric_Bindin.pdf).

- **Sharp Orthosteric-vs-Allosteric Gap**:
  - All four methods perform reasonably to excellently on **orthosteric sites** (0.707 to 1.000 recall), with **P2Rank achieving 1.000 (100%) recall** on orthosteric sites (source: 12_Fantastic_Allosteric_Bindin.pdf).
  - On **allosteric sites**, deep learning collapses: **PUResNetV2.0 drops to 0.223** and **VNEGNN drops to 0.096**, whereas **Fpocket achieves 0.936** and **P2Rank achieves 0.659** (source: 12_Fantastic_Allosteric_Bindin.pdf).
  - **Notable failure examples**: On **ABL1 (`5MO4`)** bound to orthosteric nilotinib and allosteric asciminib, both DL methods find the orthosteric site but miss the distal myristoyl allosteric pocket, while Fpocket and P2Rank find both; on **GPR40 (`5KW2`)**, PUResNetV2.0 predicts no pocket at all; on **GBA1 (`8P3E` site 5)**, **CTSK (`5J94`)**, **FLT3 (`4RT7`)**, and **PTPN1 (`5T19`)**, all four methods miss the allosteric site (source: 12_Fantastic_Allosteric_Bindin.pdf).

## Root Causes of Deep Learning Failure on Allosteric Sites

1. **Spatial Bias Toward Orthosteric Sites**: PUResNetV2.0 frequently detects allosteric pockets only when they sit in close proximity to the orthosteric cavity, systematically missing distal allosteric sites (source: 12_Fantastic_Allosteric_Bindin.pdf).
2. **Training Data Scarcity & Orthosteric Skew**: DL models require massive, diverse annotated training sets, but experimentally validated allosteric sites are scarce compared to orthosteric sites, preventing DL models from learning the subtle, heterogeneous chemical/structural signatures of allosteric pockets (source: 12_Fantastic_Allosteric_Bindin.pdf).
3. **Conformational Plasticity Missing in Static Training**: Allosteric regulation frequently involves conformational rearrangements not evident in static single-structure training inputs (source: 12_Fantastic_Allosteric_Bindin.pdf).
4. **Why Geometry/Hybrid Methods Remain Robust**: Fpocket relies directly on surface topology and alpha-sphere cavity geometry without needing supervised allosteric training labels, while P2Rank balances local surface geometry with lightweight Random Forest scoring—making both far more generalizable to novel or distal cavities (source: 12_Fantastic_Allosteric_Bindin.pdf).

## Bio_V2 Implementation Notes

- **Runtime feasibility**: The two top-performing methods in this benchmark—**Fpocket** (CLI binary, 0.936 allosteric recall) and **P2Rank** (local Java/CLI binary, 1.000 orthosteric recall)—both run **100% offline** in `Bio_V2` without requiring GPU hardware or external web servers (source: 12_Fantastic_Allosteric_Bindin.pdf).
- **Scientific guardrails**:
  - **Do NOT replace Fpocket/P2Rank with general-purpose DL pocket finders** (such as PUResNetV2.0 or VNEGNN) for allosteric or exploratory pocket discovery—doing so will miss 78%–90% of true allosteric sites (source: 12_Fantastic_Allosteric_Bindin.pdf).
  - **Two-stage `Bio_V2` pocket pipeline**: Use **P2Rank** as the high-precision orthosteric detector (1.000 orthosteric recall) and **Fpocket** as the high-recall candidate cavity generator (0.936 allosteric recall) feeding into specialized allosteric rankers ([[xiao-2022-passer2]], [[tian-2023-passer-webserver]], [[greener-2015-allopred]]) (source: 12_Fantastic_Allosteric_Bindin.pdf).
  - **Recall-only caveat**: Note that Fpocket's 0.936 recall comes from generating many candidate cavities across the protein surface (precision/false-positive rate is not penalized by recall alone), so Fpocket outputs **must** be filtered/ranked by druggability ([[pocket-druggability]]) and allosteric scoring rather than treated as directly actionable binding sites (source: 12_Fantastic_Allosteric_Bindin.pdf).
  - **Holo-structure caveat**: This benchmark removed ligands from holo crystal structures; on true apo structures where cryptic allosteric pockets are closed, recall will be lower and [[mixed-solvent-molecular-dynamics]] or MD sampling is required (source: 12_Fantastic_Allosteric_Bindin.pdf).

## Related pages

- [[allosteric-site-prediction]]
- [[fpocket-and-mdpocket]]
- [[p2rank-pocket-detection]]
- [[binding-site-detection]]
- [[cryptic-and-allosteric-pockets]]
- [[pocket-druggability]]
- [[asd2023-allosteric-database]]
- [[mixed-solvent-molecular-dynamics]]
- [[benchmarking-datasets]]
