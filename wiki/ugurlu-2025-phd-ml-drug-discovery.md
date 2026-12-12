# Ugurlu (2025) — Machine Learning Applications in Drug Discovery (PhD Thesis)

**Summary**: University of Birmingham PhD thesis (291 pages) by Sadettin Yavuz Ugurlu developing interpretable ML pipelines for blind docking (`CoBDock`), allosteric pocket identification (`MEF-AlloSite`), PROTAC ternary complex design (`MEGA PROTAC`), and chemogenomics bioactivity database curation (`ExCAPE-DB+`).
**Category**: QSAR-ADMET
**Sources**: Ugurlu2025PhD.pdf
**Last updated**: 2026-12-11

---

> [!NOTE]
> **Partial Ingestion Notice**: Because `Ugurlu2025PhD.pdf` is a 291-page doctoral dissertation, this summary is derived from its full Table of Contents, Abstract, Chapter 4 feature-engineering sections (`MEF-AlloSite`), Chapter 6 Conclusion, and Chapter 7 Supporting Information (`ExCAPE-DB+` and docking-based classification) rather than full-text ingestion of all 291 pages (source: Ugurlu2025PhD.pdf).

## Thesis Structure and Scope

Supervised by Dr. Shan He (Department of Computer Science, University of Birmingham), the thesis emphasizes **interpretable, feature-selected classical and ensemble ML** over opaque deep learning across three structural drug-discovery tasks plus chemogenomics database curation (source: Ugurlu2025PhD.pdf):

1. **Chapter 3 — `CoBDock` (Consensus Blind Docking)**: Integrates multiple docking engines and cavity detection tools via 3D voxelization, Boruta feature selection, and ML voxel ranking; benchmarked across PDBbind 2020, Astex Diverse Set (ADS), MTi, DUD-E, and CASF-2016 with TM-score similarity checks between training and test proteins (source: Ugurlu2025PhD.pdf).
2. **Chapter 4 — `MEF-AlloSite` (Multimodel Ensemble Feature Selection for Allosteric Site Identification)**: Combines `fpocket` 3D structural descriptors with **9,460 sequence-order-independent amino acid features** (PyBioMed CTD Composition/Transition/Distribution, Quasi-Sequence-Order, Biopython physicochemical descriptors, MathFeature K-Gap) specifically chosen to handle short pocket residue lists without sequence-order artifacts. Uses multimodel ensemble feature selection + **AutoGluon** on a small 90-protein training set, evaluated across 51 repeated splits against PASSer2.0 and PASSerRank (1–6% higher mean Average Precision and ROC-AUC; most $p < 0.05$, Cohen's $d > 0.5$) (source: Ugurlu2025PhD.pdf).
3. **Chapter 5 — `MEGA PROTAC` (PROTAC Ternary Complex Design)**: Uses MEGADOCK for initial protein–protein complex (PPC) sampling, sequential filtration (MDAnalysis, UFF energy, PIZSA, SASA), separate translation/rotation grid search, and SASA + VoroMQA rank aggregation; outperformed Bayesian Optimization (BOTCP) on **16/22** experimental PROTAC ternary complexes (+18% mean / +35% median maximum DockQ; 75% superior cluster ranks; $2\times$ faster discovery of first acceptable $\text{DockQ} \ge 0.23$) (source: Ugurlu2025PhD.pdf).
4. **Chapter 7 — `ExCAPE-DB+` & Docking-Based Classification (QSAR/Chemogenomics Highlights)**:
   - **ExCAPE-DB baseline**: ~70M SAR data points (from PubChem & ChEMBL) covering **1,667 targets** and **998,131 distinct compounds** for QSAR, polypharmacology, and off-target modeling (source: Ugurlu2025PhD.pdf).
   - **ExCAPE-DB+ curation upgrades**: Addresses dataset obsolescence, cross-source heterogeneity (assay condition discrepancies between PubChem and ChEMBL), class imbalance/skew (fewer inactives than actives in some target subsets), and conflicting active/inactive labels by introducing **pair confidence scores** derived from the ratio of active-to-inactive experimental studies for each ligand–target pair (source: Ugurlu2025PhD.pdf).
   - **Consensus docking-based classification**: Evaluates `CoBDock` pair ordering on a combined PDBbind (positive) + ChEMBL (negative) dataset (source: Ugurlu2025PhD.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: The thesis's core QSAR/ML design patterns—Boruta/multimodel ensemble feature selection, AutoGluon tabular ensembles, `fpocket` + PyBioMed/Biopython pocket descriptors, and active/inactive study-ratio confidence scoring for ChEMBL/PubChem aggregation—run offline in Python (`rdkit`, `biopython`, `scikit-learn`, `autogluon`, `fpocket`) (source: Ugurlu2025PhD.pdf).
- **Scientific guardrails**:
  - When merging ChEMBL and PubChem bioactivities (as in ExCAPE-DB+), never collapse conflicting active/inactive reports silently—compute an explicit **pair confidence score** (active-to-inactive study ratio) and filter low-consensus pairs (source: Ugurlu2025PhD.pdf).
  - For small-sample biological ML ($n \approx 90$), rigorous multimodel feature selection + repeated split evaluation (e.g., 51 repeats + effect size Cohen's $d$) prevents overfitting far better than end-to-end deep architectures (source: Ugurlu2025PhD.pdf).

## Related pages
- [[chembl-bioactivity-curation]]
- [[qsar-modeling-and-oecd-principles]]
- [[cryptic-and-allosteric-pockets]]
- [[binding-site-detection]]
- [[benchmarking-datasets]]
