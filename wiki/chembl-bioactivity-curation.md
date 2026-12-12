# ChEMBL Bioactivity Data Curation for QSAR and ADMET

**Summary**: Practical guide to querying, filtering, and curating ChEMBL bioactivity datasets (ChEMBL 33: 20.3M+ activities, 2.4M unique compounds, 17k+ targets) for QSAR, ADMET, and off-target ML—covering document provenance, assay/target separation, PK/PD unit harmonization, protein variants, prodrugs, temporal splits, and cross-database deduplication.
**Category**: QSAR-ADMET
**Sources**: The ChEMBL Database in 2023 a drug discovery platform spanning multiple bioactivity data types and time periods.pdf; An open source chemical structure curation.pdf; nihms553656.pdf; Ugurlu2025PhD.pdf
**Last updated**: 2026-12-11

---

## ChEMBL 33 Data Landscape and Provenance

ChEMBL release 33 (May 2023; CC BY-SA 3.0) houses **>20.3 million bioactivity measurements**, **2.4 million unique compounds**, **>1.6 million assays**, and **>17,000 targets** (~10,600 protein targets, ~50% human; ~200 non-protein molecular targets including 44 nucleic acids; ~4,500 cell-line/tissue/organism/phenotype targets) across 1974–2022 (source: The ChEMBL Database in 2023 a drug discovery platform spanning multiple bioactivity data types and time periods.pdf).

- **Shift from literature to deposited datasets**: Direct `DATASET` depositions (**~10.9M activities**, 420 datasets) now exceed `PUBLICATION` extractions (**~9M activities**, >88k papers from 7 core medicinal chemistry journals + ~230 total journals), alongside `PATENT` (**~380k activities** from 2,564 SureChEMBL/BindingDB patents) (source: The ChEMBL Database in 2023 a drug discovery platform spanning multiple bioactivity data types and time periods.pdf).
- **Provenance bias warning**: Deposited `DATASET` records are heavily dominated by eukaryotic protein functional assays with very few ADME assays, whereas `PUBLICATION` records span Binding (`B`), Functional (`F`), ADME (`A`), and Toxicity (`T`) assays (source: The ChEMBL Database in 2023 a drug discovery platform spanning multiple bioactivity data types and time periods.pdf).

## Essential Bioactivity Filtering & Harmonization Rules

When building QSAR, ADMET, or polypharmacology datasets from ChEMBL (or merging ChEMBL + PubChem as in ExCAPE-DB+), enforce the following curation filters:

1. **Chemical structure standardization & parent aggregation**: ChEMBL registers bioactivity against the tested form (salt/isotope/parent) and links multicomponent forms (~6% of structures, >1M activities) via `chembl_structure_pipeline` (`Checker` penalty scores 2–7, `Standardizer`, `GetParent` with 163 salts & 9 solvents) and Standard InChIKey (source: An open source chemical structure curation.pdf; The ChEMBL Database in 2023 a drug discovery platform spanning multiple bioactivity data types and time periods.pdf). Always aggregate to parent `CHEMBL_ID`/InChIKey and deduplicate before splitting (source: nihms553656.pdf).
2. **Assay-type separation (`B`, `F`, `A`, `T`)**: Since release 30, toxicity assays (`T`: hepatotoxicity, cytotoxicity, selectivity/therapeutic indices) were separated from general ADME (`A`), expanding `T`-flagged assays $6\times$; also leverage `in vivo` assay classification (120,328 curated in vivo assays) to avoid mixing cell-free biochemical binding with whole-animal phenotypic readouts (source: The ChEMBL Database in 2023 a drug discovery platform spanning multiple bioactivity data types and time periods.pdf).
3. **Target & protein-variant isolation**: Filter strictly to desired target types (e.g., `SINGLE PROTEIN` for target-specific QSAR) and inspect `VARIANT_SEQUENCES` (**2,443 curated protein variants** across 13,323 assays, e.g., BRAF V600E, ABL T315I, SLCO1B1 rs4149056) so mutant-protein potencies are not conflated with wild-type assays (source: The ChEMBL Database in 2023 a drug discovery platform spanning multiple bioactivity data types and time periods.pdf).
4. **Action type & Prodrug flags**:
   - Use `ACTIVITIES.ACTION_TYPE` (~270k curated preclinical annotations across 32 controlled terms in v33, e.g., inhibitor, blocker, agonist, inverse agonist) so agonists and antagonists are not mixed in a single potency regression model (source: The ChEMBL Database in 2023 a drug discovery platform spanning multiple bioactivity data types and time periods.pdf).
   - Check the **prodrug flag** and `active_molregno` (400 curated prodrug families) so masked prodrugs are not mislabeled as inactive parents in biochemical binding models (source: The ChEMBL Database in 2023 a drug discovery platform spanning multiple bioactivity data types and time periods.pdf).
5. **Unit harmonization & molar scale**: ChEMBL v33 harmonized PK/PD units (91% of `AUC` in `ng h ml-1`; 97% of `Cmax` in `nM`). For QSAR regression, convert all potency/endpoint values strictly to **molar log units** (e.g., $\text{pChEMBL} / \text{pIC}_{50} / \text{p}K_i$ or $\text{mol/kg}$) rather than mass units (source: The ChEMBL Database in 2023 a drug discovery platform spanning multiple bioactivity data types and time periods.pdf; nihms553656.pdf).
6. **Clinical safety & special compound flags**: Leverage EFO-mapped **withdrawn-for-toxicity drugs** (202) and **FDA black box warnings** (592), `MAX_PHASE` (`4` Approved down to `0.5` Early Phase 1 and `-1` Unknown), **Chemical Probes** (388 $\ge 3$-star probes), and **Natural Products** (~64,000 COCONUT-mapped NPs + RDKit Ertl NP-likeness score `[-5, +5]`) (source: The ChEMBL Database in 2023 a drug discovery platform spanning multiple bioactivity data types and time periods.pdf).
7. **Cross-database conflict resolution**: When combining ChEMBL with PubChem (as in ExCAPE-DB+), compute an explicit **pair confidence score** (ratio of active-to-inactive studies) to resolve conflicting assay outcomes rather than arbitrarily dropping or keeping one record (source: Ugurlu2025PhD.pdf).

## Built-In Tools for Fast Similarity Search and Temporal Splitting

- **Temporal splits**: Use `DOCS.YEAR` (1974–2022) or the v33 `CHEMBL_RELEASE` / `DOCS.CHEMBL_RELEASE_ID` timestamps to build leakage-free prospective time splits (source: The ChEMBL Database in 2023 a drug discovery platform spanning multiple bioactivity data types and time periods.pdf).
- **Offline similarity search (`FPSim2`)**: ChEMBL replaced its PostgreSQL cartridge with open-source **FPSim2** (in-memory Python/C++ search over **Morgan fingerprints, radius 2, 2048 bits**, downloadable as a prebuilt FTP file since v32) plus RDKit `SubstructLibrary` (source: The ChEMBL Database in 2023 a drug discovery platform spanning multiple bioactivity data types and time periods.pdf).
- **Target prediction reference**: ChEMBL's web interface runs **mono-task Random Forest classifiers with conformal prediction** (since v26) for calibrated off-target confidence intervals (source: The ChEMBL Database in 2023 a drug discovery platform spanning multiple bioactivity data types and time periods.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Download the ChEMBL SQLite dump + precomputed `FPSim2` Morgan-r2-2048 fingerprint file for **100% offline** local bioactivity extraction, nearest-neighbor Applicability Domain search, and off-target lookup in Python (`sqlite3`, `fpsim2`, `rdkit`, `chembl_structure_pipeline`) (source: The ChEMBL Database in 2023 a drug discovery platform spanning multiple bioactivity data types and time periods.pdf; An open source chemical structure curation.pdf).
- **Scientific guardrails**:
  - Always filter by `ASSAY_TYPE`, `TARGET_TYPE = 'SINGLE PROTEIN'`, `VARIANT_SEQUENCES` (wild-type vs. mutant), `ACTION_TYPE`, and standardized molar units before training `Bio_V2` QSAR models; note that standard ChEMBL `confidence_score` and `pChEMBL` column thresholds (e.g., `confidence_score >= 8`, exact `=` relation) are documented in earlier ChEMBL schema papers not present in this batch and should be verified against the local ChEMBL SQLite schema when writing extraction SQL (needs verification against ChEMBL schema docs).
  - Use `DOCS.YEAR` / `CHEMBL_RELEASE_ID` to evaluate prospective temporal generalization alongside scaffold and structural-frontier splits (source: The ChEMBL Database in 2023 a drug discovery platform spanning multiple bioactivity data types and time periods.pdf; 2607.10729v1.pdf).

## Related pages
- [[zdrazil-2024-chembl-2023]]
- [[bento-2020-chembl-structure-curation]]
- [[chemical-structure-curation-rdkit]]
- [[applicability-domain-and-splitting]]
- [[ugurlu-2025-phd-ml-drug-discovery]]
- [[benchmarking-datasets]]
