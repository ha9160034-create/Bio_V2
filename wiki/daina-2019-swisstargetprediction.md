# Daina et al. (2019) — SwissTargetPrediction: Updated Data and 2D/3D Reverse Screening

**Summary**: Describes the 2019 release of SwissTargetPrediction (`www.swisstargetprediction.ch`), a dual 2D (FP2 Tanimoto) and 3D (Electroshape 5D Manhattan) ligand-based reverse-screening engine trained on 376,342 ChEMBL23 actives across 3,068 targets, achieving >70% top-15 human target recovery in 15–20 s per compound.
**Category**: Toxicity-OffTarget
**Sources**: SwissTargetPrediction_updated_data_and_new_feature.pdf
**Last updated**: 2026-12-11

---

## Reference dataset growth (ChEMBL23)

SwissTargetPrediction 2019 upgraded its curated bioactivity collection from ChEMBL16 (2014) to **ChEMBL23**, removing cow and horse due to sparse data and focusing on **human, rat, and mouse** targets (source: SwissTargetPrediction_updated_data_and_new_feature.pdf):

| Species | Targets (2019) | Active Compounds (2019) | Binding Interactions (2019) |
|---|---|---|---|
| **Human** | **2,092** (up from 1,768) | **327,719** | **494,196** |
| **Rat** | 535 | 53,819 | 69,661 |
| **Mouse** | 441 | 14,215 | 16,639 |
| **Total (All)** | **3,068** (+19%) | **376,342** (+34%) | **580,496** (+32%) |

(source: SwissTargetPrediction_updated_data_and_new_feature.pdf)

## Dual 2D/3D similarity mechanics and Combined-Score

1. **Input standardization**: Query SMILES undergo kekulization, canonicalization, **protonation at pH 7.4**, and valence/aromaticity checking via JChem Web Services v18.29.0 and Open Babel (source: SwissTargetPrediction_updated_data_and_new_feature.pdf).
2. **2D similarity**: Pairwise **Tanimoto index** on **Open Babel FP2** path-based binary fingerprints, filtered at a newly defined noise-reduction threshold of **$T_c > 0.65$** (source: SwissTargetPrediction_updated_data_and_new_feature.pdf).
3. **3D similarity**: **20 conformers** are generated per molecule and encoded as **Electroshape 5D (ES5D)** float vectors capturing 5 atomic dimensions (3D Cartesian coordinates, partial charge, and lipophilic contribution); similarity is computed via a **Manhattan-distance-based metric** filtered at **$> 0.85$** (source: SwissTargetPrediction_updated_data_and_new_feature.pdf).
4. **Combined-Score & Target Probability**: A **multiple logistic regression** trained on size-stratified subsets of known actives weights the 2D and 3D similarities into a **Combined-Score** ($> 0.5$ predicts shared target activity), which is converted into a ranked target probability across up to 100 targets (top 15 displayed by default). Predictions inferred via orthologous/homologous proteins are explicitly tagged `(by homology)` (source: SwissTargetPrediction_updated_data_and_new_feature.pdf).
5. **Runtime & interoperability**: Slurm-queued backend returns human target predictions in **15–20 seconds** (>30% faster than 2014 despite 34% more ligands), with two-way interoperability icons linking to **SwissADME** and **SwissSimilarity** plus CSV/Excel/PDF/ZIP export of similar actives (source: SwissTargetPrediction_updated_data_and_new_feature.pdf).

## External validation (ChEMBL24 time-split)

Evaluated on **500 external compounds** newly introduced in **ChEMBL24** (absent from ChEMBL23; direct binders with $K_i, K_d, \text{IC}_{50}, \text{EC}_{50} < 1\,\text{nM}$, ChEMBL confidence score $> 3$, active on $\ge 2$ human targets, $< 80$ heavy atoms, single proteins or complexes) (source: SwissTargetPrediction_updated_data_and_new_feature.pdf):

- **Top-15 recovery**: **72%** (360/500 compounds had at least one true human target in the top 15), maintaining the 2014 ChEMBL17 benchmark (70%).
- **Rank-1 recovery**: **28%** of compounds had a true target at Rank 1—representing a **280-fold enrichment** over random picking across 2,092 human targets (mean 2.1 targets/compound).
- **Temporal drift demonstration**: Applying the **2014 model (ChEMBL16)** to the same 2019 ChEMBL24 test set caused top-15 recovery to plummet from 70% to **51%** (253/500), because newly drugged targets (e.g., opioid growth factor receptor-like protein 1, `CDK2/Cyclin A`) and novel chemotypes were absent from ChEMBL16 (source: SwissTargetPrediction_updated_data_and_new_feature.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: SwissTargetPrediction is a **free web server** (`www.swisstargetprediction.ch`, non-commercial CC BY-NC) built on commercial ChemAxon JChem + Open Babel with no downloadable local engine. In Bio_V2, an offline Python surrogate can replicate the dual-similarity paradigm using **RDKit** (pH 7.4 protonation + 2D Morgan/RDKit path FP with $T_c > 0.65$ + 3D USRCAT/Electroshape-like conformer vectors over curated ChEMBL actives) (source: SwissTargetPrediction_updated_data_and_new_feature.pdf).
- **Scientific guardrails**: (1) SwissTargetPrediction's probability represents **the probability for an already-bioactive molecule to hit a given protein—NOT the probability of being bioactive at all** (source: SwissTargetPrediction_updated_data_and_new_feature.pdf). (2) Performance degrades sharply over time as chemical/target space expands (72% $\rightarrow$ 51% across 5 years of ChEMBL growth), so offline Bio_V2 reference libraries must be periodically refreshed from current ChEMBL releases (source: SwissTargetPrediction_updated_data_and_new_feature.pdf).

## Related pages
- [[off-target-prediction-sea-and-safety44]]
- [[wang-2016-improving-sea-target-prediction]]
- [[target-prediction-similarity-ml-2020]]
- [[bowes-2012-safety44-profiling]]
- [[chembl-bioactivity-curation]]
- [[admet-prediction-platforms]]
