# Banerjee et al. (2024) — ProTox 3.0: Webserver for Chemical Toxicity Prediction

**Summary**: ProTox 3.0 is a free, open-access computational toxicology web server combining molecular similarity, pharmacophore matching, fragment propensities, and Random Forest machine learning models to predict 61 toxicity endpoints across acute oral toxicity, organ toxicity, clinical/ecotoxicity endpoints, Tox21 AOP pathways, 14 molecular initiating events (MIEs), 6 CYP metabolism isoforms, and 15 Novartis safety off-targets.
**Category**: Toxicity-OffTarget
**Sources**: gkae303.pdf
**Last updated**: 2026-12-11

---

## Platform architecture and scope

ProTox 3.0 (`https://tox.charite.de`, no login required; Python API template available at `protox3_api.py`) accepts PubChem names, canonical SMILES, or drawn 2D structures and outputs predicted toxicity classes, confidence scores, the 3 most similar database compounds, toxicity radar plots, and active/inactive network plots downloadable as CSV, PDF, or images (source: gkae303.pdf).

- **Seven-tier endpoint taxonomy (61 total models: 28 new + 33 updated from ProTox-II)**:
  1. **Acute oral toxicity (1 model, 6 GHS classes)**: Predicts rodent oral $\text{LD}_{50}$ (mg/kg) and toxicity class using chemical similarity and toxic fragment propensities derived from the updated **SuperToxic** database (source: gkae303.pdf).
  2. **Organ toxicity (5 models)**: Hepatotoxicity (DILI, from ProTox-II) plus 4 new models—**neurotoxicity**, **nephrotoxicity**, **cardiotoxicity** (hERG blockers from 5,252 ChEMBL $\text{IC}_{50}/K_i$ compounds), and **respiratory toxicity** (source: gkae303.pdf).
  3. **Toxicological endpoints (8 models)**: Carcinogenicity, mutagenicity, cytotoxicity, immunotoxicity (updated from ProTox-II) plus 4 new models—**blood–brain barrier (BBB) permeability**, **ecotoxicity** (fish, daphnids, algae), **clinical toxicity** (curated from **ClinTox** withdrawal/failure data), and **nutritional toxicity** (food-relevant chemicals) (source: gkae303.pdf).
  4. **Toxicological pathways / AOPs (12 models)**: Tox21 high-throughput panel (~10,000 chemicals) covering **7 nuclear receptor (NR)** pathways and **5 stress response (SR)** pathways (source: gkae303.pdf).
  5. **Molecular Initiating Events — MIEs (14 new models)**: Thyroid hormone receptors (`THRα`, `THRβ`), transthyretin (`TTR`), ryanodine receptor (`RYR`), `GABAR`, `NMDAR`, `AMPAR`, kainate receptor (`KAR`), acetylcholinesterase (`AChE`), `CAR`, `PXR`, NADH-quinone oxidoreductase (`NADHOX`), voltage-gated sodium channel (`VGSC`), and $\text{Na}^+/\text{I}^-$ symporter (`NIS`) (source: gkae303.pdf).
  6. **Phase I metabolism (6 new models)**: `CYP1A2`, `CYP2C19`, `CYP2C9`, `CYP2D6`, `CYP3A4`, and `CYP2E1` (collectively accounting for >90% of clinical drug metabolism) (source: gkae303.pdf).
  7. **Toxicity off-targets (15 models)**: Pharmacophore- and ligand-similarity models against 15 protein targets from the **Novartis in vitro safety panels** (e.g., androgen receptor, amine oxidase A, glucocorticoid receptor, progesterone receptor A) (source: gkae303.pdf).

## Modeling methodology and software stack

- **Algorithms & features**: The 28 new models were trained using **Random Forest (RF)** and Deep Neural Networks across **8 data sampling methods** (224 candidate models constructed; best selected per endpoint), including `SMOTEVDM`, `SMOTETC`, `kMedoids1`, `kMedoids2`, and random oversampling (`randOS`). RF consistently avoided overfitting and outperformed deep learning models (source: gkae303.pdf).
- **Molecular fingerprints**: Evaluated **Morgan circular fingerprints** (RDKit) and **modified MACCS / pre-trained maximum common feature (MCF)** fingerprints; modified MACCS performed slightly better across most validation sets (source: gkae303.pdf).
- **Validation & stack**: Stratified 10-fold cross-validation (`RandomizedSearchCV` in `scikit-learn`) plus independent external validation. Backend uses Python (`RDKit`, `scikit-learn`), KNIME for structure standardization, MySQL + MyChem/Open Babel, PHP/Apache, and Redis for API queueing (source: gkae303.pdf).

## External validation benchmarks (selected new models)

| Category | Endpoint | Sampling | External ACC (%) | External AUROC | External SE (%) | External SP (%) |
|---|---|---|---|---|---|---|
| Organ | Neurotoxicity | SMOTEVDM | 80.00 | 0.91 | 83.10 | 78.88 |
| Organ | Nephrotoxicity | kMedoids2 | 78.00 | 0.89 | 83.30 | 78.90 |
| Organ | Cardiotoxicity (hERG) | SMOTETC | 89.00 | 0.95 | 87.00 | 88.20 |
| Organ | Respiratory toxicity | randOS | 88.90 | 0.93 | 88.00 | 85.90 |
| Endpoint | BBB permeability | SMOTETC | 97.10 | 0.91 | 96.00 | 93.00 |
| Endpoint | Ecotoxicity | SMOTEVDM | 81.24 | 0.85 | 80.00 | 81.00 |
| Endpoint | Clinical toxicity (ClinTox) | kMedoids2 | 79.87 | 0.87 | 82.57 | 78.50 |
| Endpoint | Nutritional toxicity | kMedoids1 | 84.70 | 0.85 | 73.60 | 85.60 |
| MIE (range) | 14 MIE targets (`THRα`–`NIS`) | Various | 85.70–99.70 | 0.91–0.99 | 70.80–97.89 | 85.00–99.30 |
| Metabolism | `CYP1A2`–`CYP2E1` (6 isoforms) | Various | 80.00–95.00 | 0.85–0.97 | 61.00–95.00 | 79.00–97.00 |

(source: gkae303.pdf)

- **Application case**: For the withdrawn anabolic steroid **methandrostenolone**, ProTox 3.0 predicted acute oral toxicity **Class 4** ($\text{LD}_{50} = 1,000\,\text{mg/kg}$, 100% accuracy), active liver/neuro/respiratory/clinical/immunotoxicity and BBB permeability, four active Tox21 pathways (`NR-AR`, `NR-AR-LBD`, `NR-ER`, `NR-ER-LBD` at probability 1.0), MIE `AChE`, `CYP2C9`, and 4 Novartis off-targets (source: gkae303.pdf).

## Limitations noted by authors

- Although ProTox 3.0 incorporates structural alerts and toxicophores internally, it currently lacks intuitive atom-level visualization of toxic fragments within query molecules (planned for future updates) (source: gkae303.pdf).
- Expanding mechanistic AOP network integration will require larger curated AOP datasets combined with network pharmacology (source: gkae303.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: ProTox 3.0 is an **external web server / API** (`https://tox.charite.de`, `protox3_api.py` via Redis queue) with no open-source local model weights; Bio_V2 can optionally query it via API for secondary profiling, while local offline equivalents should be trained with `RDKit` (MACCS/Morgan) + `scikit-learn` Random Forest + imbalance-aware sampling (`SMOTE`/`kMedoids`) on public TDC/Tox21/ClinTox datasets (source: gkae303.pdf).
- **Scientific guardrails**: Note that ProTox 3.0 external validation uses random/stratified splits and balanced sampling (`SMOTETC`, `randOS`), which can yield optimistic AUROC/ACC compared to strict scaffold splits; also note `CYP2C9` external sensitivity is relatively low (61.00%) despite 0.97 AUROC (source: gkae303.pdf).

## Related pages
- [[acute-toxicity-ld50-ghs-and-protox]]
- [[adverse-outcome-pathways-aop]]
- [[clinical-toxicity-clintox-and-sider]]
- [[herg-cardiotoxicity]]
- [[admet-prediction-platforms]]
- [[off-target-prediction-sea-and-safety44]]
