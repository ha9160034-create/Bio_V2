# Fu et al. (2024) — ADMETlab 3.0: Comprehensive ADMET Prediction Platform with Multi-Task DMPNN, API, and Uncertainty Estimation

**Summary**: Presents ADMETlab 3.0 (`https://admetlab3.scbdd.com`), expanding coverage to 119 endpoints (77 ML models trained on >400,000 curated molecules, 34 computable properties, 8 toxicophore rules) using multi-task Chemprop DMPNN coupled with RDKit 2D descriptors (`DMPNN-Des`), programmatic REST API access, and evidential / Monte Carlo dropout uncertainty quantification.
**Category**: QSAR-ADMET
**Sources**: gkae236.pdf
**Last updated**: 2026-12-11

---

## Motivation and Data Coverage

Preclinical drug discovery faces ~93% attrition, and >75% of clinical candidates fail—with ~40% of failures driven by undesirable ADME/PK and up to 30% by toxicity (source: gkae236.pdf). ADMETlab 3.0 expands ADMETlab 2.0 from 88 to **119 endpoints** (+31 new) and increases curated data volume $1.5\times$ to **>400,000 molecules** sourced from ChEMBL, PubChem, OCHEM, and peer-reviewed literature (source: gkae236.pdf):

- **Data curation**: Removed organometallics, isomeric mixtures, and chemical mixtures; neutralized salts; eliminated counterions; standardized to canonical SMILES (source: gkae236.pdf).
- **119-endpoint breakdown**: **21 physicochemical** (+4 new: $\text{p}K_a\text{(acid)}$, $\text{p}K_a\text{(base)}$, melting point, boiling point), **20 medicinal chemistry** (+7 computable), **9 absorption** (+2 new: human oral bioavailability $F_{50\%}$, PAMPA), **9 distribution** (+5 new: transmembrane transporter inhibitors), **14 metabolism** (+4 new: CYP inhibition, human liver microsomal stability), **2 excretion**, **36 toxicity** (+9 new: nephrotoxicity, neurotoxicity, ototoxicity, hematotoxicity, genotoxicity, hERG blockers, RPMI-8226 immunotoxicity, A549 & HEK293 cytotoxicity), and **8 toxicophore rules** (via Scopy, plus 6 frequent-hitter/PAINS filters) (source: gkae236.pdf).
- **Dataset expansions**: Caco-2 (+20%), $\log D_{7.4}$ (+20%), $\text{VD}_{ss}$ (+125%), and half-life $T_{1/2}$ (+20%; converted from classification to regression) (source: gkae236.pdf).

## Architecture: Multi-Task DMPNN-Des (Chemprop)

Replacing ADMETlab 2.0's Multi-Task Graph Attention (MGA / RGCN) architecture, ADMETlab 3.0 adopts **Chemprop's multi-task Directed Message Passing Neural Network (DMPNN)** concatenated with **RDKit 2D descriptors (`DMPNN-Des`)** (source: gkae236.pdf):

- **Why DMPNN-Des**: Bond-centered directed message passing avoids unnecessary message-passing loops and captures local topology, while concatenated RDKit 2D descriptors supply global size, shape, polarity, and functional-group context before a shared feed-forward neural network head (source: gkae236.pdf).
- **Training & validation**: 77 ML models (**59 classification, 18 regression**), each trained with Adam and Bayesian hyperparameter optimization across **5 repeated random 8:1:1 (train/val/test) splits**; evaluated by $R^2$, RMSE, MAE (regression) and ROC-AUC, ACC, MCC (classification) (source: gkae236.pdf).
- **Performance summary**:
  - *Regression (18 models)*: $R^2$ mainly **0.75–0.95** for existing 13 endpoints (lowest: $\text{LC}_{50}\text{FM}$ at **0.68**); 4 of 5 new endpoints achieved $R^2 = \mathbf{0.80\text{--}0.90}$, and $T_{1/2}$ reached $R^2 \approx \mathbf{0.70}$ (source: gkae236.pdf).
  - *Classification (59 models)*: ROC-AUC **0.72–0.99** for existing endpoints and **0.73–0.96** for new endpoints (source: gkae236.pdf).
  - *vs. MGA (ADMETlab 2.0)*: `DMPNN-Des`/`DMPNN` outperformed MGA on **47 of 59 classification tasks** (MGA beat DMPNN on only 4/27 ADME tasks and 7/32 toxicity tasks such as AMES, respiratory, nephrotoxicity, hERG 10 $\mu$M) and achieved consistently higher $R^2$ on regression tasks (source: gkae236.pdf).

## Uncertainty Quantification and API Integration

- **Regression uncertainty (Evidential Deep Learning)**: Uses Chemprop's `evidential_total` layer to output both **epistemic** and **aleatoric** uncertainty, calibrated against RMSE intervals (source: gkae236.pdf).
- **Classification uncertainty (Monte Carlo Dropout)**: Estimates prediction mean and variance across dropout-sampled sub-models; an uncertainty score above the **maximum Youden's index** threshold flags the prediction as **`low confidence`**, while below-threshold scores are **`high confidence`** (source: gkae236.pdf).
- **Django Ninja REST API**: Supports programmatic **Molecule Wash** (standardization, fragments, charge, tautomerism, isotope, stereochemistry) and **Off-website Batch Prediction** (all 119 properties as CSV + SVG structure + `taskid`). **Important**: Uncertainty estimates and confidence labels are accessible **exclusively via the API** (rate limit recommended: $\le 5$ requests/sec) (source: gkae236.pdf).
- **Throughput comparison (1,000 molecules)**: ADMETlab 3.0 completes in **87 s** (ADMETlab 2.0: 84 s; admetSAR 2.0: 267 s; FAF-Drugs4: 967 s; SwissADME: 1,560 s; pkCSM: 1,845 s; vNN-ADMET: 2,400 s), and is the **only** benchmarked free web platform offering built-in uncertainty estimation (source: gkae236.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: ADMETlab 3.0 can be queried programmatically via its **free public REST API** ($\le 5$ req/s, returning CSV + uncertainty labels), OR its exact modeling architecture (**Chemprop multi-task `DMPNN + RDKit 2D descriptors` + evidential uncertainty / MC dropout**) can be trained and run **100% offline in Python** using open-source `chemprop` and `rdkit` (source: gkae236.pdf).
- **Scientific guardrails**:
  - **Random-split optimism caveat**: ADMETlab 3.0's internal benchmarks use **random 8:1:1 splits**, which inflate $R^2$/AUC relative to scaffold or temporal splits on novel chemical series—always consult the API's **uncertainty / confidence flag** and cross-check against structural-frontier failure modes ([[scaffold-splits-admet-failures-2026]]) (source: gkae236.pdf; 2607.10729v1.pdf).
  - Non-commercial license (`CC BY-NC 4.0`) applies to the published platform; check licensing before commercial deployment (source: gkae236.pdf).

## Related pages
- [[admet-prediction-platforms]]
- [[daina-2017-swissadme]]
- [[pires-2015-pkcsm]]
- [[scaffold-splits-admet-failures-2026]]
- [[applicability-domain-and-splitting]]
