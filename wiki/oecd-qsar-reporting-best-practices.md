# Piir et al. (2018) — Best Practices for QSAR Model Reporting

**Summary**: Systematic audit of 1,533 published QSAR articles across 79 JRC/REACH endpoints revealing that only 42.5% are potentially reproducible (and only 10% for non-MLR machine learning models), accompanied by a 4-part QSAR reporting checklist aligned with OECD regulatory validation principles and the QsarDB archival standard.
**Category**: QSAR-ADMET
**Sources**: ehp-126-126001.pdf
**Last updated**: 2026-12-11

---

## Audit Scope and Reproducibility Criteria

Piir et al. (2018) audited **1,533 peer-reviewed QSAR articles** (screened from 6,254 Web of Science hits up to 31 December 2015) covering **79 individual JRC QSAR Model Database / EU REACH endpoints** across five domains (source: ehp-126-126001.pdf). An article was classified as **potentially reproducible** only if it reported all four mandatory technical components (source: ehp-126-126001.pdf):

1. Complete **mathematical representation** and statistical parameters of the model(s);
2. **Chemical structures** (in the format used for modeling);
3. **Experimental endpoint values**;
4. **Calculated descriptor values** (predicted endpoint values are a 5th strongly recommended check to verify recalculation accuracy).

## Reproducibility Across Endpoint Domains and Algorithms

Overall, only **42.5%** of published QSAR articles (615 fully + 36 partially reproducible out of 1,533; 882 non-reproducible) met minimal technical completeness—an optimistic upper bound since actual re-engineering often uncovers copy-paste errors or undocumented preprocessing (source: ehp-126-126001.pdf).

| Endpoint Group (JRC/REACH) | Articles Reviewed | Potentially Reproducible (%) | Median Dataset Size (Min–Max) | Most Modeled Endpoints |
|---|---|---|---|---|
| **Physical & Chemical Properties** | 777 (>50%) | **39.38%** (287 full + 19 mix) | 90 (5–58,400) | Boiling point (145), water solubility (131), $\log P$ (110), melting point (67), vapor pressure (65) (source: ehp-126-126001.pdf) |
| **Environmental Fate** | 215 | **52.09%** (106 full + 6 mix) | 53 (4–1,938) | Bioconcentration (23%), biodegradation (22%), $K_{oc}$ (18%), abiotic degradation in air (15%) & water (14%) (source: ehp-126-126001.pdf) |
| **Ecotoxicity** | 261 | **55.94%** (144 full + 2 mix) | 42 (4–1,657) | Acute fish toxicity (40%), algae (22%), *Daphnia* (20%) (source: ehp-126-126001.pdf) |
| **Human Health** | 142 | **30.28%** (40 full + 3 mix) | 69 (4–19,571) | Carcinogenicity (40), skin sensitization (28), eye irritation (15), mutagenicity (14) (source: ehp-126-126001.pdf) |
| **Toxicokinetics (ADME)** | 138 | **31.88%** (38 full + 6 mix) | 103 (5–20,795) | GI absorption (38%), skin penetration (25%), BBB penetration (20%), plasma protein binding (12%) (source: ehp-126-126001.pdf) |
| **Total** | **1,533** | **42.5%** (615 full + 36 mix) | Mostly $< 100$ (congeneric) | 54 of 79 endpoints restored in QSARDB Repository (65 DOIs) (source: ehp-126-126001.pdf) |

- **Algorithm reproducibility gap ("black box problem")**: Multilinear regression (MLR, used 1,235 times) had a **51%** potential reproducibility rate, whereas **all other ML algorithms combined (ANN [226], SVM [77], k-NN [42], DT [39], RF [35], etc.) achieved only 10%** (source: ehp-126-126001.pdf). In Human Health and Toxicokinetics, **0% of ANN and SVM models** were reproducible due to omitted neuron weights and support vectors (source: ehp-126-126001.pdf).
- **OECD alignment**: Transparent technical completeness directly underpins OECD (2007) regulatory validation (including REACH and EU Cosmetics Regulation) because independent verification of calculations and Applicability Domain is impossible without full data and model serialization; thus at most 42.5% of published QSARs could potentially comply with OECD principles (source: ehp-126-126001.pdf).

## Four-Part QSAR Reporting Best-Practice Checklist

Piir et al. (2018) define a minimal 4-part checklist for authors, reviewers, and regulators (source: ehp-126-126001.pdf):

1. **Chemicals**: Provide consistent names and identifiers (CAS, InChI), exact chemical structures in the format used during modeling (explicitly documenting salt stripping, mixtures, tautomers, stereoisomers), and 3D coordinates whenever conformation-dependent descriptors are used (source: ehp-126-126001.pdf).
2. **Properties**: Provide machine-readable experimental values (CSV/TSV, never PDF-only tables), exact endpoint definitions (species, units, protocol), provenance/original references, and whether values are native or transformed/synthetic (source: ehp-126-126001.pdf).
3. **Descriptors**: Provide calculated descriptor values, unambiguous descriptor names/abbreviations, full preprocessing/normalization workflow, and exact descriptor software **name and version** (source: ehp-126-126001.pdf).
4. **Models**: Provide the complete mathematical representation (or serialized executable model, e.g., via the open **QsarDB** zip archive format), predicted values for both training and validation sets (to detect copy-paste or preprocessing mismatches), and exact modeling software **name, version, and hyperparameters** (source: ehp-126-126001.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: All 4 checklist items can be enforced automatically offline in Python by serializing every `Bio_V2` QSAR/ADMET model bundle with: (1) standardized SMILES + InChIKey + RDKit version, (2) raw & transformed endpoint CSV with units/sources, (3) exact descriptor/fingerprint config + `rdkit`/`scikit-learn`/`xgboost` versions, and (4) serialized model artifact + training/test predictions (source: ehp-126-126001.pdf).
- **Scientific guardrails**:
  - Never adopt a published literature QSAR equation or ML model into `Bio_V2` unless its training structures, preprocessing/normalization parameters, descriptor software version, and validation predictions can be independently verified (source: ehp-126-126001.pdf).
  - Always store predicted values for the training and test sets alongside serialized models to enable automated regression-test verification across software upgrades (source: ehp-126-126001.pdf).

## Related pages
- [[qsar-modeling-and-oecd-principles]]
- [[cherkasov-2014-qsar-modeling]]
- [[neves-2018-qsar-virtual-screening]]
- [[chemical-structure-curation-rdkit]]
- [[applicability-domain-and-splitting]]
