# Chemical Structure Curation Using RDKit

**Summary**: Standardized open-source protocol for validating, normalizing, desalting, neutralizing, and deduplicating small-molecule structures prior to QSAR/ADMET modeling—combining Fourches et al. curation rules with the ChEMBL RDKit `chembl_structure_pipeline` (`Checker`, `Standardizer`, `GetParent`).
**Category**: QSAR-ADMET
**Sources**: An open source chemical structure curation.pdf; The ChEMBL Database in 2023 a drug discovery platform spanning multiple bioactivity data types and time periods.pdf; nihms553656.pdf; fphar-09-01275.pdf; gkae236.pdf
**Last updated**: 2026-12-11

---

## Why Structure Curation Is Mandatory

Uncurated chemical databases contain pervasive structural errors—0.1%–3.4% across public/commercial repositories, up to 8% in WOMBAT, and ~2 annotation errors per medicinal chemistry paper (source: nihms553656.pdf). In raw deposited PubChem SIDs and SureChEMBL patents, ~40% of structures trigger RDKit/InChI checker warnings, with 3.6% of raw PubChem structures showing severe/fatal errors (empty structures, unknown `*` elements, unusual valences, overlapping coordinates) (source: An open source chemical structure curation.pdf). Furthermore, ~6% of ChEMBL compounds (101,428 of 1.86M in v26) are multicomponent salts/solvates/mixtures, yet account for **>1 million bioactivity records**—meaning naive desalting without deduplication silently leaks identical parent molecules across training and test splits (source: An open source chemical structure curation.pdf; nihms553656.pdf).

## Three-Stage RDKit Pipeline (`chembl_structure_pipeline`)

Developed by EMBL-EBI and Greg Landrum using RDKit and its C++ MolVS port, `chembl_structure_pipeline` provides the community standard for automated structure curation (source: An open source chemical structure curation.pdf; The ChEMBL Database in 2023 a drug discovery platform spanning multiple bioactivity data types and time periods.pdf):

### Stage 1: `Checker` (Validation & Penalty Scoring)
Assigns severity penalty scores from **2 (minor)** to **7 (fatal)** before standardization (source: An open source chemical structure curation.pdf):
- **Score 7 (Reject)**: Unparseable aromatic bonds (`Error-9986`), illegal input, unknown elements (`*`).
- **Score 6 (Quarantine / Reject for ML)**: Empty structures, all-zero coordinates, unusual valences, unknown radicals, $\ge 6$ overlapping atoms, polymer tags, 3D/V3000 molfile flags.
- **Score 5 (Flag / Review)**: Stereocenter count mismatches between Molfile, InChI, and RDKit; illegal bond stereo flags; crossed double bonds in small rings; $\ge 2$ identical atom coordinates.
- **Score 2 (Log)**: Minor stereo-drawing warnings and benign InChI messages (`Charges were rearranged`, `Omitted undefined stereo`).

### Stage 2: `Standardizer` (FDA/IUPAC Normalization)
1. **Inorganic / Organometallic Exclusion**: Flag and exclude molecules with **$> 7$ boron atoms** or any of 69 transition/lanthanide/actinide/heavy metals (`Fe`, `Pt`, `Pd`, `Au`, `Ru`, `Hg`, `Pb`, `Ge`, `Sb`, etc.) because V2000 molfiles and SMILES cannot reliably encode coordination bonds (source: An open source chemical structure curation.pdf; nihms553656.pdf).
2. **Seven Deterministic Operations**: (1) standardize unknown $sp^3$ and *cis*/*trans* stereobonds; (2) clear S-Group data; (3) kekulize; (4) remove explicit hydrogens *except* isotopic H, wedged/dashed H, chiral H, and non-default-valence H; (5) normalize functional groups (hypervalent nitro, covalent alkali-metal O/N bonds $\to$ ionic, incorrect amide tautomers `N=COH` $\to$ `HNC(=O)`, charge-separated sulfoxides, diazonium `N+`, quaternary N, trivalent O/S, isolated halide anions); (6) canonically neutralize charges; (7) straighten triple bonds and allenes (source: An open source chemical structure curation.pdf).

### Stage 3: `GetParent` (Salt, Solvent, and Isotope Stripping)
- Strips isotopes, **9 defined solvents**, and **162–163 USAN-derived pharmacological salts** (matching regardless of charge state or stereochemistry), then re-neutralizes the organic parent (source: An open source chemical structure curation.pdf; The ChEMBL Database in 2023 a drug discovery platform spanning multiple bioactivity data types and time periods.pdf).
- **Critical edge cases**: Deduplicates 2:1 salt complexes (e.g., atorvastatin calcium) to a single parent; preserves permanent positive charge on quaternary ammonium parents; preserves genuine therapeutic mixtures (e.g., Co-trimoxazole) and all-salt compounds; does **not** strip salts from organometallics (e.g., transplatin) (source: An open source chemical structure curation.pdf).

## Tautomer Policy, Identifiers, and Duplicate Handling

- **Standard InChI/InChIKey vs. Canonical Tautomers**: ChEMBL uses **Standard InChI/InChIKey** (tautomer-independent) for uniqueness and deliberately avoids canonical tautomerization (unlike PubChem), because tautomer shifts can alter or destroy chiral centers (e.g., R/S-thalidomide) and override medicinal-chemistry binding tautomers (source: An open source chemical structure curation.pdf). Note that Standard InChI fails on some 1,5 keto-enol tautomers, organometallic *cis*/*trans* isomers, and relative stereochemistry (source: An open source chemical structure curation.pdf).
- **Post-curation deduplication (Fourches protocol)**:
  - Deduplicate by standardized **InChIKey** (or connectivity-block InChIKey when ignoring stereochemistry).
  - *Identical activities*: keep one record.
  - *Conflicting activities*: discard known erroneous records; drop salt-derived duplicates in favor of the tested parent; aggregate true experimental replicates (median for regression; majority vote with ties dropped for binary classification) (source: nihms553656.pdf; 2607.10729v1.pdf).
  - *True mixtures & stereoisomeric mixtures*: Delete multi-component mixtures of similar-MW organics unless the single active component is known (source: nihms553656.pdf; gkae236.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: 100% offline in Python via `chembl_structure_pipeline` (`checker`, `standardizer`, `get_parent_molblock`) + `rdkit.Chem.inchi.MolToInchiKey` (source: An open source chemical structure curation.pdf).
- **Scientific guardrails**:
  - **QSAR/ADMET vs. Docking/MD protonation boundary**: `chembl_structure_pipeline` outputs **neutralized parent structures** ideal for 2D QSAR/ADMET fingerprints and database deduplication. For 3D docking or MD, `Bio_V2` must subsequently run pH 7.4 ionization and tautomer enumeration ([[ligand-preparation-and-protonation]]) (source: An open source chemical structure curation.pdf).
  - **Always deduplicate AFTER `GetParent`**, never before, and **always before train/val/test splitting** to prevent salt/parent train–test leakage (source: nihms553656.pdf; 2607.10729v1.pdf).
  - Reject Checker penalty scores 6–7 automatically and log score-5 stereo mismatches for review (source: An open source chemical structure curation.pdf).

## Related pages
- [[bento-2020-chembl-structure-curation]]
- [[chembl-bioactivity-curation]]
- [[qsar-modeling-and-oecd-principles]]
- [[ligand-preparation-and-protonation]]
- [[applicability-domain-and-splitting]]
