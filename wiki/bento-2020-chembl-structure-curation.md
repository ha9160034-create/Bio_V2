# Bento et al. (2020) — ChEMBL Open-Source Chemical Structure Curation Pipeline Using RDKit

**Summary**: Introduces the open-source `chembl_structure_pipeline` built on RDKit and MolVS, comprising three modules (`Checker`, `Standardizer`, and `GetParent`) used to validate, standardize, and strip salts/solvents/isotopes across ~1.9 million compounds in ChEMBL 26.
**Category**: QSAR-ADMET
**Sources**: An open source chemical structure curation.pdf
**Last updated**: 2026-12-11

---

## Core Architecture and Identifiers

Bento et al. (2020) replaced ChEMBL's legacy commercial structure curation pipeline with an open-source Python implementation built on RDKit (version 2019.09.2.0) and its C++ port of MolVS, distributed on GitHub (`chembl_structure_pipeline` v1.0.0), Conda, and via the ChEMBL Beaker webservices (`check`, `standardize`, `getParent`) (source: An open source chemical structure curation.pdf).

- **Primary structure representation**: Standardized **V2000 molfile**; canonical SMILES is generated only as a secondary structure (source: An open source chemical structure curation.pdf).
- **Uniqueness identifier**: **Standard InChI** and hashed **InChIKey** (InChI Trust v1.05). Because Standard InChI is tautomer-independent, different tautomers receive the same `CHEMBL_ID` (source: An open source chemical structure curation.pdf).
- **No canonical tautomerization**: Unlike PubChem (which uses OpenEye toolkits to generate isomeric canonical SMILES and canonical tautomers), ChEMBL deliberately avoids canonical tautomer generation because: (1) medicinal chemistry authors often depict the target-relevant tautomer; (2) tautomers interconvert experimentally; and (3) tautomer shifts can create or destroy stereocenters (e.g., R/S-thalidomide interconversion via the enol tautomer) (source: An open source chemical structure curation.pdf).
- **Known Standard InChI limitations**: Cannot recognize certain 1,5 keto-enol tautomers as identical, cannot distinguish *cis*/*trans* isomerism in organometallic complexes (e.g., cisplatin vs. transplatin), and does not support relative stereochemistry (only absolute or undefined) (source: An open source chemical structure curation.pdf).

## 1. Checker Component

The `Checker` validates structures prior to database loading and assigns a severity **penalty score** from 2 (lowest) to 7 (fatal) (source: An open source chemical structure curation.pdf):

| Penalty Score | Handling in ChEMBL | Key Error / Warning Conditions |
|---|---|---|
| **7 (Fatal)** | Molfile rejected; not loaded | `Error-9986` (cannot process aromatic bonds), illegal input, `InChI: Unknown element(s)` (e.g., `*`) |
| **6 (Severe)** | Loaded without molfile; top manual curation priority | All atoms have zero coordinates, `InChI: Accepted unusual valence(s)`, empty structure (`< 1` atom), 3D coordinates, unknown radical, $\ge 6$ atoms with identical coordinates, polymer info, V3000 molfile |
| **5 (Moderate)** | Loaded; second-tier manual curation priority | Stereo count mismatches where Molfile and InChI disagree (`InChI_RDKit/Mol`, `Mol/InChI/RDKit`, `RDKit_Mol/InChI`), illegal bond stereo flag (e.g., bond stereo `4`), illegal bond type, crossed bond in a ring, $\ge 2$ atoms with identical coordinates |
| **2 (Minor)** | Loaded; low priority | `InChI_Mol/RDKit` stereo mismatch, stereo bond in a ring, atom with multiple stereo bonds, stereo bond to a stereocenter, 3D flag set for 2D conformer, common InChI warnings (`Omitted undefined stereo`, `Charges were rearranged`, `Ambiguous stereo`, `Proton(s) added/removed`, `Not chiral`) |

### Cross-Database Checker Benchmarks
Applied to three uncurated test sets, **75.60%** of ChEMBL Literature compounds (147,008 total), **59.95%** of SureChEMBL patent compounds (520,174 total), and **59.70%** of raw PubChem deposited SIDs (297,864 total) returned no errors (source: An open source chemical structure curation.pdf). Excluding score-2 InChI warnings, 4–11% of compounds required correction: PubChem had the highest rate of fatal/severe issues (0.45% score 7; 3.14% score 6, notably 5,824 empty structures and 2,155 unusual valences), while SureChEMBL showed elevated V3000 molfiles (594), unknown radicals (187), and illegal bond stereo flags (1,054) (source: An open source chemical structure curation.pdf). Running `Checker` across all ~1.9M compounds in ChEMBL 26 flagged 69 score-6 compounds and ~2,500 score-5 compounds (including 632 crossed bonds in rings and 259 overlapping-coordinate pairs) for manual curation (source: An open source chemical structure curation.pdf).

## 2. Standardizer Component

Based on FDA/IUPAC guidelines, `Standardizer` first sets an **exclude flag** (no standardization attempted) for molecules containing **$> 7$ boron atoms** or any of 69 transition/lanthanide/actinide/heavy metals (e.g., `Fe`, `Pt`, `Au`, `Pd`, `Ru`, `Hg`, `Pb`, `Ge`, `Sb`) because V2000 molfiles cannot accurately represent coordination bonds (source: An open source chemical structure curation.pdf). For all other molecules, it executes 7 deterministic operations (source: An open source chemical structure curation.pdf):

1. **Standardize unknown stereochemistry**: Convert wiggly bonds on $sp^3$ carbons to flat/no-stereo bonds; convert wiggly/either *cis*/*trans* double bonds to crossed bonds.
2. **Clear S-Group data** from the molfile.
3. **Kekulize** the structure.
4. **Remove explicit hydrogens**, preserving only: (a) isotopic H (e.g., D/T), (b) wedged/dashed H, (c) chiral H bonded to tetrahedral stereocenters, and (d) H on atoms in non-default valence states (e.g., phosphinic acid).
5. **Normalize functional groups**: Fix hypervalent nitro groups; convert covalently drawn alkali metals bonded to O/N to ionic forms (`NaO` $\to$ `Na+ O-`); fix incorrect amide tautomers (`N=COH` $\to$ `HNC(=O)`); convert sulfoxides to charge-separated form; standardize diazonium N to `N+`; ensure quaternary N, trivalent O, trivalent S, and unbonded halogens carry formal charges.
6. **Neutralize** overall charge canonically by adding/removing or shifting protons (including across components).
7. **Straighten** triple bonds and allenes.

Standardization changed Standard InChIKeys for **< 2%** of compounds across all three benchmarks: **0.19%** (SureChEMBL), **0.21%** (ChEMBL Literature), and **1.50%** (PubChem), predominantly in the protonation layer due to charge neutralization (source: An open source chemical structure curation.pdf). Comparing ChEMBL vs. PubChem standardization on 3,071 approved drugs from ChEMBL 25 yielded only **97** differing Standard InChIKeys, primarily due to PubChem's canonical tautomerization and explicit-hydrogen representation (source: An open source chemical structure curation.pdf).

## 3. GetParent Component

`GetParent` strips **isotopes**, **solvents** (curated list of **9 solvents**), and **salts** (curated list of **162 salts** derived from the USAN Council pharmacological salt list, matched regardless of charge state, stereochemistry, or *cis*/*trans* isomerism), then re-neutralizes the parent (source: An open source chemical structure curation.pdf).

- **Edge cases handled**:
  - **2:1 complexes** (e.g., atorvastatin calcium): Deduplicates identical remaining organic fragments into a single parent molecule (source: An open source chemical structure curation.pdf).
  - **Quaternary ammonium salts**: Counterion is stripped, but permanent positive charge on quaternary N is retained (source: An open source chemical structure curation.pdf).
  - **True mixtures** (e.g., Co-trimoxazole = trimethoprim + sulfamethoxazole) and **all-salt mixtures** (e.g., NaCl, sodium citrate): Preserved intact as multicomponent parents (source: An open source chemical structure curation.pdf).
  - **Organometallics** (e.g., transplatin `N.N.[Cl-].[Cl-].[Pt+2]`): Solvents and isotopes are stripped, but salts are **not** removed to avoid destroying disconnected coordination complexes (source: An open source chemical structure curation.pdf).
- **Scale in ChEMBL 26**: Out of 1,855,624 compounds analyzed, **101,428 (~6%)** were multicomponent (98,126 parent+salt, 1,470 true mixtures, 1,031 parent+salt+solvent, 557 parent+solvent, 243 only salts, 1 only solvent), yet those ~6% accounted for **over 1 million bioactivity records** (source: An open source chemical structure curation.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Fully offline in Python via `pip install chembl_structure_pipeline` (depends only on `rdkit`), or directly via `rdkit.Chem.MolStandardize`. No external API required (though ChEMBL Beaker REST API is also available) (source: An open source chemical structure curation.pdf).
- **Scientific guardrails**:
  - Always run `checker.check_molblock` before QSAR/ADMET featurization and reject or flag penalty scores 6–7 (and review score-5 stereo mismatches) (source: An open source chemical structure curation.pdf).
  - Exclude inorganic/organometallic compounds (`exclude_flag`) from standard 2D Morgan/RDKit descriptor models, as V2000/SMILES representations break coordination bonds (source: An open source chemical structure curation.pdf).
  - Remember that `chembl_structure_pipeline` standardizes to **neutral parent forms** for database registration and 2D QSAR, whereas 3D [[ligand-preparation-and-protonation]] for docking/MD requires subsequent physiological pH (~7.4) protonation and tautomer enumeration (source: An open source chemical structure curation.pdf).

## Related pages
- [[chemical-structure-curation-rdkit]]
- [[chembl-bioactivity-curation]]
- [[zdrazil-2024-chembl-2023]]
- [[ligand-preparation-and-protonation]]
- [[qsar-modeling-and-oecd-principles]]
