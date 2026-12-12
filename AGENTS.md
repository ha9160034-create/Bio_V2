## Code & Pipeline Development Rules (Wiki as Mandatory Brain)

When developing, extending, or maintaining the Python code for **Bio-Impact Analyzer (`Bio_V2`)** across Molecular Docking, Molecular Dynamics (MD), Binding Pocket Functional Classification, QSAR/ADMET, Comprehensive Toxicity, and Off-Target Safety:

1. **Mandatory Wiki Lookup Before Coding**:
   - NEVER invent simulation parameters, CLI commands, druggability/toxicity thresholds, SMARTS alerts, API schemas, or physical/ML workflows from general training memory.
   - Before writing or modifying any script in the `docking/`, `md/`, `pockets/`, `qsar/`, `admet/`, `toxicity/`, `offtarget/`, or `safety/` packages, read the relevant concept and protocol pages in `wiki/`:
     - **Docking, Scoring & Pose Selection**: `wiki/autodock-vina.md`, `wiki/docking-failure-modes.md`, `wiki/deep-learning-docking.md`, `wiki/structure-based-generative-design-and-kinetics-ml.md`.
     - **MD Engine & Setup**: `wiki/gromacs-protein-ligand-protocol.md`, `wiki/molecular-dynamics-simulation.md`, `wiki/simulation-and-benchmark-best-practices.md`.
     - **Small-Molecule Topology**: `wiki/open-force-field-and-ligand-parameterization.md`, `wiki/force-fields.md`.
     - **Post-MD Analysis & Rescoring**: `wiki/mm-pbsa-and-mm-gbsa.md`, `wiki/binding-free-energy.md`, `wiki/binding-kinetics.md`.
     - **Tab 4 — Pocket Functional Classification**: `wiki/binding-site-detection.md`, `wiki/fpocket-and-mdpocket.md`, `wiki/p2rank-pocket-detection.md`, `wiki/pocket-druggability.md`, `wiki/active-site-classification-mcsa.md`, `wiki/allosteric-site-prediction.md`, `wiki/cryptic-and-allosteric-pockets.md`, `wiki/pocket-similarity.md`.
     - **Tab 4 — QSAR, Curation & ADMET**: `wiki/chemical-structure-curation-rdkit.md`, `wiki/chembl-bioactivity-curation.md`, `wiki/qsar-modeling-and-oecd-principles.md`, `wiki/applicability-domain-and-splitting.md`, `wiki/molecular-ml-benchmarks-tdc-moleculenet.md`, `wiki/admet-prediction-platforms.md`.
     - **Tab 4 — Comprehensive Toxicity**: `wiki/herg-cardiotoxicity.md`, `wiki/dili-hepatotoxicity.md`, `wiki/mutagenicity-ames-and-toxicophores.md`, `wiki/acute-toxicity-ld50-ghs-and-protox.md`, `wiki/adverse-outcome-pathways-aop.md`, `wiki/clinical-toxicity-clintox-and-sider.md`, `wiki/drug-drug-interaction-prediction.md`.
     - **Tab 4 — Off-Target & Safety Profiling**: `wiki/off-target-prediction-sea-and-safety44.md`, `wiki/chemical-screening-artifacts.md`.

2. **Strict Biophysical Guardrails (Tabs 2 & 3 — Docking & MD)**:
   - **Unit Cell**: Default to rhombic dodecahedral geometry (`-bt dodecahedron -d 1.0`) to save ~23% solvent volume.
   - **Restraints & Thermostats**: Restrain ligand heavy atoms during solvent equilibration, and merge protein and ligand into a single thermostat coupling group (`tc-grps = Protein_Ligand Water_and_ions`).
   - **Ensemble Validity**: Use Bussi velocity-rescaling (`v-rescale`) or Nosé–Hoover for temperature coupling. NEVER use the Berendsen thermostat/barostat in production simulations.
   - **Trajectory Processing**: Always apply periodic boundary condition (PBC) re-wrapping (`trjconv -pbc mol -ur compact`) before calculating RMSD, RMSF, or H-bonds.

3. **Strict Implementation Guardrails (Tab 4 — Functional Pocket, QSAR & Comprehensive Safety)**:
   - **Pocket Detection & Classification**:
     - Pair `P2Rank` (high orthosteric recall) with `fpocket`/`mdpocket` (high allosteric recall and MD ensemble tracking over ≥200 frames). NEVER rely solely on 3D deep learning pocket finders for allosteric sites.
     - Enforce `PockDrug` residue-count guardrails (`<10` residues flagged as likely decoy/inert cavity; `>=14` residues reliable) and cross-check orthosteric sites against `M-CSA`/`UniProt` catalytic annotations and allosteric candidates against `PASSer`/`AlloPred`/`ASD2023`.
     - Always evaluate pocket druggability generalization with Applicability Domain checks (e.g., `PocketBagger` Isolation Forest AD) and sequence-identity-aware splits (`<=30%` via MMseqs2).
   - **QSAR, Structure Curation & Applicability Domain (OECD)**:
     - Standardize every input SMILES via `chembl_structure_pipeline` (salt stripping, parent standardization, charge neutralization) and deduplicate on post-desalt `InChIKey` **before** any train/test split to prevent data leakage.
     - Never mix incompatible ChEMBL bioactivity endpoints (`IC50` vs `Ki`/`Kd`); filter on `ASSAY_TYPE`, `confidence_score`, and curated `pChEMBL` values.
     - Never rely on `Scaffold Split` alone as proof of generalization; always attach a **dual-axis Applicability Domain** (Morgan/ECFP4 `Tanimoto` similarity + physicochemical descriptor density) and surface out-of-domain warnings in every prediction output.
   - **ADMET & Multi-Endpoint Toxicity**:
     - Use imbalanced-aware metrics (`PRC-AUC`, `MCC`, balanced accuracy) rather than raw accuracy for skewed toxicity datasets (`TDC`, `MoleculeNet`).
     - **hERG**: Pair HTS-imbalanced ML models + AD triage (`ISE-map`) with $\ge 30\times$ free-$C_{\max}$ safety margin interpretation (and optional cryo-EM `7CN1` multi-pose docking for out-of-domain scaffolds).
     - **DILI**: Combine structure-based `DILIst`/`DILIrank` models with `Rule-of-Two` (daily dose $\ge 100\text{ mg}$ & $\log P \ge 3$) and liver AOP sub-models (BSEP inhibition, Nrf2 oxidative stress, mitochondrial toxicity).
     - **Mutagenicity (AMES) & Acute/AOP**: Follow ICH M7 consensus (statistical QSAR + rule-based toxicophores), explicitly noting Ames does not cover clastogenicity/aneugenicity. Never treat structural alerts (toxicophores) or AOP MIE/Tox21 hits alone as definitive *in vivo* apical toxicity.
     - **Clinical Safety**: Prefer target-biology-informed risk (`PrOCTOR` / `SIDER 4`) over QED/Lipinski rules alone when flagging clinical trial toxicity.
   - **Off-Target & DDI**:
     - Anchor off-target screening on the **Safety44** secondary pharmacology panel using multi-fingerprint `SEA` + `Morgan2 maxTC` (`SwissTargetPrediction`-style), and explicitly flag predictions with `maxTC < 0.33` as low-confidence/unreliable.
     - For `DDI` models (e.g., `CSK-DDI`), pair Tier-1 CYP/Safety44 alerts with explicit cold-start uncertainty warnings for unseen drugs.

4. **Mandatory Traceability**:
   - Add a top docstring/comment in every generated Python module citing the specific `wiki/*.md` pages used to design its workflow, parameters, and guardrails.
