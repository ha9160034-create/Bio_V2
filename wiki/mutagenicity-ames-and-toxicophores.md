# Mutagenicity, Ames Testing, and Toxicophores

**Summary**: Biological and regulatory foundations of bacterial Ames mutagenicity (OECD TG 471, ICH M7/S2/S1B), public datasets (Hansen, Xu/TDC, ISSSTY), mutagenic toxicophores and 3D planarity/steric-detoxification SAR, and consensus QSAR/GNN/read-across models approaching the ~85% experimental reproducibility ceiling.
**Category**: Toxicity-OffTarget
**Sources**: RA-016-D6RA05786A.pdf; fchem-13-1632046.pdf; toxics-13-00525.pdf; gkae303.pdf
**Last updated**: 2026-12-11

---

## Genotoxicity hierarchy and regulatory standards

Genotoxicity encompasses three mechanistically distinct endpoints: **(i) gene/point mutations** (base-pair substitutions and frameshifts), **(ii) clastogenicity** (structural chromosomal aberrations), and **(iii) aneugenicity** (numerical chromosomal changes) (source: RA-016-D6RA05786A.pdf). Because carcinogenicity is treated as a **non-threshold** hazard (a single DNA lesion can initiate neoplasia), regulatory agencies enforce strict early genotoxicity screening (source: fchem-13-1632046.pdf):

- **Ames test (OECD TG 471)**: Bacterial reverse-mutation assay (typically *Salmonella typhimurium* strains **TA98, TA100, TA1535, TA1537, TA102**, with/without S9 metabolic activation) yielding results in 2–3 days with an estimated **inter-laboratory reproducibility of ~85%** (source: RA-016-D6RA05786A.pdf; fchem-13-1632046.pdf).
- **ICH guidelines**: **ICH M7(R1/R2)** explicitly permits validated in silico QSAR/expert-rule models (typically combining one statistical and one rule-based system) for mutagenic impurity assessment, alongside **ICH S2(R1)** (genotoxicity battery) and **ICH S1B(R1)** (carcinogenicity) (source: fchem-13-1632046.pdf).
- **Scope gap**: The Ames test detects only point mutations—not clastogenicity or aneugenicity—so REACH/ECHA strategies increasingly pair it with **in vitro micronucleus** and mammalian gene mutation (`Hprt`/`Tk`) assays (source: RA-016-D6RA05786A.pdf).

## Core mutagenic toxicophores and 3D SAR

Explainable AI (SHAP, KBest, GCNN atom-removal maps) and structural-alert catalogs converge on clear mechanistic drivers aligned with **AOP Key Event 185 ("Increase, Mutations")** (source: RA-016-D6RA05786A.pdf):

- **DNA-reactive / metabolically activated alerts $\rightarrow$ KE 97 (DNA alkylation/adducts)**:
  - **Nitroaromatic groups and aromatic amines**: Bioactivated into electrophilic nitrenium/hydroxylamine intermediates that form covalent DNA adducts.
  - **Steric detoxification rule**: Introducing bulky alkyl groups ***ortho* to a nitroaromatic group** (e.g., in 4-nitrobiphenyl analogs) twists the nitro group out of the aromatic plane, abolishing bioactivation and mutagenicity (source: RA-016-D6RA05786A.pdf).
  - **Halogenated / electrophilic alerts**: Specific heavy-atom/alkylating motifs (Cl, I, epoxides, Michael acceptors) linked to covalent reactivity (source: RA-016-D6RA05786A.pdf).
- **Planarity & DNA intercalation $\rightarrow$ KE 1635 (DNA strand breaks) & KE 1194 (DNA damage)**:
  - Flat, extended **polycyclic aromatic scaffolds** (acridine, phenanthrene, pyrene, quinoxaline) quantified by low **Plane of Best Fit (PBF)** and low **SpherocityIndex** intercalate between DNA base pairs and cause frameshift mutations (source: RA-016-D6RA05786A.pdf).
- **Electronic distribution & permeability $\rightarrow$ KE 1634 (oxidative stress) & KE 155 (DNA repair)**:
  - Burden eigenvalues, topological information content, lipophilicity (`SlogP_VSA`), and polarizability (`SMR_VSA`) modulate membrane uptake, metabolic activation, and ROS generation (source: RA-016-D6RA05786A.pdf).
- **Stereochemistry**: Because DNA and activating enzymes are chiral, enantiomers can display opposite mutagenic profiles; rigorous 3D QSAR pipelines filter out unassigned stereocenters and average/validate ETKDGv3 + UFF conformer stochasticity (~0.3% consensus variance) (source: RA-016-D6RA05786A.pdf).

## Benchmark datasets and model performance

| Model / Platform | Dataset & Scope | Architecture & Features | External Performance |
|---|---|---|---|
| **Enalos `Pólis` Consensus** (Varsou et al., 2026) | TDC/Xu Ames (5,362–7,255) + Hansen blind (2,035) | Guided-kNN ($k=9$) + XGBoost (2D/3D) + GCNN majority vote | **ACC 0.826, MCC 0.648, SE 0.855, SP 0.791** (Hansen blind: ACC 0.81, MCC 0.61) (source: RA-016-D6RA05786A.pdf) |
| **ADMETlab 3.0** (benchmarked by Varsou et al.) | Evaluated on 1,088 curated test set | DMPNN + alerts | **ACC 0.824, MCC 0.668, SE 0.982, SP 0.628** (hazard-flagging bias) (source: RA-016-D6RA05786A.pdf) |
| **Martínez et al. (2022)** | ISSSTY v1-a (5 OECD strains: TA98/100/1535/1537/102) | Multitask-FCNN consensus | **Balanced ACC 0.93, MCC 0.89, SE 0.99, SP 0.86** (source: fchem-13-1632046.pdf) |
| **muTOX-AL** (Xu et al., 2024) | TOXRIC + Li (5,988) | 2D-CNN + active learning | Full **AUROC 0.9093, ACC 0.8476**; 95% full accuracy with only **24% data** (1,438) (source: fchem-13-1632046.pdf) |
| **Shinada et al. (2022)** | Hansen et al. (6,512) | SVM + ECFP/MACCS/Mol2vec + alerts + DFT | **AUROC 0.926** (source: fchem-13-1632046.pdf) |
| **Fournier et al. (2023)** | Multi-assay genotoxicity | Recursive similarity + Extra Trees | AUROC **0.9208** (Ames), **0.9191** (chromosomal), **0.9722** (mammalian gene mut.) (source: fchem-13-1632046.pdf) |

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Fully offline in Python using **RDKit** (SMARTS toxicophore alerts + Morgan count FP + 2D/3D descriptors via ETKDGv3/UFF) + **XGBoost / guided-kNN / GNN** consensus + **Tree SHAP** atom/feature attribution, trained on TDC Ames or ChemPharos `ds18` (`zenodo.18937797`) (source: RA-016-D6RA05786A.pdf).
- **Scientific guardrails**: (1) Follow **ICH M7** best practice by pairing a **statistical ML/DL model** with a **rule-based structural-alert / toxicophore check** (including *ortho*-steric detoxifying exceptions for nitroaromatics) and dual fingerprint + descriptor applicability domains (source: RA-016-D6RA05786A.pdf; fchem-13-1632046.pdf). (2) Remember that ~85% is the experimental Ames inter-laboratory ceiling, and that TDC Ames lacks strain/S9 metadata and does not cover clastogenicity/aneugenicity (source: RA-016-D6RA05786A.pdf).

## Related pages
- [[mutagenicity-qsar-dl-read-across]]
- [[adverse-outcome-pathways-aop]]
- [[chemical-screening-artifacts]]
- [[lee-2025-ai-toxicity-prediction]]
- [[molecular-ml-benchmarks-tdc-moleculenet]]
- [[applicability-domain-and-splitting]]
