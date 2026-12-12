# Vittorio et al. (2023) — Ensemble of Structure- and Ligand-Based Classification Models for hERG Liability Profiling

**Summary**: A direct comparative study of ligand-based (LB), structure-based (SB), and hybrid LB+SB Random Forest classifiers trained on 12,789 curated hERG binders using the cryo-EM structure of the hERG channel (PDB ID `7CN1`), showing that LB+SB integration and multi-tool consensus improve generalization on unseen external scaffolds.
**Category**: Toxicity-OffTarget
**Sources**: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf
**Last updated**: 2026-12-11

---

## Study overview and dataset curation

Vittorio et al. (2023) performed a head-to-head comparison of ligand-based (LB) and structure-based (SB) Random Forest (RF) classifiers for human ether-à-go-go-related gene (hERG, ChEMBL target `CHEMBL240`) potassium channel blockade (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf).

- **Training set (TS)**: 12,789 human hERG compounds collected from ChEMBL and Excelra's GOSTAR database, retaining only uncensored `IC50`, `EC50`, `Ki`, or `Kd` values converted to `pK` ($-\log_{10}$ molar concentration) and taking the median across replicate measurements (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf).
- **Activity cutoff**: Binary classification at $\text{pK} \ge 5$ ($\text{IC}_{50} \le 10\,\mu\text{M}$) as binders (7,303 compounds) versus $\text{pK} < 5$ as non-binders (5,486 compounds) (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf).
- **Chemical curation & diversity**: SMILES standardized in Pipeline Pilot v. 2018 (salt removal, functional-group standardization, neutralization, duplicate removal), yielding **6,732 unique Murcko scaffolds** (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf).
- **External validation set**: 335 compounds curated from Doddareddy et al. (2010) after deduplication against the training set; 320 successfully docked with LiGen (**231 binders, 89 non-binders**) (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf).

## Structural & SAR insights

- **hERG structural template**: Cryo-EM structure of K⁺-bound hERG complexed with astemizole (**PDB ID `7CN1`**, resolution **3.70 Å**; voltage sensor S1–S4 in open conformation, selectivity filter inactivated; astemizole coordinates absent due to low EM density). Missing loops were modeled with SWISS-MODEL and energy-minimized (10,000 steps in VEGA ZZ), raising the ERRAT overall quality factor from **78.375** to **83.789** (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf).
- **Binding site definition**: Residues within **10 Å** of the center of mass of **Tyr652, Thr623, Ser624, and Ser649**; mutagenesis-validated interaction hotspots include **Tyr652, Phe656, Thr623, Ser624, Val625, Gly648, and Phe557** (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf).
- **Physicochemical drivers**: PCA of 26 VEGA ZZ descriptors (62.52% variance in PC1+PC2) and feature-importance analysis identified **logP** (lipophilicity) as the top discriminator, followed by **fraction of $C_{sp^3}$** (low $Fsp^3$ / high aromaticity promotes $\pi\text{–}\pi$ stacking with Tyr652), **TPSA**, and **H-bond donors/acceptors** (increased polarity reduces hERG affinity) (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf).
- **Key scaffolds**: High-affinity binders typically pair at least one aromatic ring with a basic secondary or tertiary amine (positively charged at physiological pH); introducing a negatively charged carboxylic acid group reduces hERG affinity by raising polarity and disrupting $\pi$-cation interactions (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf).

## Modeling methodology

- **LB features**: 11 RDKit physicochemical descriptors + 1024-bit `ECFP6` + 1024-bit `FCFP6` (2,059 initial features), reduced via WEKA `CfsSubsetEval` + `BestFirst` to **37 descriptors** (7 physicochemical + 30 fingerprint bits) (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf).
- **SB docking & rescoring**: All training ligands (including enumerated stereoisomers) were docked with **PLANTS v1.2** (ChemPLP, speed1), **GOLD v5.8.1** (ChemPLP, virtual screening efficiency), and **LiGen v3.0** (CSopt; 2.4% of TS failed docking), generating 5 poses per ligand and rescoring with **ReScore+** (25 additional scoring functions including XScore, MLP hydrophobic contacts, Elect/ElectDD, CVFF/CHARMM vdW, Contacts; 55 descriptors for LiGen including pharmacophoric distances) (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf).
- **Best-Pose (BP) vs. Average-Score (AV)**: Models were trained on either the top-ranked pose (BP) or the mean score across all 5 poses (AV, reflecting the "binding space" concept) using WEKA v3.8.5 Random Forest (`numIterations = 100`, `maxDepth = 0`) (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf).
- **Applicability Domain (AD)**: Consensus of 4 methods—ECFP6 Tanimoto similarity ($T_c > 0.7$), PCA range, Euclidean distance, and probability density (AMBIT)—requiring at least 3 of 4 criteria to be met (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf).

## Benchmark performance

### 10-fold internal cross-validation (n = 12,789)

| Model | MCC | ACC | AUC | SE | SP |
|---|---|---|---|---|---|
| **LB (37 descriptors)** | **0.57** | **0.79** | **0.87** | 0.84 | **0.72** |
| SB Best-Pose Consensus (PLANTS/LiGen/GOLD) | 0.42 | 0.72 | 0.79 | 0.85 | 0.54 |
| SB Average-Score Consensus | 0.47 | 0.73 | 0.82 | **0.85** | 0.60 |
| **AV + LB (PLANTS or GOLD)** | 0.54 | 0.78 | 0.86 | 0.84 | 0.69 |

(source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf)

### External validation (Doddareddy set, n = 320 docked)

| Model | MCC | ACC | AUC | SE | SP | AD Coverage (of 320) |
|---|---|---|---|---|---|---|
| LB | 0.21 | 0.68 | 0.61 | 0.78 | 0.43 | 217 |
| LiGen BP | 0.19 | 0.60 | 0.62 | 0.61 | 0.60 | **298** |
| LiGen AV | 0.21 | 0.58 | 0.63 | 0.53 | **0.70** | 292 |
| **LiGen AV + LB** | **0.22** | **0.69** | **0.67** | **0.79** | 0.43 | 216 |

(source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf)

- **Comparison & consensus with public tools** (on Doddareddy external set): ADMETlab (MCC **0.29**), OCHEM-I (**0.27**), OCHEM-II (**0.28**), pkCSM-hERG II (**0.22**), pkCSM-hERG I (**−0.03**). A majority-vote consensus ($\ge 3$ models predicting binder) raised external performance to **MCC = 0.35**, **SE = 0.71**, and **SP = 0.66** (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf).
- **Similarity dependence**: LB accuracy scaled positively with Tanimoto similarity to the training set, whereas SB accuracy was independent of structural similarity and achieved wider AD coverage (292–298/320 vs. 217/320) (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf).
- **Complementary rescue cases**: SB models correctly classified atypical binders missed by LB, including cardiac glycosides with negative logP and no basic amine (`CHEMBL222863`, pK 5.24) and hyper-flexible ligands with 31 rotatable bonds (`CHEMBL1608767`, pK 5.88) (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: The LB Random Forest component (RDKit physicochemical descriptors + ECFP6/FCFP6 + scikit-learn) runs fully offline in Python. The SB docking/rescoring arm requires docking binaries (e.g., AutoDock Vina / PLANTS / GOLD) against the `7CN1` pore structure and is best reserved as a secondary Tier-2 confirmation for out-of-domain scaffolds.
- **Scientific guardrails**: (1) Rigid docking into the 3.70 Å `7CN1` cryo-EM structure ignores induced-fit conformational plasticity of the hERG pore; averaging scores across multiple poses mitigates single-pose ranking errors (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf). (2) Misclassified compounds cluster near the binary threshold ($\text{mean pK} = 4.95 \pm 0.53$), so Bio_V2 should report borderline probabilities rather than hard binary calls near $10\,\mu\text{M}$ (source: Ensemble of structure and ligand-based classification models for hERG liability profiling.pdf). (3) Internal CV systematically favors LB over SB models; always validate hERG models on external or scaffold-disjoint sets.

## Related pages
- [[herg-cardiotoxicity]]
- [[falcon-cano-herg-xgboost]]
- [[admet-prediction-platforms]]
- [[applicability-domain-and-splitting]]
- [[protein-ligand-docking]]
- [[scoring-functions]]
