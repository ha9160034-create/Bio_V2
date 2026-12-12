# Shin, Huang & Chen (2023) — In Silico Modeling-Based New Approach Methods for DILI and HILI

**Summary**: A review by KIT, NCATS/NIH, and FDA/NCTR researchers surveying QSAR, deep learning, liver AOP-guided MIE/KE modeling, toxicogenomics, and in silico + in vitro integration for predicting drug-induced liver injury (DILI) and herb-induced liver injury (HILI).
**Category**: Toxicity-OffTarget
**Sources**: nihms-1921747.pdf
**Last updated**: 2026-12-11

---

## Hepatotoxicity annotations and dataset harmonization

DILI is a leading cause of late-stage clinical attrition and post-marketing withdrawal, yet no single "ground truth" human DILI dataset exists—annotations derived from FDA drug labeling, clinical case reports, and literature frequently contradict one another (source: nihms-1921747.pdf).

- **DILIrank & DILIst**: To resolve annotation conflicts, Thakkar et al. (2020) constructed **DILIst** (DILI severity and toxicity) by augmenting **DILIrank** (Chen et al., 2016) with LiverTox, Suzuki et al., Greene et al., and Zhu & Kruhlak (source: nihms-1921747.pdf).
- **Post-marketing FAERS / PharmaPendium curation**: Zhu & Kruhlak (2014) annotated FAERS using MedDRA terms across 4 endpoints (liver damage, cholestasis, liver enzyme abnormalities, bile duct disorders); **ToxSTAR** (`https://toxstar.kitox.re.kr/`) classifies 4 specific DILI indications (**cholestasis, cirrhosis, hepatitis, steatosis**) for parent drugs and metabolites (source: nihms-1921747.pdf).
- **Serum DILI biomarkers**: Models also predict abnormal elevation of **ALP, ALT, AST, LDH, and GGT** (e.g., Rodgers et al. kNN-QSAR on Human Liver Adverse Effects Database; commercial **ADMET Predictor** applied to gastrointestinal-absorbed natural product compounds and predicted metabolites for HILI) (source: nihms-1921747.pdf).
- **Animal-derived endpoints**: Mulliner et al. (2016) built hierarchical hepatobiliary/hepatocellular trees (preclinical cutoff $< 500\,\text{mg/kg}$); **VEGA v1.2.0** predicts liver **NOAEL/LOAEL** and steatosis MIEs (`PXR`, `PPARα`, `PPARγ`, `NRF2`) (source: nihms-1921747.pdf).

## ML, deep learning, and HILI generalization

- **Classical & rule-based tools**: **ProTox-II** (Random Forest), **VEGA** and **Derek Nexus** (rule-based), **admetSAR** (hepatotoxicity, BSEP, mitochondrial toxicity) (source: nihms-1921747.pdf).
- **Deep learning architectures**:
  - **DeepDILI** (Li et al., 2021): Deep neural network trained on **model-level representations** (outputs from an ensemble of base QSAR models rather than raw structures alone) (source: nihms-1921747.pdf).
  - **UGRNN** (Xu et al., 2015): Undirected graph recursive neural network trained on merged DILI datasets (source: nihms-1921747.pdf).
  - **MV-GNN** (Ma et al., 2021): Multi-view graph neural network (atom + bond views) using **multi-label transfer learning** across 4 auxiliary toxicity endpoints (hERG, phospholipidosis, Ames mutagenicity, mitochondrial membrane potential) plus DILI to overcome small DILI sample sizes (source: nihms-1921747.pdf).
- **Herb-induced liver injury (HILI) caveats**: Herbal extracts are complex mixtures of natural-product compounds (NPCs) with potential synergistic toxicity; applying drug-trained QSAR models (e.g., SVM + MACCS, Bayesian-weighted PubChem fingerprints) to NPCs faces a **chemical-space applicability domain gap** (source: nihms-1921747.pdf).

## Liver AOP-driven MIE and KE modeling

The review catalogs **14 liver AOPs** from AOP-Wiki (e.g., AOP 27 BSEP cholestasis; AOP 34/36/57/58/59/60/61/62/232/317 steatosis via `LXR`, `PPARα/β/γ`, `AhR`, `CAR`, `HNF4α`, `PXR`, `NRF2`, `FXR`, `GR`; AOP 220 `CYP2E1` $\rightarrow$ liver cancer; AOP 273 mitochondrial complexes I–V $\rightarrow$ liver injury; AOP 278 `IKK` complex) and highlights four core mechanistic pillars (source: nihms-1921747.pdf):

1. **Bile Salt Export Pump (BSEP / `ABCB11`) inhibition (AOP 27)**: Blocks hepatocyte bile acid efflux, causing cholestasis. Complex competitive (ATP-site) and non-competitive kinetics limit 2D QSAR; pharmacophores (co-modeling BSEP + MRP4), docking/MD, and newly solved BSEP–inhibitor crystal structures (Wang et al., 2022) improve mechanistic modeling. Caution: BSEP inhibitor label definitions vary across studies (source: nihms-1921747.pdf).
2. **Oxidative stress & GSH depletion (AOP 220)**: `CYP2E1` bioactivation generates ROS/reactive intermediates. Combining **27 oxidative-stress structural alerts** with the **Nrf2/ARE in vitro assay** (with QSAR gap-filling) into a 3-class call (toxic / non-toxic / inconclusive) achieved **PPV = 0.64** for hepatotoxicity (source: nihms-1921747.pdf).
3. **Mitochondrial dysfunction (AOP 273)**: Inhibition of complexes I–V causes ATP depletion, membrane potential loss, and cell death. Isolated rat liver mitochondrial inhibition correlates more strongly with hepatotoxicity than with cardiotoxicity or nephrotoxicity. Mechanistic PBPK/QST platforms (**DILIsym** + **MITOsym**) simulate human DILI biomarkers from physicochemical, physiological, and in vitro mitochondrial parameters (source: nihms-1921747.pdf).
4. **Metabolic bioactivation & reactive metabolites (RMs)**: In Chen et al.'s (2016) logistic regression combining daily dose/$C_{\max}$, $\log P$, and RM formation, **RM formation carried the largest regression coefficient**. Current metabolism predictors (**SMARTcyp**, **XenoSite** [epoxidation, quinonation, reactivity, N-dealkylation, UGT], **Meteor Nexus**, **ADMET Predictor**) still struggle because in vivo metabolites often arise from sequential/multi-enzyme pathways rather than a single DME (source: nihms-1921747.pdf).

## Toxicogenomics and in silico + in vitro integration

- **Toxicogenomic repositories**: **TG-GATEs** (170 compounds), **DrugMatrix/ToxFX**, **CTD**, **LINCS L1000**, **BioPlanet**, **CHemDIS**, **DisGeNET**, **Reactome**, **MSigDB**. **Tox-GAN** (Chen et al., 2022) generates synthetic transcriptomic profiles from molecular structure, dose, and exposure time (source: nihms-1921747.pdf).
- **Two-tiered & multimodal integration**:
  - **Rule-of-Two (RO2) + HCS**: Flags DILI-positive if **daily dose $\ge 100\,\text{mg/day}$ AND $\log P \ge 3$**; high-content screening (HCS) is run only on RO2-negative compounds, reducing screening burden while improving accuracy (source: nihms-1921747.pdf).
  - **Bayesian exposure-aware models**: Williams et al. (2020) combined hepatic in vitro assays with $\log P$ and $C_{\max}$ to predict dose-dependent DILI risk (source: nihms-1921747.pdf).
  - **Mixed evidence on in vitro fusion**: While Xu et al. (2020) and Khadka et al. (2020, Tox21 + L1000 guided by liver AOPs) showed gains, Ye et al. (2022) found structure + in vitro performed similarly to structure alone due to incomplete biological coverage (source: nihms-1921747.pdf).

## Key persistent limitations

- **Low sensitivity**: Existing in silico DILI models typically achieve only **55–65% sensitivity** and generalize poorly across datasets (source: nihms-1921747.pdf).
- **Unmodeled clinical factors**: Chemical mixtures (polypharmacy / herbal cocktails), **immune-mediated idiosyncratic DILI**, **HLA genetic polymorphisms**, and inter-individual variability in DMEs and hepatic transporters remain largely uncaptured by structure-only models (source: nihms-1921747.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Structure-based DILI classifiers (trained on DILIst/DILIrank with RDKit + XGBoost/RF or GNN), **Rule-of-Two** ($\text{Dose} \ge 100\,\text{mg/day}$ and $\log P \ge 3$), and **27 oxidative-stress / reactive-metabolite SMARTS alerts** run fully offline in Python; **ToxSTAR**, **ProTox**, **admetSAR**, and **XenoSite** are external web servers, while **VEGA** is freeware GUI and **Derek Nexus / DILIsym** are commercial (source: nihms-1921747.pdf).
- **Scientific guardrails**: Bio_V2 must explicitly warn users that structure-only DILI models have ~55–65% sensitivity and cannot predict idiosyncratic immune-mediated (HLA-dependent) DILI or herbal/polypharmacy mixture synergy; always pair global DILI probability with mechanistic sub-endpoints (BSEP, mitochondrial toxicity, Nrf2/ARE, RM alerts, and $\log P$/dose RO2) (source: nihms-1921747.pdf).

## Related pages
- [[dili-hepatotoxicity]]
- [[adverse-outcome-pathways-aop]]
- [[aop-21st-century-toxicology]]
- [[banerjee-2024-protox-3]]
- [[admet-prediction-platforms]]
- [[applicability-domain-and-splitting]]
