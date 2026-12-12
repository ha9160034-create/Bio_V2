# DILI and Hepatotoxicity Prediction

**Summary**: Mechanisms, benchmark datasets (DILIrank, DILIst, LiverTox, FAERS), Rule-of-Two heuristics, liver AOP MIE/KE predictors (BSEP, oxidative stress, mitochondrial dysfunction, reactive metabolites), and ML/DL models for drug- and herb-induced liver injury (DILI/HILI).
**Category**: Toxicity-OffTarget
**Sources**: nihms-1921747.pdf; fchem-13-1632046.pdf; toxics-13-00525.pdf; gkae303.pdf; A data-driven approach to predicting successes and failures of clinical trials.pdf
**Last updated**: 2026-12-11

---

## Clinical challenge and annotation heterogeneity

Drug-induced liver injury (**DILI**) is one of the leading causes of late-stage clinical attrition and post-marketing drug withdrawals, while herb-induced liver injury (**HILI**) from multi-component botanical supplements is rising rapidly (source: nihms-1921747.pdf). Crucially, animal-to-human concordance for liver toxicity averages only **~55%**, making human-centric New Approach Methodologies (NAMs) essential (source: fchem-13-1632046.pdf).

- **No single ground truth**: Human DILI labels derived from FDA drug labeling, clinical case reports, and literature frequently conflict across datasets (source: nihms-1921747.pdf).
- **Major curated DILI resources**:
  - **DILIrank** (Chen et al., 2016): FDA-curated human DILI risk ranking (475–1,036 drugs across subsets) (source: nihms-1921747.pdf; fchem-13-1632046.pdf).
  - **DILIst** (Thakkar et al., 2020): Harmonized DILI severity & toxicity dataset integrating DILIrank with **LiverTox** (>1,400 drugs/herbs/supplements), Suzuki et al., Greene et al., and Zhu & Kruhlak FAERS annotations (source: nihms-1921747.pdf; toxics-13-00525.pdf).
  - **Indication- & biomarker-specific endpoints**: **ToxSTAR** classifies 4 clinical phenotypes (cholestasis, cirrhosis, hepatitis, steatosis) for parent drugs and metabolites; **ADMET Predictor** and Rodgers et al. model serum biomarker elevations (**ALT, AST, ALP, LDH, GGT**); **VEGA v1.2.0** predicts animal liver NOAEL/LOAEL (source: nihms-1921747.pdf).

## Mechanistic pillars and Liver AOPs

Because apical DILI arises from diverse pathways, modern in silico NAMs decompose hepatotoxicity into **liver Adverse Outcome Pathway (AOP)** Molecular Initiating Events (MIEs) and Key Events (KEs) (14 curated liver AOPs in AOP-Wiki) (source: nihms-1921747.pdf):

1. **Bile Salt Export Pump (`BSEP` / `ABCB11`) inhibition (AOP 27)**: Impairs hepatocyte bile acid efflux, triggering cholestatic liver injury. Co-modeling with `MRP4` and docking/MD into BSEP crystal structures improve over 2D QSAR; available in `admetSAR` (source: nihms-1921747.pdf).
2. **Oxidative stress & Nrf2/ARE activation (AOP 220)**: `CYP2E1` bioactivation generates ROS and glutathione depletion. Pairing **27 oxidative-stress structural alerts** with **Nrf2/ARE** assay/QSAR calls yields **PPV = 0.64** for hepatotoxicity; available in `ProTox` (source: nihms-1921747.pdf).
3. **Mitochondrial dysfunction (AOP 273)**: Complex I–V inhibition causes ATP depletion and membrane potential collapse; isolated liver mitochondrial assays correlate more strongly with DILI than with cardio- or nephrotoxicity. Integrated into mechanistic PBPK/QST simulators (**DILIsym / MITOsym**) and ML classifiers (`admetSAR`, `ProTox`) (source: nihms-1921747.pdf).
4. **Reactive metabolite (RM) bioactivation**: Electrophilic metabolites covalently modify hepatic proteins/DNA; in Chen et al.'s logistic model (dose/$C_{\max}$, $\log P$, RM), **RM formation had the highest predictive weight**. Site-of-metabolism tools (**XenoSite**, **SMARTcyp**, **Meteor Nexus**) still struggle with multi-enzyme sequential metabolism (source: nihms-1921747.pdf).
5. **Hepatic steatosis nuclear receptors**: AOPs 34, 36, 57–62, 232, 317 link **`PXR`, `LXR`, `AhR`, `CAR`, `PPARα/β/γ`, `HNF4α`, `FXR`, `NRF2`, and `GR`** modulation to steatosis (modeled in `VEGA` and `ProTox 3.0`) (source: nihms-1921747.pdf; gkae303.pdf).

## Physicochemical heuristics and ML/DL benchmarks

- **Rule-of-Two (RO2)**: Simple exposure-lipophilicity alert flagging high DILI risk when **daily dose $\ge 100\,\text{mg/day}$ AND $\log P \ge 3$**; used in a two-tiered cascade where high-content screening (HCS) is run only on RO2-negative drugs (source: nihms-1921747.pdf).
- **ML, Deep Learning & Multi-Modal models**:
  - **Classical & Ensemble**: `DeepDILI` (DNN on base-QSAR model outputs), `InterDILI` (RDKit + Morgan FP with permutation/attention XAI: 10-fold CV AUROC **0.87**, hold-out AUROC **0.97**), `DILI Predictor` (2-stage RF with predicted PK + proxy-DILI: external AUROC **0.63**), `Rao et al.` (physicochemical + off-target promiscuity: AUROC **0.88**, SE 0.73, SP 0.90) (source: nihms-1921747.pdf; fchem-13-1632046.pdf).
  - **Graph & Image DL**: `GeoDILI` (3D `GeoGNN + ResNet` with gradient atom attribution: AUROC **0.908**, MCC **0.732**), `MV-GNN` (multi-label transfer learning with hERG, Ames, phospholipidosis, MMP), `UGRNN` (external ACC 86.9%, SE 82.5%, SP 92.9%), `ResNet18DNN` (AUROC **0.958**) (source: nihms-1921747.pdf; fchem-13-1632046.pdf; toxics-13-00525.pdf).
  - **Toxicogenomics & in vitro fusion**: Transcriptomic repositories (**TG-GATEs**, **DrugMatrix**, **LINCS L1000**, **CTD**) and synthetic generators (**Tox-GAN**) outperform structure-only QSAR when transcriptional liver signatures are available, though naive structure + Tox21 fusion does not always beat structure alone if biological space coverage is sparse (source: nihms-1921747.pdf).

## Fundamental limitations

- **Low real-world sensitivity**: Across independent external benchmarks, structure-only DILI models typically achieve only **55–65% sensitivity** (source: nihms-1921747.pdf).
- **Host, exposure, and mixture blind spots**: Structure-only models cannot capture **immune-mediated idiosyncratic DILI**, **HLA genetic susceptibility**, inter-individual DME/transporter polymorphism, **HILI botanical chemical-space gaps**, or multi-drug/herbal mixture synergies (source: nihms-1921747.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Bio_V2 can run offline Python models combining (1) a `DILIst`/`DILIrank`-trained RF/XGBoost or GNN classifier, (2) **Rule-of-Two** ($\log P \ge 3$ + estimated/user-supplied daily dose $\ge 100\,\text{mg}$), and (3) mechanistic sub-models/SMARTS alerts for **BSEP**, **mitochondrial toxicity**, **Nrf2/ARE oxidative stress**, and **reactive metabolites** (source: nihms-1921747.pdf).
- **Scientific guardrails**: Always display the 55–65% external sensitivity caveat, flag natural products/botanicals for HILI applicability-domain drift, and never claim a structure-only negative prediction rules out idiosyncratic or dose-dependent clinical DILI (source: nihms-1921747.pdf; fchem-13-1632046.pdf).

## Related pages
- [[dili-hili-in-silico-nams-review]]
- [[adverse-outcome-pathways-aop]]
- [[banerjee-2024-protox-3]]
- [[lee-2025-ai-toxicity-prediction]]
- [[admet-prediction-platforms]]
- [[chemical-screening-artifacts]]
