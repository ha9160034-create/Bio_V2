# QSAR Modeling and OECD Validation Principles

**Summary**: Comprehensive synthesis of Quantitative Structure–Activity Relationship (QSAR) modeling workflows, descriptor hierarchies (1D–3D), OECD regulatory validation principles, reproducibility audit findings, activity cliffs, universal interpretability, and virtual screening best practices for `Bio_V2`.
**Category**: QSAR-ADMET
**Sources**: nihms553656.pdf; ehp-126-126001.pdf; fphar-09-01275.pdf; Molecular_Modeling_Drug_Discovery_QSAR_Docking_Machine_Learning.pdf; medicinal-chemistry.pdf
**Last updated**: 2026-12-11

---

## Core QSAR Paradigm and Descriptor Hierarchy

QSAR modeling links molecular structure to continuous biological/physicochemical endpoints ($\text{pIC}_{50}$, $\text{pEC}_{50}$, $K_i$, $\log S$, $\log P$) via regression or categorical endpoints (active/inactive, toxic/nontoxic) via classification (source: fphar-09-01275.pdf; nihms553656.pdf). Originating with Hansch and Fujita's (1962–1964) $\log P/\sigma/\pi$ linear free-energy equations, QSAR has evolved from small congeneric MLR models to large-scale, non-linear machine learning and multi-task neural networks (source: nihms553656.pdf).

- **1D/2D descriptors (default for global QSAR/ADMET)**: Physicochemical properties (MW, TPSA, $\log P$, HBD/HBA), topological graph invariants, Moreau–Broto autocorrelations, MACCS keys, circular fingerprints (ECFP4/Morgan), and fragment descriptors (MNA, ISIDA, Simplex/SiRMS) are roto-translation invariant and require no 3D conformational optimization (source: nihms553656.pdf).
- **3D-QSAR (CoMFA, CoMSIA, Topomer CoMFA)**: Samples steric, electrostatic, H-bond, and hydrophobic molecular fields via PLS, but suffers from subjective ligand alignment and is primarily restricted to local congeneric series; Topomer CoMFA automates alignment and achieved a prospective standard error of $\sim 0.6\text{ pIC}_{50}$ (~4-fold error) across 144 compounds (source: nihms553656.pdf).

## The Five OECD Regulatory Validation Principles (+ Mandatory Curation)

Adopted by the OECD (2004, derived from the 2002 Setúbal Principles) for regulatory acceptance under EU REACH, US EPA TSCA, FDA, and Health Canada frameworks, every validated QSAR model must satisfy five criteria (source: nihms553656.pdf; fphar-09-01275.pdf; ehp-126-126001.pdf):

1. **A defined endpoint** (unambiguous assay protocol, species, and **molar units** such as $\text{mol/kg}$ rather than $\text{mg/kg}$, with a dynamic range $\ge 1.0\text{ log unit}$ exceeding the ~0.5–0.6 log-unit experimental error floor) (source: nihms553656.pdf).
2. **An unambiguous algorithm** (complete mathematical representation or serialized executable model, preprocessing/auto-scaling rules, and exact descriptor/modeling software versions) (source: ehp-126-126001.pdf).
3. **A defined domain of applicability (AD)** (explicit structural and physicochemical boundaries validated externally to prove lower error in-domain than out-of-domain; see [[applicability-domain-and-splitting]]) (source: nihms553656.pdf).
4. **Appropriate measures of goodness-of-fit, robustness, and predictivity** (internal cross-validation $Q^2$, **$Y$-scrambling / randomization** to rule out chance correlations, residual distribution checks, and rigorous **external validation** via $n$-fold external CV, scaffold split, or prospective time-split) (source: nihms553656.pdf).
5. **A mechanistic interpretation, if possible** (connecting descriptors or substructures to plausible chemical/biological mechanisms, documented via **QMRF**; predictive validity remains primary over linear simplicity) (source: nihms553656.pdf).

Both Cherkasov et al. (2014) and Neves et al. (2018) advocate adding a **6th mandatory principle**: rigorous chemical structure and bioactivity data curation prior to modeling (see [[chemical-structure-curation-rdkit]]) (source: nihms553656.pdf; fphar-09-01275.pdf).

## Reproducibility Crisis and Reporting Checklist

An audit of **1,533 published QSAR articles** across 79 JRC/REACH endpoints revealed that only **42.5%** were potentially reproducible (39.4% physicochemical, 52.1% environmental fate, 55.9% ecotoxicity, **30.3% human health**, **31.9% toxicokinetics**), with reproducibility plummeting from **51%** for MLR to just **10%** for non-MLR machine learning models (0% for ANN/SVM in human health and toxicokinetics due to omitted weights/support vectors) (source: ehp-126-126001.pdf).

To prevent unrecoverable "black-box" models, Piir et al. (2018) establish a 4-part minimum reporting checklist (Chemicals + identifiers/3D coords; machine-readable Properties + units/provenance; Descriptors + software/version; Models + executable serialization such as **QsarDB** + training/test predictions) (source: ehp-126-126001.pdf).

## Activity Cliffs, Interpretability, Consensus, and Virtual Screening

- **Activity cliffs & Dataset Modelability (`MODI`)**: Structurally near-identical compounds with large potency differences (quantified via SALI/ISAC) cause local QSAR and read-across failures; the **MODelability Index (MODI)** estimates *a priori* whether a binary dataset is modelable (source: nihms553656.pdf).
- **Universal fragment interpretation (Polishchuk et al.)**: Eliminates the accuracy-vs-interpretability trade-off by computing $P'(B) = P_{\text{QSAR}}(AB) - P_{\text{QSAR}}(A)$ via virtual fragment removal for any black-box ML algorithm (source: nihms553656.pdf).
- **Consensus & Multi-Task Learning (MTL)**: Combining diverse descriptor/algorithm families consistently improves both external predictivity and AD coverage over individual models; MTL and Feature Net transfer rescue small datasets (27–38 compounds) when tasks are correlated (source: nihms553656.pdf).
- **QSAR-Based Virtual Screening (VS) impact**: Reduces libraries of $10^5\text{--}10^7$ compounds to $10^1\text{--}10^3$ testable candidates, elevating experimental hit rates from **0.01%–0.1%** (HTS) to **1%–40%** (e.g., 28.2% on mGlu5 PAMs vs. 0.94% HTS; 20.6% on *S. mansoni* SmTGR; 60% on 5-HT1A with $K_i = 2.3\text{ nM}$) when combined with ADMET, Lipinski, and [[chemical-screening-artifacts]] (PAINS) filters, and is increasingly integrated into hybrid QSAR–docking–ML cascades ([[molecular-modeling-qsar-docking-ml]]) (source: fphar-09-01275.pdf; Molecular_Modeling_Drug_Discovery_QSAR_Docking_Machine_Learning.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Every component—Fourches/ChEMBL RDKit curation, MODI calculation, $Y$-scrambling, $n$-fold external CV, consensus `scikit-learn`/`XGBoost`/Chemprop models, Polishchuk fragment attribution, and QsarDB-style JSON/CSV model bundles—runs 100% offline in Python (source: nihms553656.pdf; ehp-126-126001.pdf; fphar-09-01275.pdf).
- **Scientific guardrails**:
  - **Enforce Dearden's statistical guardrails**: Auto-scale descriptors, prune collinear features ($r^2 > 0.8$), keep sample-to-descriptor ratio $\ge 5:1$ in linear models, reject models whose RMSE falls below the experimental noise floor (~0.5–0.6 log units), and never mix mass and molar units (source: nihms553656.pdf).
  - **Avoid the "vicious statistical cycle" and "button pushing"**: Always pair internal CV with $Y$-scrambling, external scaffold/temporal/frontier splits, and human-in-the-loop medicinal chemistry review (source: fphar-09-01275.pdf).
  - **Serialize full provenance**: Every `Bio_V2` trained model must save its exact RDKit/ML package versions, curated training SMILES/InChIKeys, descriptor definitions, and training/test predictions (source: ehp-126-126001.pdf).

## Related pages
- [[cherkasov-2014-qsar-modeling]]
- [[oecd-qsar-reporting-best-practices]]
- [[neves-2018-qsar-virtual-screening]]
- [[molecular-modeling-qsar-docking-ml]]
- [[chemical-structure-curation-rdkit]]
- [[applicability-domain-and-splitting]]
- [[virtual-screening]]
