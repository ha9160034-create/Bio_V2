# Off-Target Prediction: SEA, SwissTargetPrediction, and Safety44

**Summary**: Synthesis of industry-standard secondary pharmacology safety panels (**Safety44**), ligand-based target-fishing engines (**SEA**, **SwissTargetPrediction**, and `maxTC` similarity vs. Random Forest ML), free-$C_{\max}$ safety margin interpretation, and similarity-stratified applicability domain limits.
**Category**: Toxicity-OffTarget
**Sources**: Reducing safety-related drug.pdf; 13321_2016_Article_130.pdf; SwissTargetPrediction_updated_data_and_new_feature.pdf; ijms-21-03585-v3.pdf; gkae303.pdf
**Last updated**: 2026-12-11

---

## Secondary pharmacology and the Safety44 panel

Roughly **75% of all clinical ADRs** are dose-dependent **Type A ADRs** driven by primary or secondary (off-target) pharmacology (source: Reducing safety-related drug.pdf). To catch these liabilities early, AstraZeneca, GSK, Novartis, and Pfizer defined the **Safety44** minimal in vitro profiling panel (44 human targets tested by $\ge 3/4$ companies; 19 by all 4) (source: Reducing safety-related drug.pdf):

- **5 target classes**: **24 GPCRs** (adrenergic, muscarinic, dopaminergic, serotonergic including valvulopathy-linked `5-HT2B`, opioid, histamine, cannabinoid, `EDNRA`, `AVPR1A`, `CCKAR`), **8 ion channels** (`KCNH2`/hERG, `SCN5A`/Nav1.5, `CACNA1C`/Cav1.2, `KCNQ1/KCNE1`, `CHRNA1/4`, `GABRA1`, `GRIN1`/NMDA, `HTR3A`), **7 enzymes/kinases** (`ACHE`, `PTGS1/COX1`, `PTGS2/COX2`, `MAOA`, `PDE3A`, `PDE4D`, sentinel kinase `LCK`), **3 neurotransmitter transporters** (`SLC6A3`/DAT, `SLC6A2`/NET, `SLC6A4`/SERT), and **2 nuclear receptors** (`AR`, `NR3C1`/GR) (source: Reducing safety-related drug.pdf).
- **Promiscuity index** (% of $\ge 50$ targets with $>50\%$ inhibition at $10\,\mu\text{M}$): **Selective (0–5%)**, **Medium (5–20%)**, **Promiscuous (>20%)**. Only **5%** of 950 marketed drugs were promiscuous vs. **22%** of 48 withdrawn drugs and **24%** of discontinued clinical candidates (source: Reducing safety-related drug.pdf).
- **Selectivity vs. Free-$C_{\max}$ Safety Margin**: High biochemical selectivity does **not** guarantee safety—e.g., a candidate with **32,000-fold** primary/`Nav1.5` selectivity still failed in Phase I because its human free $C_{\max}$ (670 nM) gave only a **24-fold** margin to `Nav1.5` ($\text{IC}_{50} = 16\,\mu\text{M}$), below the **30-fold** QRS-prolongation safety threshold (source: Reducing safety-related drug.pdf).

## Computational off-target prediction engines

### 1. Similarity Ensemble Approach (SEA)
Relates a query molecule (or target) to ligand sets via statistical significance of summed pairwise Tanimoto similarities above an EVD-fitted threshold $T_S$:
$$\text{Rawscore}(A,B) = \sum_{T_c(A_i,B_j)\ge T_S} T_c(A_i,B_j), \quad Z = \frac{\text{RS} - \mu s}{\phi s^\eta}$$
with EVD $P$-values computed via $1 - e^{x(z)}$ ($z \le 28$) or a 3rd-order Taylor expansion ($z > 28$) (source: 13321_2016_Article_130.pdf).
- **Key parameter choices** (ChEMBL19 $\rightarrow$ ChEMBL20 time-split):
  - **Activity cutoff**: **$10\,\mu\text{M}$ ($\text{pChEMBL} \ge 5$)** maximizes $F_{0.5}$ (0.670) and sensitivity (38.2%), whereas $0.1\,\mu\text{M}$ maximizes precision (95.8%) at 7.2% sensitivity (source: 13321_2016_Article_130.pdf).
  - **Fingerprint ranking**: **Atom Pair $\approx$ Topological Torsion $>$ Morgan $>$ MACCS $>$ 2D Pharmacophore** (SHED 10D descriptors failed at 45.4% precision) (source: 13321_2016_Article_130.pdf).
  - **Multi-voting SEA (1–5 fingerprints)**: Tunable operating point from **1-vote** (SE 52.9%, Prec 71.0%) to **5-vote** (Prec **90.6%** at $P \le 0.05$; **94.1%** at $P \le 0.01$). Target-class-specific (kinase) SEA achieved **100% precision** and detected cross-subfamily links invisible to sequence homology (source: 13321_2016_Article_130.pdf).
- SEA remains one of the few target-prediction methods with **systematic large-scale experimental prospective validation** (source: ijms-21-03585-v3.pdf).

### 2. SwissTargetPrediction (2019)
Dual **2D + 3D** ligand-based reverse screening over **376,342 ChEMBL23 actives** across **3,068 targets** (2,092 human; 494,196 human interactions) in 15–20 s (source: SwissTargetPrediction_updated_data_and_new_feature.pdf):
- **2D**: Open Babel **FP2** Tanimoto ($T_c > 0.65$).
- **3D**: **Electroshape 5D (ES5D)** Manhattan similarity ($> 0.85$) across 20 pH 7.4 conformers.
- **Combined-Score**: Size-stratified multiple logistic regression combining 2D + 3D scores ($> 0.5$ predicts shared target). Achieved **72% top-15** and **28% rank-1** recovery (**280-fold enrichment**) on 500 external ChEMBL24 compounds (source: SwissTargetPrediction_updated_data_and_new_feature.pdf).

### 3. Similarity (`maxTC`) vs. Random Forest ML (Mathai & Kirchmair, 2020)
Benchmarking RDKit Morgan2 (`ECFP4`) `maxTC` similarity against per-target binary-relevance Random Forests (10:1 presumed-inactive ratio, $\ge 25$ actives/target) on 1.015M curated ChEMBL24 bioactivities + ChEMBL25 time-splits revealed two critical lessons (source: ijms-21-03585-v3.pdf):
- **Similarity beats RF in both scope and accuracy**: Covers **2.4× more targets** (**4,239 vs. 1,798**) and outperforms RF on external random splits (top-15: **93% vs. 91%**), time-splits (**69% vs. 65%**), and close-to-real-world splits (**66% vs. 59%**) (source: ijms-21-03585-v3.pdf).
- **Hard similarity applicability boundary**: Performance is governed by query-to-reference Morgan2 `maxTC`:
  - **High ($T_c > 0.66$)**: **93–95%** rank-1 accuracy.
  - **Medium ($0.33 \le T_c \le 0.66$)**: **70–88%** top-3 to top-15 success (similarity beats RF by 6–13%).
  - **Low ($T_c < 0.33$)**: Collapses to **5–13%** top-3/15 success for **both** similarity and RF; 1-year chemical drift (ChEMBL24 $\rightarrow$ 25) drops top-5 success by ~**25%** (source: ijms-21-03585-v3.pdf; SwissTargetPrediction_updated_data_and_new_feature.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Bio_V2 should implement an **offline Python multi-fingerprint SEA + `maxTC` engine** (`RDKit` Atom Pair, Topological Torsion, Morgan2/ECFP4 over curated ChEMBL single-protein actives with `confidence_score >= 7`, `pChEMBL >= 5`, discarding the 10–20 μM grey zone) and automatically highlight hits against the **Safety44** gene/UniProt panel (source: 13321_2016_Article_130.pdf; ijms-21-03585-v3.pdf; Reducing safety-related drug.pdf).
- **Scientific guardrails**: (1) **Always expose `maxTC` (Morgan2)** and flag predictions with $T_c < 0.33$ as out-of-domain / low-confidence (5–13% accuracy) (source: ijms-21-03585-v3.pdf). (2) Ligand-based reverse screening predicts binding probability *assuming bioactivity*, cannot distinguish **agonism vs. antagonism** (critical for `5-HT2B`, `OPRM1`, `ADRA1A`), suffers from **activity cliffs**, and degrades over time unless the ChEMBL reference set is refreshed (source: SwissTargetPrediction_updated_data_and_new_feature.pdf; Reducing safety-related drug.pdf; 13321_2016_Article_130.pdf). (3) Remember to profile **major active metabolites** in addition to parent drugs (source: Reducing safety-related drug.pdf).

## Related pages
- [[bowes-2012-safety44-profiling]]
- [[wang-2016-improving-sea-target-prediction]]
- [[daina-2019-swisstargetprediction]]
- [[target-prediction-similarity-ml-2020]]
- [[herg-cardiotoxicity]]
- [[chembl-bioactivity-curation]]
- [[applicability-domain-and-splitting]]
