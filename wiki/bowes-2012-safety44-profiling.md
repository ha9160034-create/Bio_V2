# Bowes et al. (2012) — Reducing Safety-Related Drug Attrition: The Safety44 In Vitro Pharmacological Profiling Panel

**Summary**: A landmark four-pharma consensus (AstraZeneca, GSK, Novartis, Pfizer) defining the minimal **Safety44** off-target pharmacological profiling panel (24 GPCRs, 8 ion channels, 7 enzymes including 1 kinase, 3 neurotransmitter transporters, 2 nuclear receptors) to detect dose-dependent Type A adverse drug reactions early in drug discovery and quantify promiscuity and free-$C_{\max}$ safety margins.
**Category**: Toxicity-OffTarget
**Sources**: Reducing safety-related drug.pdf
**Last updated**: 2026-12-11

---

## Rationale: Type A ADRs and pharmacological profiling

Approximately **75% of all adverse drug reactions (ADRs)** are dose-dependent **Type A ADRs** predictable from primary or secondary (off-target) pharmacology (source: Reducing safety-related drug.pdf). While regulatory guidelines (`ICH S7A`, `ICH S7B`, `ICH M3(R2)`) mandate only **hERG (`KCNH2`)** as a required in vitro assay, AstraZeneca, GlaxoSmithKline, Novartis, and Pfizer pooled their screening experience to define a minimal early-discovery panel of **44 human targets** tested in at least 3 of the 4 companies (**19 targets** screened by all 4 companies; **25** by 3 of 4) (source: Reducing safety-related drug.pdf).

- **Cost–benefit target inclusion rules**: Evaluated at **$10\,\mu\text{M}$** across >1,000 diverse compounds:
  - High hit rate + high clinical impact (e.g., **hERG**, **muscarinic M1**) $\rightarrow$ mandatory inclusion.
  - Low hit rate (<1%) + severe irreversible impact (e.g., **endothelin A receptor `EDNRA`** — teratogenicity and cardiovascular toxicity) $\rightarrow$ included.
  - High hit rate (>30%) + no clear ADR link (e.g., **melatonin receptor `MT3`**) or very low hit rate (<0.5%, e.g., `TRPV4`) $\rightarrow$ excluded (source: Reducing safety-related drug.pdf).
- **Hit-rate tiers (at $10\,\mu\text{M}$)**: Low (<1%), Medium (1–5%), High (5–20%), Very High (>20%) (source: Reducing safety-related drug.pdf).

## The Safety44 target classes and clinical liabilities

*(Note: Table 1 lists 44 total entries: 24 GPCRs, 8 ion channels [text notes 7 + hERG/KCNQ1/Nav1.5/Cav1.2/nAChR/GABA_A/NMDA/5-HT3], 7 enzymes [6 intracellular enzymes + 1 sentinel kinase LCK], 3 neurotransmitter transporters, and 2 nuclear receptors.)* (source: Reducing safety-related drug.pdf)

| Target Class | Count | Representative Targets (Gene) | Major Clinical ADR Liabilities |
|---|---|---|---|
| **GPCRs** (12 subfamilies) | **24** | `ADORA2A`, `ADRA1A`, `ADRA2A`, `ADRB1`, `ADRB2`‡, `CNR1`, `CNR2`, `CCKAR`, `DRD1`‡, `DRD2`‡, `EDNRA`, `HRH1`‡, `HRH2`, `OPRD1`, `OPRK1`‡, `OPRM1`‡, `CHRM1`, `CHRM2`‡, `CHRM3`, `HTR1A`, `HTR1B`, `HTR2A`‡, `HTR2B`, `AVPR1A` | Hypotension/hypertension (`ADRA1A/2A`), arrhythmia (`ADRB1/2`, `CHRM2`), **cardiac valvulopathy & pulmonary hypertension** (`HTR2B` agonism), abuse/respiratory depression (`OPRM1`, `CNR1`), teratogenicity (`EDNRA`), hallucinations/serotonin syndrome (`HTR2A`), sedation (`HRH1`) |
| **Ion channels** | **8** | `KCNH2` (hERG), `SCN5A` (Nav1.5), `CACNA1C` (Cav1.2)‡, `KCNQ1/KCNE1`, `CHRNA1/4`‡, `GABRA1`‡, `GRIN1` (NMDA)‡, `HTR3A` (5-HT3)‡ | **QT prolongation / TdP** (`KCNH2`, `KCNQ1`), **QRS/PR prolongation** (`SCN5A`), hypotension/short QT (`CACNA1C`), seizures (`GABRA1` antagonism, `GRIN1`), emesis (`HTR3A`) |
| **Enzymes & Kinase** | **7** | `ACHE`, `PTGS1` (COX1), `PTGS2` (COX2)‡, `MAOA`‡, `PDE3A`, `PDE4D`‡, **`LCK`** (sentinel kinase) | MI/stroke/atherothrombosis (`PTGS2`), hypertensive crisis / "cheese effect" & serotonin syndrome (`MAOA`), pro-arrhythmia & mortality (`PDE3A`), emesis/vasculitis (`PDE4D`), cholinergic crisis (`ACHE`), T-cell immunodeficiency (`LCK`) |
| **Transporters** | **3** | `SLC6A3` (DAT), `SLC6A2` (NET)‡, `SLC6A4` (SERT)‡ | Abuse/psychostimulation/seizures (`SLC6A3`), tachycardia/hypertension (`SLC6A2`), GI/serotonergic toxicity (`SLC6A4`) *(ADME transporters like OATP1B1 & CYPs are screened separately)* |
| **Nuclear receptors** | **2** | `AR` (androgen), `NR3C1` (glucocorticoid) | Endocrine/reproductive toxicity, prostate/breast carcinoma (`AR`), immunosuppression, hyperglycemia, osteoporosis, arrhythmia (`NR3C1`) |

(‡ = screened by all 4 companies; source: Reducing safety-related drug.pdf)

## Promiscuity index, safety margins, and case studies

- **Promiscuity index**: Defined as the percentage of targets ($\ge 50$ tested) showing **$>50\%$ inhibition at $10\,\mu\text{M}$** — **Selective** (`0–5%`), **Medium** (`5–20%`), **Promiscuous** (`>20%`) (source: Reducing safety-related drug.pdf).
  - In Novartis's archive: among **950 marketed drugs** (excluding antipsychotics), **66%** were selective and only **5%** promiscuous; among **48 withdrawn/discontinued drugs**, promiscuity jumped to **22%** (and **24%** in discontinued Novartis clinical candidates). Implementing early profiling reduced promiscuous Novartis development candidates from **21% (2004–2005)** to **0% (2008–2010)** (source: Reducing safety-related drug.pdf).
- **Binding vs. functional assays & concentration-response**: Single-point $10\,\mu\text{M}$ binding assays cannot distinguish agonists from antagonists (crucial e.g. for `5-HT2B` valvulopathy) and miss high-efficacy, low-affinity agonists; hits must be confirmed with full concentration-response functional assays ($\text{AC}_{50}$ / $K_i$) on **human** targets (species orthologues can diverge sharply) and also run on **active metabolites** (e.g., *N*-acetylprocainamide causes pro-arrhythmic $\text{K}^+$ channel block with longer half-life than procainamide) (source: Reducing safety-related drug.pdf).
- **Case study 1 — Lead optimization (RSK2 / `BIX 02565`)**: Lead RSK2 inhibitor (`IC50 = 1.1 nM`) caused acute hypotension in rats due to **92% inhibition of $\alpha_{1A}$-AR at $10\,\mu\text{M}$**. Modifying the R2 benzimidazole moiety produced Compound 15 (`RSK2 IC50 = 0.2 nM`, `0%` $\alpha_{1A}$-AR inhibition) with no cardiovascular liability in vivo (source: Reducing safety-related drug.pdf).
- **Case study 2 — Selectivity vs. Free-$C_{\max}$ Safety Margin (`Nav1.5`)**: A candidate with **32,000-fold biochemical selectivity** (`Primary IC50 = 0.5 nM` vs. `Nav1.5 IC50 = 16,000 nM`) still failed in Phase I because its human therapeutic free plasma concentration (**TFPC = 670 nM**) yielded only a **24-fold safety margin** against `Nav1.5` (below the **30-fold** threshold for QRS prolongation), causing PR prolongation in healthy volunteers at free $C_{\max} = 1,200\,\text{nM}$ (therapeutic index 1.8) (source: Reducing safety-related drug.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: The exact 44 human UniProt/ChEMBL target IDs from Bowes et al. (2012) should be hard-coded as Bio_V2's primary **Safety44 off-target alert list**, cross-referenced against offline SEA / QSAR target-prediction models and ChEMBL bioactivity lookups (source: Reducing safety-related drug.pdf).
- **Scientific guardrails**: (1) Even a 50+ target panel covers only **~1.5%** of the >20,000-gene human genome (voltage-gated ion channels, kinases, and epigenetic targets are under-represented) (source: Reducing safety-related drug.pdf). (2) Biochemical selectivity alone can be severely misleading—risk must be interpreted via **free-$C_{\max}$ safety margins** ($\text{Off-target } \text{AC}_{50} / \text{Free } C_{\max}$, e.g. $\ge 30\times$ for `Nav1.5`/hERG) and therapeutic indication context (source: Reducing safety-related drug.pdf).

## Related pages
- [[off-target-prediction-sea-and-safety44]]
- [[herg-cardiotoxicity]]
- [[daina-2019-swisstargetprediction]]
- [[wang-2016-improving-sea-target-prediction]]
- [[banerjee-2024-protox-3]]
- [[chembl-bioactivity-curation]]
