# Zheng et al. (2026) — Scaffold Splits Hide Structural-Frontier Failures in ADMET Models

**Summary**: Introduces a deterministic, label-free 70/10/20 structural-frontier split (ranking Bemis–Murcko scaffold groups by robust physicochemical descriptor radius and local sparsity) across 6 public TDC ADMET tasks, demonstrating that ordinary scaffold splits hide an 87.0% median (130.3% mean; 75.9% without BBB) primary-error inflation—including a sub-chance BBB ranking inversion (AUROC 0.409)—which survives a higher-capacity GNN and is not closed by distributionally robust training penalties (MV-FREX, V-REx, GroupDRO, CVaR).
**Category**: QSAR-ADMET
**Sources**: 2607.10729v1.pdf
**Last updated**: 2026-12-11

---

## Label-Free Structural-Frontier Split Construction

While standard Bemis–Murcko scaffold splits prevent close-analogue leakage, they reduce continuous, representation-dependent chemical support to a binary holdout (source: 2607.10729v1.pdf). Zheng et al. (2026) construct a **70/10/20 structural-frontier split** using identical acyclic-partitioned scaffold units (empty-scaffold compounds split into deterministic descriptor-space cells of $\le 50$ molecules) as a ratio- and group-matched scaffold control (source: 2607.10729v1.pdf):

- For each scaffold group $s$ with median robustly scaled RDKit descriptor vector $c_s$, define its global remoteness $r_s$ (distance from the median scaffold) and local sparsity $d_s$ (mean distance to its 10 nearest scaffold centers):
  $$q_s = \frac{1}{2}\text{rank}_{01}(r_s) + \frac{1}{2}\text{rank}_{01}(d_s)$$
- The highest-$q_s$ (most remote and locally sparse) scaffold groups form the **20% test set**, the next **10%** form validation, and the inner **70%** form training—strictly **label-free** (source: 2607.10729v1.pdf).

## Six Public ADMET Tasks and Headline Frontier Error Inflation

Evaluated across 468 primary runs (5 paired seeds; 1,024-bit radius-2 Morgan FP + 64-unit ReLU MLP) and 46 graph-network capacity-control runs (304,260-parameter MPNN) on 6 curated TDC experimental ADMET endpoints: **BBB** ($n=1,941$), **HIA** ($n=577$), **CYP2D6** ($n=12,888$), **PPBR** ($n=1,578$), **Aqueous Solubility / AqSolDB** ($n=9,690$), and **DILI** ($n=475$) (source: 2607.10729v1.pdf):

| Task | Primary Metric | Scaffold 80/10/10 | Matched Scaffold (70/10/20) | Frontier ERM (MLP) | Frontier MV-FREX (MLP) | Frontier ERM (MPNN) |
|---|---|---|---|---|---|---|
| **BBB** | AUROC $\uparrow$ | 0.885 ± 0.019 | 0.879 ± 0.020 | **0.409 ± 0.005** | 0.409 ± 0.004 | 0.659 ± 0.093 (vs. 0.888 matched) |
| **HIA** | AUROC $\uparrow$ | 0.692 ± 0.169 | 0.717 ± 0.161 | **0.538 ± 0.015** | 0.535 ± 0.024 | 0.527 ± 0.028 (vs. 0.683 matched) |
| **CYP2D6** | AUPRC $\uparrow$ | 0.581 ± 0.027 | 0.569 ± 0.017 | **0.383 ± 0.005** | 0.383 ± 0.005 | 0.461 ± 0.029 (vs. 0.632 matched) |
| **DILI** | AUROC $\uparrow$ | 0.747 ± 0.046 | 0.811 ± 0.025 | **0.584 ± 0.029** | 0.589 ± 0.033 | 0.733 (1 seed; vs. 0.765 matched) |
| **PPBR** | MAE $\downarrow$ | 10.457 ± 1.349 | 11.234 ± 0.653 | **17.897 ± 0.104** | 17.869 ± 0.100 | — |
| **Solubility** | MAE $\downarrow$ | 1.364 ± 0.028 | 1.373 ± 0.040 | **1.915 ± 0.022** | 1.917 ± 0.015 | — |

- **Magnitude of hidden failure**: Relative to the matched 70/10/20 scaffold split, the structural frontier inflates primary error ($1-\text{AUROC/AUPRC}$ or MAE) by a **taskwise median of 87.0%** and a skew-sensitive **mean of 130.3%** (95% bootstrap interval 52.1–246.0%; **75.9% mean / 59.7% median** when BBB is excluded) (source: 2607.10729v1.pdf).
- **BBB ranking inversion (AUROC = 0.409)**: Not a prevalence-shift artifact (AUROC is prevalence-invariant; exact prevalence reweighting leaves AUROC at 0.409). True BBB permeability correlates negatively with frontier score ($\rho = -0.455$), whereas the MLP's predicted probability correlates positively ($\rho = +0.369$), so ranking stays above chance **within** novelty strata (AUROC 0.563) but inverts **across** strata (AUROC 0.384) (source: 2607.10729v1.pdf).
- **Capacity control (MPNN)**: Upgrading to a 304k-parameter MPNN removes the BBB inversion (AUROC rises from 0.409 to 0.659), yet the endpoint-wide frontier error inflation remains massive (**mean 82.8%** across the 4 binary tasks) (source: 2607.10729v1.pdf).

## Comparison Against Published Hard Splitters and Robust Training Objectives

- **Vs. Lo-Hi and DataSAIL**: Over covered tasks, mean primary-error inflation over matched scaffold is **118.9% (Frontier)** vs. **96.0% (DataSAIL)** vs. **54.1% (Lo-Hi)**; only the frontier drives BBB below chance (0.409 vs. 0.695 Lo-Hi / 0.618 DataSAIL). However, **no single splitter is uniformly hardest**: DataSAIL makes HIA harder (AUROC 0.412 vs. 0.538) but PPBR slightly easier ($-7.6\%$), while Lo-Hi makes CYP2D6 harder (+71% vs. +43%) and is infeasible for PPBR (source: 2607.10729v1.pdf).
- **Failure of distributionally robust objectives**: Testing **MV-FREX** (multi-view tail-risk + outward slope penalty over ECFP, MACCS, atom-pair, and physchem quartile bins), **V-REx**, **smooth worst-group**, and **sample-tail CVaR** yielded **no reliable error reduction**: MV-FREX changed frontier error by only **+0.160%** (95% CI $[-0.429, 0.844]\%$) for the MLP and **$-1.9\%$** (CI $[-8.0, 3.9]\%$) for the MPNN. Because environment penalties only protect observed source-distribution bins, **frontier robustness is fundamentally a data-support / Applicability Domain problem rather than a loss-function problem** (source: 2607.10729v1.pdf).
- **Representation dependence of novelty**: Pairwise Spearman correlations among novelty scores across `{ECFP, MACCS, atom-pair, physchem}` averaged only **0.321**, and **ECFP vs. physchem agreed at only 0.198**—meaning a molecule can appear in-domain in ECFP space while sitting far outside physicochemical support (source: 2607.10729v1.pdf).

## CMNPD Marine Natural Products Audit (Label Provenance Warning)

Auditing **31,561** marine natural products from CMNPD reveals two critical guardrails (source: 2607.10729v1.pdf):
1. **Computed labels are not biological ground truth**: CMNPD's 6 ADMET columns are legacy **BIOVIA Pipeline Pilot 18.1 predictions**, not experimental measurements; scoring against them measures **teacher agreement**, never biological accuracy (source: 2607.10729v1.pdf).
2. **Severe view-dependent OOD shift**: **80.3%** of CMNPD compounds exceed the maximum PPBR training coordinate in physicochemical space despite appearing near-domain in ECFP space; Pipeline Pilot's own BBB teacher coverage collapses from **97.4%** in Q1 to **0.73%** in Q5, and solubility teacher MAE degrades from 1.160 to 5.434 (Spearman $0.609 \to -0.012$) (source: 2607.10729v1.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: The structural-frontier split and multi-view novelty coordinates (`ECFP`, `MACCS`, `atom-pair`, `RDKit physchem`) are 100% deterministic, label-free, and offline in Python (`rdkit` + `scikit-learn`/`scipy`) (source: 2607.10729v1.pdf).
- **Scientific guardrails**:
  - **Never rely on a single Bemis–Murcko scaffold split** as proof of ADMET generalization; always pair it with a structural-frontier split (and/or temporal split) in `Bio_V2` validation (source: 2607.10729v1.pdf).
  - **Multi-view Applicability Domain**: Do not rely solely on ECFP Tanimoto similarity to flag OOD molecules—because ECFP and physicochemical novelty correlate at only $\rho = 0.198$, `Bio_V2` must check **both** structural-fingerprint similarity AND robust-scaled physicochemical descriptor distance/sparsity (source: 2607.10729v1.pdf).
  - **Never mix computed ADMET labels** (e.g., Pipeline Pilot / CMNPD) into experimental ground-truth training or evaluation sets (source: 2607.10729v1.pdf).

## Related pages
- [[applicability-domain-and-splitting]]
- [[molecular-ml-benchmarks-tdc-moleculenet]]
- [[huang-2021-therapeutics-data-commons]]
- [[admet-prediction-platforms]]
- [[admetlab-3-2024]]
