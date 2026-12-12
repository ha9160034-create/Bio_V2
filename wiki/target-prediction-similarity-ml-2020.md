# Mathai & Kirchmair (2020) — Similarity-Based Methods vs. Machine Learning for Target Prediction

**Summary**: Benchmarks 2D Morgan2/ECFP4 max-Tanimoto similarity against binary-relevance Random Forest target prediction across 1.015M ChEMBL24 bioactivities and ChEMBL25 time-splits, showing that simple similarity outperforms Random Forests in both target coverage (4,239 vs. 1,798 proteins) and top-k success across nearly all testing scenarios, while both degrade steeply below $T_c < 0.33$.
**Category**: Toxicity-OffTarget
**Sources**: ijms-21-03585-v3.pdf
**Last updated**: 2026-12-11

---

## Curation protocol and experimental design

Bioactivity records were extracted from **ChEMBL24** (and newly added records from **ChEMBL25** for time-split validation) using strict curation rules (source: ijms-21-03585-v3.pdf):
- `confidence_score` = 7 or 9 (single protein or protein complex); `potential_duplicate = 0`; `data_validity_comment` null or manually validated; `standard_type` in `{Kd, Potency, AC50, IC50, Ki, EC50}`; excluding inconclusive comments and censored `>`/`>=` values $< 20,000\,\text{nM}$.
- Unit conversion ($\mu\text{g/mL} \rightarrow \text{nM}$ via RDKit `ExactMolWt`), salt/element filtering, non-isomeric canonical SMILES, median aggregation of duplicates.
- **Activity zone buffering**: **Active** $\le 10,000\,\text{nM}$ (**732,570** pairs), **Inactive** $\ge 20,000\,\text{nM}$ (**282,618** pairs), discarding the ambiguous **10–20 μM grey zone** (163,914 pairs), leaving **1,015,188 pairs** (**546,981 unique compounds, 4,676 targets**) partitioned 90:10 into knowledge base and external test set (source: ijms-21-03585-v3.pdf).

### Two compared methods (both using RDKit Morgan2 / ECFP4, 2048-bit)
1. **Similarity-based (`maxTC`)**: Ranks all **4,239 targets** with $\ge 1$ known active by the maximum pairwise Tanimoto coefficient (`maxTC`) between the query and each target's ligand set (ties broken by next-highest TCs) (source: ijms-21-03585-v3.pdf).
2. **Binary-relevance Random Forest (ML)**: Trains one grid-searched `scikit-learn` RF classifier (`n_estimators` $\in \{200,500,1000\}$, `max_depth` $\in \{25..100\}$, 10-fold CV MCC) per target with $\ge 25$ actives (**1,798 targets**, only **42%** of similarity scope), supplementing confirmed inactives with random presumed inactives to a **10:1 inactive:active ratio** (required for 1,793/1,798 targets) (source: ijms-21-03585-v3.pdf).

## Benchmark performance across three validation regimes

| Testing Scenario | Similarity Top-3 / Top-5 / Top-15 Success | ML (RF) Top-3 / Top-5 / Top-15 Success | Similarity Top-3 / Top-5 / Top-15 Recovery | ML (RF) Top-3 / Top-5 / Top-15 Recovery |
|---|---|---|---|---|
| **1. External random split (ChEMBL24, ~44k)** | **86% / 88% / 93%** | 82% / 86% / 91% | **72% / 79% / 87%** | 69% / 75% / 84% |
| **2. Time-split within scope (ChEMBL25, >18k)** | **58% / 61% / 69%** | 53% / 57% / 65% | **47% / 53% / 63%** | 44% / 50% / 60% |
| **3. Close-to-real-world (all ChEMBL25, 20,061)** | **55% / 59% / 66%** | 49% / 52% / 59% | **45% / 51% / 61%** | 40% / 45% / 54% |

*(Similarity maintained virtually identical top-k accuracy across all 4,239 targets vs. the 1,798-target ML subset; requiring 50/75/100 min actives for RF shrank target scope to 1,296/1,066/899 with negligible top-k gain.)* (source: ijms-21-03585-v3.pdf)

### Deconvolution by query-to-training similarity (Morgan2 `maxTC`)

- **High similarity ($T_c > 0.66$)**: Similarity ranked a true target #1 in **95%** (ChEMBL24) and **93%** (ChEMBL25) of cases (vs. RF **90%** / **86%**); top-15 recovery **100%** (source: ijms-21-03585-v3.pdf).
- **Medium similarity ($0.33 \le T_c \le 0.66$)**: Similarity outperformed RF by 6–13 percentage points (ChEMBL25 top-3/5/15: **70%/76%/88%** vs. RF **59%/65%/76%**) (source: ijms-21-03585-v3.pdf).
- **Low similarity ($T_c < 0.33$)**: Both methods collapsed sharply—ChEMBL25 top-3/5/15 success was only **5%/7%/13%** (Similarity) vs. **4%/7%/13%** (RF), proving RF did **not** meaningfully generalize to novel scaffolds under real-world time-splits (source: ijms-21-03585-v3.pdf).
- **1-year temporal drift**: Between ChEMBL24 and ChEMBL25 alone, top-5 success dropped by an average of **~25%** due to newly explored chemical and target spaces—confirming that **distance-stratified validation** is essential to measure real-world reliability (source: ijms-21-03585-v3.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: `maxTC` similarity search with RDKit Morgan2 (`radius=2, 2048 bits`) over curated ChEMBL actives is ultra-fast, trivial to maintain offline, covers **2.4× more targets** (including data-sparse targets with 1–24 ligands), and beats per-target Random Forests without needing presumed-inactive sampling (source: ijms-21-03585-v3.pdf).
- **Scientific guardrails**: Bio_V2 **must** report the query's `maxTC` (Morgan2) alongside every predicted off-target and bin confidence into **High ($T_c > 0.66$)**, **Medium ($0.33\text{–}0.66$)**, and **Low ($< 0.33$, ~5–13% success—unreliable)** rather than presenting uncalibrated target ranks (source: ijms-21-03585-v3.pdf).

## Related pages
- [[off-target-prediction-sea-and-safety44]]
- [[wang-2016-improving-sea-target-prediction]]
- [[daina-2019-swisstargetprediction]]
- [[applicability-domain-and-splitting]]
- [[chembl-bioactivity-curation]]
