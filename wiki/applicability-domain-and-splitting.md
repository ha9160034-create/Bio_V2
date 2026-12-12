# Applicability Domain and Dataset Splitting Strategies

**Summary**: Synthesizes molecular dataset splitting protocols (Random, Bemis–Murcko Scaffold, Temporal, Cold-Start, Lo-Hi/DataSAIL, and Structural-Frontier splits) and Applicability Domain (AD) / uncertainty frameworks, highlighting why standard scaffold splits hide 87% median ADMET error inflation at sparse physicochemical frontiers.
**Category**: QSAR-ADMET
**Sources**: 2607.10729v1.pdf; nihms553656.pdf; MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf; 2102.09548v2.pdf; The ChEMBL Database in 2023 a drug discovery platform spanning multiple bioactivity data types and time periods.pdf; gkae236.pdf; ReMoD-Mol_reliability-aware_multimodal_learning_wi.pdf
**Last updated**: 2026-12-11

---

## Hierarchy of Dataset Splitting Strategies

Random splits leak close structural analogues across training and test sets, yielding artificially optimistic performance estimates (source: MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf; 2607.10729v1.pdf). Modern QSAR/ADMET validation uses progressively stricter out-of-distribution (OOD) splits:

| Split Type | Mechanism | Strengths & What It Tests | Known Blind Spots / Failure Modes |
|---|---|---|---|
| **Random Split** | Uniform random 80/10/10 or 8:1:1 partition | Simple baseline; still used in older MoleculeNet physical-chemistry tasks and ADMETlab 3.0 internal benchmarks (source: MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf; gkae236.pdf) | Severe analogue leakage; heavily overestimates prospective deployment accuracy (source: 2607.10729v1.pdf) |
| **Bemis–Murcko Scaffold Split** | Groups molecules by 2D ring-and-linker framework (RDKit) into disjoint folds (e.g., 70/10/20 in TDC) | Prevents exact-scaffold leakage; community standard in TDC and MoleculeNet (HIV, BACE, BBBP) (source: MoleculeNet_A_Benchmark_for_Molecular_Machine_Lear.pdf; 2102.09548v2.pdf) | **Hides structural-frontier failures**: reduces continuous support to a binary holdout; leaves acyclic molecules in one heterogeneous bucket unless cell-partitioned (source: 2607.10729v1.pdf) |
| **Temporal (Time) Split** | Train on older publications/patents/releases, test on newer ones (e.g., PDBbind, ChEMBL `DOCS.YEAR` / `CHEMBL_RELEASE_ID`, TDC BindingDB 2013–18 $\to$ 2019–21) | Most realistic proxy for prospective medicinal chemistry progression (Sheridan) (source: nihms553656.pdf; The ChEMBL Database in 2023 a drug discovery platform spanning multiple bioactivity data types and time periods.pdf) | Exposes 33.9%–43.6% PCC collapse on TDC DTI-DG; timestamps often unavailable for legacy ADMET datasets (source: 2102.09548v2.pdf) |
| **Cold-Start / Combination / Compounds-Out** | Hold out unseen drugs, unseen protein targets, or unseen mixture constituents | Essential for DTI (`multi_pred.DTI`), drug synergy, and chemical mixtures (source: 2102.09548v2.pdf; nihms553656.pdf) | Requires multi-entity grouping metadata |
| **Low-Similarity Splitters (`Lo-Hi`, `DataSAIL`)** | Optimization-based partitioning enforcing low fingerprint similarity / leakage bounds | Harder than standard scaffold splits (mean error inflation +54.1% Lo-Hi, +96.0% DataSAIL) (source: 2607.10729v1.pdf) | Can discard molecules (Lo-Hi shrinks test set to 14%) or become MIP-infeasible (Lo-Hi fails on PPBR) (source: 2607.10729v1.pdf) |
| **Structural-Frontier Split** (Zheng et al., 2026) | Label-free 70/10/20 split holding out the 20% scaffold groups with highest $q_s = \frac{1}{2}\text{rank}_{01}(r_s) + \frac{1}{2}\text{rank}_{01}(d_s)$ (global physicochemical radius + 10-NN sparsity) | Ratio- and group-matched to scaffold control; exposes **87.0% median (130.3% mean; 75.9% excl. BBB)** error inflation and BBB ranking inversion (AUROC 0.409 vs. 0.879) (source: 2607.10729v1.pdf) | Induces label-prevalence shift as a natural consequence of structural selection; should be reported *beside* scaffold splits, not instead of them (source: 2607.10729v1.pdf) |

## Contradictions & Key Empirical Lessons on OOD Generalization

- **Robust training penalties do NOT solve frontier OOD failures**: Across 468 MLP runs and 46 MPNN capacity-control runs, distributionally robust objectives (**MV-FREX**, **V-REx**, **smooth worst-group**, **sample-tail CVaR**) changed frontier error by only $+0.16\%$ (MLP) to $-1.9\%$ (MPNN)—statistically indistinguishable from ERM. Similarly, on TDC's temporal DTI-DG benchmark, IRM (0.284) and GroupDRO (0.384) underperformed ERM (0.427), while MMD (0.433) and CORAL (0.432) offered negligible gains (source: 2607.10729v1.pdf; 2102.09548v2.pdf).
- **Implication**: Generalization at the edge of chemical space is fundamentally a **data-support and Applicability Domain problem**, not a loss-function problem (source: 2607.10729v1.pdf).

## Applicability Domain (AD) and Uncertainty Quantification (UQ)

OECD Principle 3 requires every QSAR/ADMET model to define its **Applicability Domain**—the chemical structure and response space where predictions remain reliable (source: nihms553656.pdf).

1. **Multi-view novelty is essential (Tanimoto alone is insufficient)**: Zheng et al. (2026) demonstrated that novelty rankings across `{ECFP, MACCS, atom-pair, RDKit physchem}` have a mean pairwise Spearman correlation of only **0.321**, and **ECFP vs. physchem correlate at only 0.198**. In the 31,561-compound CMNPD marine natural product audit, **80.3%** of molecules exceeded maximum PPBR training physicochemical coordinates while appearing in-domain in ECFP space (source: 2607.10729v1.pdf).
2. **External AD validation (Cherkasov/Tropsha rule)**: Any proposed AD cutoff must be validated on held-out test data to prove that predictive error is significantly lower inside the AD than outside (source: nihms553656.pdf).
3. **Modern UQ mechanisms and their caveats**:
   - **Conformal Prediction** (used in ChEMBL v26+ Random Forest target prediction): Provides finite-sample marginal coverage *under exchangeability*, but that guarantee **breaks** under deliberate structural-frontier distribution shifts (source: The ChEMBL Database in 2023 a drug discovery platform spanning multiple bioactivity data types and time periods.pdf; 2607.10729v1.pdf).
   - **Evidential Deep Learning & MC Dropout** (used in ADMETlab 3.0 API): Separates epistemic/aleatoric regression uncertainty (`evidential_total`) and flags `low confidence` classifications above the maximum Youden's index threshold (source: gkae236.pdf).
   - **Distinguish task-level vs. molecule-level reliability**: Frameworks like ReMoD-Mol learn *task-level* modality reliability weights shared across all molecules, which do **not** provide per-compound uncertainty or AD bounds (source: ReMoD-Mol_reliability-aware_multimodal_learning_wi.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Multi-view AD checks (max ECFP4/Morgan Tanimoto similarity + robust-scaled RDKit physicochemical distance & 5-NN/10-NN local sparsity) and both Bemis–Murcko scaffold splits and Zheng et al. structural-frontier splits run 100% offline in Python (`rdkit`, `scikit-learn`, `scipy`) (source: 2607.10729v1.pdf).
- **Scientific guardrails**:
  - **Dual-axis AD gate in `Bio_V2`**: Flag any query compound as **Out-of-Domain (Low Confidence)** if it fails *either* structural similarity (e.g., low Morgan-r2 Tanimoto to training neighbors) *or* physicochemical support (high robust descriptor radius / local sparsity), because ECFP and physchem novelty disagree ($\rho = 0.198$) (source: 2607.10729v1.pdf).
  - **Always report paired splits**: Evaluate every `Bio_V2` ADMET/QSAR model on **both** a 70/10/20 Bemis–Murcko scaffold split and a matched 70/10/20 structural-frontier split (plus temporal split when ChEMBL/patent dates exist) (source: 2607.10729v1.pdf; The ChEMBL Database in 2023 a drug discovery platform spanning multiple bioactivity data types and time periods.pdf).

## Related pages
- [[scaffold-splits-admet-failures-2026]]
- [[qsar-modeling-and-oecd-principles]]
- [[molecular-ml-benchmarks-tdc-moleculenet]]
- [[admetlab-3-2024]]
- [[chembl-bioactivity-curation]]
