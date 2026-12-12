# Wang et al. (2026) — CSK-DDI: Compensating Structural Incompleteness with Knowledge Graph World Knowledge for DDI Modeling

**Summary**: Introduces CSK-DDI, a multimodal multi-class drug–drug interaction (DDI) framework that fuses BRICS motif sequences (Transformer), atom-level molecular graphs, and localized DRKG biomedical knowledge-graph subgraphs (Relation-aware Graph Transformers with shortest-path virtual edges) via closed-loop cross-attention and a TransE-style inductive alignment loss.
**Category**: Toxicity-OffTarget
**Sources**: CSK-DDI_compensating_structural_incompleteness_wit.pdf
**Last updated**: 2026-12-11

---

## Problem motivation and multimodal architecture

Structure-only DDI predictors (SMILES, motifs, molecular graphs) operate inside a closed molecular space and fail to capture extrinsic biological pathways, shared metabolizing enzymes, or pharmacological context—a weakness amplified in **cold-start** scenarios involving newly developed drugs (source: CSK-DDI_compensating_structural_incompleteness_wit.pdf). CSK-DDI addresses this by unifying three complementary channels (hidden dimension $d_h = 128$, dropout $0.2$) (source: CSK-DDI_compensating_structural_incompleteness_wit.pdf):

1. **BRICS motif sequence channel**: Decomposes SMILES into chemically meaningful functional substructures using the **BRICS** algorithm and encodes them via a standard multi-head self-attention Transformer + global mean pooling + residual projection to yield $f_d^{\text{motif}}$ (source: CSK-DDI_compensating_structural_incompleteness_wit.pdf).
2. **Molecular graph channel**: RDKit atom–bond graph augmented with **shortest-path virtual edges** ($\tilde{r}_{uv} = r_{uv}$ if $\delta_{uv}=1$, else $R + \delta_{uv}$) and processed by a **Relation-aware Graph Transformer** incorporating discrete relation embeddings and continuous spatial decay $\text{MLP}(\delta_{uv})$, read out via global mean pooling to $f_d^{\text{mol}}$ (source: CSK-DDI_compensating_structural_incompleteness_wit.pdf).
3. **Biomedical Knowledge Graph (KG) channel**: Extracts a drug-centered local subgraph from **DRKG** (Drug Repurposing Knowledge Graph: **97,238 entities, 5,874,261 triples** spanning drugs, genes, diseases, pathways; >99.6% DrugBank ID mapping rate) using $N_w = 1$ random walk of length $L_w = 32$, augmented with shortest-path virtual edges and encoded by the same Relation-aware Graph Transformer (read out at the central drug node as $f_d^{\text{KG}}$) (source: CSK-DDI_compensating_structural_incompleteness_wit.pdf).
4. **Closed-loop cross-attention fusion**: Sequential cross-modal refinement—(i) motifs queried by graphs, (ii) graphs queried by KG, (iii) KG queried by updated motifs—averaged and projected via an FFN to produce $z_d$, concatenated for pair $(d_i, d_j)$ into an MLP softmax classifier over $C$ DDI types (source: CSK-DDI_compensating_structural_incompleteness_wit.pdf).
5. **Inductive cold-start alignment**: Adds a TransE-inspired auxiliary regularization loss $\mathcal{L}_{\text{align}} = \|e_{d_i} + r_{\text{type}} - e_{d_j}\|_2$ weighted by $\lambda = 0.1$ ($\mathcal{L} = \mathcal{L}_{\text{DDI}} + \lambda \mathcal{L}_{\text{align}}$) so unseen drugs without training DDI labels obey relational geometry via their KG context and molecular structure (source: CSK-DDI_compensating_structural_incompleteness_wit.pdf).

## Benchmark datasets and evaluation results

- **Datasets**:
  - **Deng's dataset**: **567 drugs, 37,159 pairs, 65 event types** (long-tail: 41.5% of event types have $\le 50$ pairs).
  - **Ryu's dataset**: **1,689 drugs, 191,075 pairs, 86 event types** (26.7% with $\le 50$ pairs).
  - **DrugBank inductive split**: **1,706 drugs, 191,808 pairs, 86 types**, strictly partitioned into **S1** (one unseen drug) and **S2** (both drugs unseen) (source: CSK-DDI_compensating_structural_incompleteness_wit.pdf).

### Transductive performance (7:1:2 split)

| Method | Deng ACC | Deng Macro-F1 | Deng Macro-Rec | Ryu ACC | Ryu Macro-F1 | Ryu Macro-Rec |
|---|---|---|---|---|---|---|
| DeepDDI | 0.7807 | 0.6055 | 0.5839 | 0.9323 | 0.8643 | 0.8512 |
| MUFFIN | 0.8269 | 0.5245 | 0.4844 | 0.9510 | 0.8566 | 0.8339 |
| MRCGNN (strongest baseline) | 0.8979 | 0.7791 | 0.7688 | 0.9567 | 0.8894 | 0.8727 |
| **CSK-DDI (Ours)** | **0.9114** | **0.7864** | **0.8654** | **0.9716** | **0.9117** | **0.8975** |

(source: CSK-DDI_compensating_structural_incompleteness_wit.pdf)

### Inductive cold-start performance (DrugBank)

| Method | S1 Macro-F1 (%) | S1 ACC (%) | S2 Macro-F1 (%) | S2 ACC (%) |
|---|---|---|---|---|
| KG-DDI | 26.1 | 46.7 | 1.1 | 32.2 |
| DeepLGF | 39.7 | 60.7 | 4.8 | 31.9 |
| CSMDDI | 45.5 | 62.6 | 19.8 | 37.3 |
| **CSK-DDI** | **50.3** | **63.1** | **23.8** | **39.5** |

(source: CSK-DDI_compensating_structural_incompleteness_wit.pdf)

- **Ablations & sensitivity**: Removing the KG dropped Deng Macro-F1 by **5.72%** (ACC −4.24%); removing the molecular graph dropped Macro-F1 by **2.17%**; replacing cross-attention with concatenation degraded all metrics. Optimal Deng hyperparameters (`lr = 5e-4`, `WD = 1e-6`) pushed Macro-F1 to **0.8436**, whereas `lr = 5e-3` collapsed Macro-F1 to 0.5085 (source: CSK-DDI_compensating_structural_incompleteness_wit.pdf).
- **Mechanistic case study (Simvastatin + Ketoconazole)**: Structural attention highlighted simvastatin's **lactone ring** and ketoconazole's **imidazole nitrogen**, while KG path weights focused on **CYP3A4** (linking also to erythromycin), accurately recovering the CYP3A4-inhibition mechanism leading to elevated simvastatin exposure and myopathy/rhabdomyolysis risk (source: CSK-DDI_compensating_structural_incompleteness_wit.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Open-source PyTorch code and data are publicly released (`https://github.com/cgwcbz2/CSK-DDI`, Zenodo `10.5281/zenodo.21415769`) and run offline in Python with RDKit + local DRKG graph files (source: CSK-DDI_compensating_structural_incompleteness_wit.pdf).
- **Scientific guardrails**: (1) For **brand-new preclinical candidates** absent from DRKG (no DrugBank ID or known target edges), CSK-DDI's KG subgraph cannot be directly extracted unless Bio_V2 first populates predicted target/CYP edges (e.g., via SEA, SwissTargetPrediction, or ProTox CYP models). (2) Even with KG context, fully inductive **S2** Macro-F1 remains low (**23.8%**, ACC **39.5%**), so multi-class DDI predictions between two novel compounds must be flagged as low-confidence hypotheses (source: CSK-DDI_compensating_structural_incompleteness_wit.pdf).

## Related pages
- [[drug-drug-interaction-prediction]]
- [[off-target-prediction-sea-and-safety44]]
- [[banerjee-2024-protox-3]]
- [[admet-prediction-platforms]]
