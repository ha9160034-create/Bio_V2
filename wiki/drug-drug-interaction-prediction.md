# Drug–Drug Interaction (DDI) Prediction

**Summary**: Pharmacokinetic (CYP450) and pharmacodynamic mechanisms of drug–drug interactions, multi-class DDI benchmarks (Deng, Ryu, DrugBank inductive S1/S2), evolution from SMILES/GNN encoders to multimodal biomedical knowledge-graph fusion (**CSK-DDI**), and cold-start generalization limits.
**Category**: Toxicity-OffTarget
**Sources**: CSK-DDI_compensating_structural_incompleteness_wit.pdf; gkae303.pdf; Reducing safety-related drug.pdf; fchem-13-1632046.pdf
**Last updated**: 2026-12-11

---

## Clinical relevance and mechanistic basis

Polypharmacy in aging and complex-disease populations makes **drug–drug interactions (DDIs)** a major driver of preventable morbidity, mortality, and post-marketing restrictions (source: CSK-DDI_compensating_structural_incompleteness_wit.pdf). DDIs arise via two primary mechanisms:

1. **Pharmacokinetic (PK) / Metabolic DDIs**: Mediated primarily by **Phase I Cytochrome P450 (CYP)** inhibition or induction—six major isoforms (**`CYP1A2`, `CYP2C19`, `CYP2C9`, `CYP2D6`, `CYP3A4`, `CYP2E1`**) account for **>90% of clinical drug metabolism** (source: gkae303.pdf). Classic example: **ketoconazole** (via its imidazole nitrogen) inhibits **CYP3A4**, blocking metabolism of **simvastatin**'s lactone ring and elevating systemic simvastatin exposure to cause myopathy/rhabdomyolysis (source: CSK-DDI_compensating_structural_incompleteness_wit.pdf).
2. **Pharmacodynamic (PD) DDIs**: Additive or synergistic off-target/on-target pathway collisions—e.g., combining **MAOA inhibitors** with SSRIs/serotonin agonists causes life-threatening **serotonin syndrome**, or with dietary tyramine causes hypertensive crisis ("cheese effect") (source: Reducing safety-related drug.pdf).

## Multi-class DDI benchmarks and evaluation regimes

| Benchmark Dataset | Scale | DDI Types | Split & Long-Tail Profile |
|---|---|---|---|
| **Deng's dataset** | 567 drugs, 37,159 pairs | 65 event types | Transductive (7:1:2); **41.5%** of event types have $\le 50$ pairs |
| **Ryu's dataset** | 1,689 drugs, 191,075 pairs | 86 event types | Transductive (7:1:2); **26.7%** have $\le 50$ pairs |
| **DrugBank Inductive** | 1,706 drugs, 191,808 pairs | 86 event types | **S1** (one unseen drug) and **S2** (both drugs unseen) cold-start partitions |

(source: CSK-DDI_compensating_structural_incompleteness_wit.pdf)

## Architectural evolution: Structure-only vs. Knowledge-Graph fusion

- **Structure-only models** (`DeepDDI`, `CASTER`, `SSI-DDI`, `MFFGNN`, `DDI-Hybrid`, `MI-DDI`): Encode SMILES, Morgan fingerprints, BRICS motifs, or atom–bond graphs. Confined to a closed molecular space, they miss shared metabolic pathways, transporters, and biological targets (source: CSK-DDI_compensating_structural_incompleteness_wit.pdf).
- **DDI-graph / contrastive models** (`MRCGNN`, `GoGNN`): Capture dual-view molecular + DDI-network topology (strong transductive performance: `MRCGNN` reaches Deng ACC 0.8979 / Ryu ACC 0.9567), but lack external biological context for unseen drugs (source: CSK-DDI_compensating_structural_incompleteness_wit.pdf).
- **Multimodal Biomedical KG fusion (`CSK-DDI`, `MUFFIN`, `DeepLGF`, `M2REMAP`)**:
  - **CSK-DDI** (Wang et al., 2026) fuses **BRICS motif sequences** (Transformer), **RDKit molecular graphs** (Relation-aware Graph Transformer with shortest-path virtual edges), and **localized DRKG subgraphs** (97,238 entities, 5.87M triples; $N_w=1, L_w=32$) via closed-loop cross-attention and a TransE-style alignment loss ($\mathcal{L}_{\text{align}} = \|e_{d_i} + r_{\text{type}} - e_{d_j}\|_2$, $\lambda = 0.1$) (source: CSK-DDI_compensating_structural_incompleteness_wit.pdf).
  - **Performance**: Outperforms all baselines in transductive settings (**Deng ACC 0.9114 / Macro-F1 0.7864** [0.8436 tuned]; **Ryu ACC 0.9716 / Macro-F1 0.9117**) and inductive cold-start (**S1 Macro-F1 50.3%, ACC 63.1%**; **S2 Macro-F1 23.8%, ACC 39.5%**). Removing the KG drops Deng Macro-F1 by **5.72%** (source: CSK-DDI_compensating_structural_incompleteness_wit.pdf).
  - **EHR-multimodal DDI (`M2REMAP`)**: Integrates chemical structures with clinical semantic embeddings from large-scale EHRs to jointly predict indications, mono-drug ADRs, and DDI side effects (source: fchem-13-1632046.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Bio_V2 can pair two offline Python layers: (1) **Tier-1 mechanistic CYP/off-target DDI risk** using offline CYP inhibition/substrate classifiers (`CYP1A2/2C9/2C19/2D6/3A4/2E1`, matching ProTox 3.0's 6-CYP panel) + Safety44 PD collision checks (`MAOA`, `SERT`, `hERG` additive QT risk), and (2) **Tier-2 multimodal DDI event classification** via open-source `CSK-DDI` (`github.com/cgwcbz2/CSK-DDI`) + local DRKG subgraphs for known/clinical drugs (source: CSK-DDI_compensating_structural_incompleteness_wit.pdf; gkae303.pdf).
- **Scientific guardrails**: (1) **Cold-start ceiling**: Even SOTA KG-fused DDI models achieve only **50.3% Macro-F1 (S1)** and **23.8% Macro-F1 (S2)** on unseen drugs, and require existing KG nodes/edges—for novel preclinical molecules absent from DRKG, rely on Tier-1 CYP/transporter/off-target mechanistic alerts rather than uncalibrated multi-class DDI labels (source: CSK-DDI_compensating_structural_incompleteness_wit.pdf). (2) Long-tail DDI event classes ($\le 50$ examples) have much higher false-negative rates than common CYP interactions (source: CSK-DDI_compensating_structural_incompleteness_wit.pdf).

## Related pages
- [[csk-ddi-knowledge-graph]]
- [[banerjee-2024-protox-3]]
- [[off-target-prediction-sea-and-safety44]]
- [[bowes-2012-safety44-profiling]]
- [[admet-prediction-platforms]]
- [[clinical-toxicity-clintox-and-sider]]
