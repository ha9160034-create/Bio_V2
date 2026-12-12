# Neves et al. (2018) — QSAR-Based Virtual Screening: Advances and Applications in Drug Discovery

**Summary**: Mini-review summarizing QSAR-based virtual screening (VS) best practices—combining Fourches et al. data curation and the 5 OECD validation principles—and prospective experimental hit rates (1–40% vs. 0.01–0.1% for HTS) across malaria, schistosomiasis, tuberculosis, viral infections, and 5-HT1A receptor targets.
**Category**: QSAR-ADMET
**Sources**: fphar-09-01275.pdf
**Last updated**: 2026-12-11

---

## Best Practices: Mandatory Curation + OECD Principles

Neves et al. (2018) emphasize that chemical and biological data errors are the primary obstacle to predictive QSAR modeling and argue that thorough data curation (Fourches et al., 2010, 2015, 2016) should be added as a mandatory preliminary rule alongside the 5 OECD (2004) regulatory validation principles (source: fphar-09-01275.pdf):

- **Data curation steps**: Remove organometallics, counterions, mixtures, and inorganics; normalize specific chemotypes; clean structures (detect valence violations); standardize tautomeric forms; aromatize rings; and average, aggregate, or remove duplicate records to yield a single bioactivity value per compound (source: fphar-09-01275.pdf).
- **OECD 5 principles**: (1) a defined endpoint, (2) an unambiguous algorithm, (3) a defined domain of applicability, (4) appropriate measures of goodness-of-fit, robustness, and predictivity, and (5) a mechanistic interpretation, if possible (source: fphar-09-01275.pdf).

## QSAR Virtual Screening Funnel vs. High-Throughput Screening (HTS)

QSAR-based virtual screening acts as a funnel that reduces a large chemical library ($10^5\text{--}10^7$ structures) to $10^1\text{--}10^3$ prioritized candidates for experimental testing, combined with empirical filters (e.g., Lipinski's Rule of 5), chemical similarity cutoffs, ADMET/toxicity QSAR filters, and synthetic feasibility/purchasability checks (source: fphar-09-01275.pdf). Following experimental hit confirmation, multi-parameter optimization (MPO) balances potency, selectivity, and PK/toxicity across hit-to-lead cycles (source: fphar-09-01275.pdf).

- **Hit-rate comparison**: Experimental HTS of $10^5\text{--}10^6$ compounds typically achieves hit rates of **0.01%–0.1%**, whereas validated QSAR-based VS achieves hit rates of **1%–40%** at substantially lower cost (source: fphar-09-01275.pdf).
- **HTS + QSAR enrichment case studies (mGlu5 GPCR)**:
  - *mGlu5 positive allosteric modulators* (Mueller et al., 2010): Primary HTS of ~144,000 compounds yielded 1,356 hits (**0.94%** hit rate); continuous neural-network QSAR models trained on these data screened ~450,000 compounds, selecting 824 for testing with **232 confirmed actives (28.2% hit rate)** (source: fphar-09-01275.pdf).
  - *mGlu5 antagonists* (Rodriguez et al., 2010 / Mueller et al., 2012): HTS of ~160,000 compounds gave 624 hits (**0.2%** hit rate); QSAR screening of ~700,000 ChemDiv compounds yielded 88 confirmed actives (**3.6% hit rate**) (source: fphar-09-01275.pdf).

## Prospective Experimental Validation Case Studies

| Therapeutic Area / Target | Training Data & Method | Library Screened & Tested | Experimental Outcome |
|---|---|---|---|
| **Malaria (*P. falciparum* 3D7)** (Zhang et al., 2013) | 3,133 compounds; Dragon 0D–2D + ISIDA-2D fragments; SVM consensus; Sphere Exclusion splits | ChemBridge; 176 predicted actives + 42 predicted inactives (negative controls) | **25 confirmed actives** with novel scaffolds and low mammalian cytotoxicity; **42/42 (100%)** negative controls confirmed inactive (source: fphar-09-01275.pdf) |
| **Schistosomiasis (*S. mansoni* SmTGR)** (Neves et al., 2016) | Binary QSAR models on curated SmTGR inhibitors | ChemBridge; 29 prioritized compounds | **6 hits** active against schistosomula, **3** against adult worms (**20.6% hit rate**); low-$\mu$M novel scaffolds (source: fphar-09-01275.pdf) |
| **Schistosomiasis (SmTGR oxadiazoles)** (Melo-Filho et al., 2016) | Continuous combi-QSAR consensus (2D + 3D QSAR) + 5 in-house PK/toxicity QSAR filters | ChemBridge; top 10 compounds tested | LabMol-17 & LabMol-19 active at low $\mu$M in both parasite life stages (**20.6% hit rate**) (source: fphar-09-01275.pdf) |
| **Tuberculosis (*M. tuberculosis* H37Rv)** (Gomes et al., 2017) | Literature chalcones; SAR + binary ML/fingerprint QSAR with 5-fold external CV | Designed heteroaryl chalcone series | 5 nitro-heteroaryl chalcones with nM MIC vs. replicating and low-$\mu$M vs. non-replicating bacteria; 4 more potent than isoniazid; low cytotoxicity (source: fphar-09-01275.pdf) |
| **Influenza A neuraminidase** (Lian et al., 2015) | Binary SVM & Naive Bayes QSAR (4 descriptor/ML combinations) | 15,600 in-house compounds; 60 tested | **9 inhibitors** (5 nM oseltamivir derivatives + 4 low-$\mu$M novel scaffolds) (source: fphar-09-01275.pdf) |
| **HIV-1 integrase** (Kurczyk et al., 2015) | Two-step binary QSAR + privileged fragments | 1.5M commercial compounds; 13 tested | **2 novel chemotypes** inhibiting HIV-1 replication (source: fphar-09-01275.pdf) |
| **5-HT1A serotonin receptor** (Luo et al., 2014) | Binary QSAR consensus with Dragon descriptors | 4 commercial libraries; 15 tested | **9/15 (60%)** active at low nM; best hit $K_i = 2.3\text{ nM}$ (source: fphar-09-01275.pdf) |

## Common Failure Modes Critiqued

- **"Button pushers"**: Running automated ML pipelines without analyzing chemical/biological data quality or understanding model limitations (source: fphar-09-01275.pdf).
- **"Vicious statistical cycle"**: Obsessing solely over internal statistical metrics ("which metric or algorithm is best?") instead of external validation, applicability domain enforcement, and prospective experimental confirmation (source: fphar-09-01275.pdf).
- **Human-in-the-loop selection**: Collaborative selection by both computational modelers and domain medicinal chemists consistently outperforms purely automated or purely experimental workflows (source: fphar-09-01275.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: The full QSAR-VS workflow (RDKit curation, 2D fingerprints/descriptors, `scikit-learn`/`XGBoost` consensus models, 5-fold external CV, AD filtering) runs completely offline in Python (source: fphar-09-01275.pdf).
- **Scientific guardrails**:
  - Always combine potency QSAR with ADMET/toxicity QSAR filters and Lipinski/PAINS filters in a multi-parameter optimization (MPO) cascade rather than ranking solely by target score (source: fphar-09-01275.pdf).
  - Avoid the "vicious statistical cycle"—report external validation and Applicability Domain coverage, and pair QSAR-VS with orthogonal structure-based [[virtual-screening]] when target 3D structures are available (source: fphar-09-01275.pdf).

## Related pages
- [[qsar-modeling-and-oecd-principles]]
- [[cherkasov-2014-qsar-modeling]]
- [[oecd-qsar-reporting-best-practices]]
- [[chemical-structure-curation-rdkit]]
- [[virtual-screening]]
- [[chemical-screening-artifacts]]
