# Liao et al. (2022) — In Silico Methods for Identification of Potential Active Sites of Therapeutic Targets

**Summary**: A Molecules review categorizing computational binding-site identification and druggability assessment methods, comparing major tools (MetaPocket 2.0, COACH, PockDrug, FTMap, SiteMap), cataloging key databases and benchmarks, and advocating orthogonal consensus workflows combined with cosolvent MD.
**Category**: Pocket-Classification
**Sources**: molecules-27-07103-v2.pdf
**Last updated**: 2026-12-11

---

## Citation and scope

Jianbo Liao, Qinyu Wang, Fengxu Wu, and Zunnan Huang, "In Silico Methods for Identification of Potential Active Sites of Therapeutic Targets," *Molecules*, 2022, 27, 7103, doi:10.3390/molecules27207103 (source: molecules-27-07103-v2.pdf).

Because up to **60% of clinical trial failures** are attributed to non-druggable targets (and overall drug development failure remains ~96%), computer-aided binding-site identification and early druggability assessment are essential prerequisites before docking and lead discovery (source: molecules-27-07103-v2.pdf).

## Taxonomy of binding-site identification methods

- **Ligand-specific methods**: Specialized for distinct ligand classes—metal ions (CHED, FINDSITE-metal, IonCom searching Asp/Cys/Glu/His triads), DNA (MetaDBSite, DNABR, TargetDNA, DRNApred), nucleotides (TargetS, TargetSOS, TargetNUCs), and SXGBsite. High accuracy for their target ligand class, poor generalization outside it (source: molecules-27-07103-v2.pdf).
- **General-purpose methods**:
  - *Sequence-based* (ConCavity, MPLs-Pred): Rely on MSA residue conservation; high false-positive rates because non-binding structural residues are also conserved, and 3D physicochemical properties are ignored (source: molecules-27-07103-v2.pdf).
  - *Template-based* (LIBRA-WA, bSiteFinder): Transfer sites from homologous templates; achieve up to **70%** success on conserved sites but drop to **33%** on non-conserved targets and cannot discover novel pockets (source: molecules-27-07103-v2.pdf).
  - *Geometry-based* (Fpocket, CASTp, SiteMap, DoGSite): α-shape, sphere-based, or grid-based cavity detection; high accuracy on rigid, well-formed pockets, but miss shallow/hydrophilic or flexible cavities and ignore binding energetics (source: molecules-27-07103-v2.pdf).
  - *Energy-based* (SITEHOUND, FTSite, FTMap): Rank surface regions by probe interaction energy; capture energetics without relying on cavity geometry proxies, but overlook pockets poorly recognized by probes and exclude explicit geometric descriptors (source: molecules-27-07103-v2.pdf).
  - *Consensus-based*:
    - **MetaPocket 2.0**: Combines **8 predictors** (LIGSITEcs/c, PASS, Q-SiteFinder, SURFNET, Fpocket, ConCavity, GHECOM, POCASA), selecting the top 3 sites per method (24 total), hierarchically clustering them, summing Z-scores, and mapping residues via NACCESS (source: molecules-27-07103-v2.pdf).
    - **COACH**: Combines **5 predictors** (TM-SITE, S-SITE, COFACTOR, FINDSITE, ConCavity) via an SVM to output a confidence **C-score** (0–1, calibrated to MCC) from PDB or FASTA (via I-TASSER) (source: molecules-27-07103-v2.pdf).

## Taxonomy of druggability assessment methods

- **Knowledge-based**: Highest accuracy when close homologs (**>70% sequence identity**) exist in DrugBank, ChEMBL, DrugCentral, BioLiP, or ClinicalTrials.gov, but fails for novel targets lacking precedent (source: molecules-27-07103-v2.pdf).
- **Sequence-based**: Fast ML/regression from sequence descriptors, but predicts **<10% of the human proteome** as druggable with low accuracy due to missing 3D/dynamic context (source: molecules-27-07103-v2.pdf).
- **Structure-based**: Uses 3D pocket descriptors—**size and enclosure** discriminate non-druggable from difficult sites, while **hydrophobicity** discriminates difficult from druggable sites (source: molecules-27-07103-v2.pdf).
- **Hotspot-based**: Maps energetic hotspots (correlating with NMR fragment screening) without needing training datasets, but neglects protein flexibility on static structures (source: molecules-27-07103-v2.pdf).

## Quantitative comparison of joint detection + druggability tools

| Tool | Paradigm | Scoring & Druggability Thresholds | Strengths & Limitations |
|---|---|---|---|
| **SiteMap** (Schrödinger) | Geometry-based (commercial) | **SiteScore > 0.8** = binding site; **Dscore > 0.83** = druggable (<0.83 non-druggable) | Used in **53.3%** of surveyed 2016–2022 druggability studies; **86%–96%** accuracy on large validation/test sets; stronger on enzyme sites than receptor sites; commercial license (source: molecules-27-07103-v2.pdf) |
| **PockDrug-Server** | Geometry-based (7 LDA models, 9 descriptors from 52 pool) | **Average probability > 0.5** = druggable (druggable mean **0.87 ± 0.15** vs. less druggable **0.18 ± 0.15**); separates pockets ≥14 vs. <14 residues | Reports mean ± SD; robust across pocket estimation methods (fpocket / prox); free web server (source: molecules-27-07103-v2.pdf) |
| **FTMap** | Energy / hotspot-based (16 organic probes, CHARMM) | Consensus cluster strength **S > 16** + at least one secondary hotspot within **8 Å** = druggable | Training-set-free; matches NMR fragment screening; **fails on proteins >1,100 residues** due to memory limits; rigid receptor (source: molecules-27-07103-v2.pdf) |

## Consensus recommendations and dynamic extensions

- **Orthogonal consensus principle**: Combining two *different* paradigms—specifically a geometry-based tool (**SiteMap** or **PockDrug**) with an energy/hotspot-based tool (**FTMap**)—significantly increases confidence (e.g., MvfR/LasI case studies). Combining closely similar geometric tools adds runtime without orthogonal signal; pockets predicted by only one method should be flagged as secondary/alternative targets rather than discarded outright (source: molecules-27-07103-v2.pdf).
- **Standard benchmarks**: The **Huang & Schroeder (2006)** set (48 unbound/bound pairs + 210 bound structures) is the most widely used cross-tool benchmark, alongside **LigASite v7.0** (337 apo proteins), **COACH** (500 proteins, 815 ligands), **FINDSITE** (901 complexes), and **SiteMap** (538 proteins) (source: molecules-27-07103-v2.pdf).
- **Addressing static-structure limits**: Cosolvent MD and **multiple-ligand-mapping MD (mLMMD)** (which introduces multiple probe types simultaneously without artificial probe–probe repulsion artifacts) overcome static-structure blindness and reveal cryptic pockets such as Bcl-xL (source: molecules-27-07103-v2.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: `SiteMap` is commercial (Schrödinger) and `PockDrug`/`FTMap`/`COACH`/`MetaPocket 2.0` are external web servers; for an offline `Bio_V2` pipeline, replicate the review's **orthogonal consensus principle** locally by pairing a geometry/ML detector (`fpocket` or `P2Rank`) with an energetic/probe or cosolvent MD layer ([[mixed-solvent-molecular-dynamics]]).
- **Scientific guardrails**: (1) Adopt clear quantitative thresholds for druggability triage (e.g., matching PockDrug > 0.5 / SiteMap Dscore > 0.83 / FTMap S > 16 + secondary hotspot within 8 Å); (2) Never rely on sequence-only druggability (<10% proteome recall) or template-only site prediction (33% on non-conserved targets) when a 3D structure or AlphaFold model is available; (3) Beware FTMap's >1,100-residue failure limit and static-receptor false negatives for cryptic pockets.

## Related pages
- [[binding-site-detection]]
- [[pocket-druggability]]
- [[fpocket-and-mdpocket]]
- [[p2rank-pocket-detection]]
- [[hussein-2015-pockdrug]]
- [[mixed-solvent-molecular-dynamics]]
- [[benchmarking-datasets]]
