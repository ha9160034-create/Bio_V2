# Active-Site Classification and M-CSA

**Summary**: Distinguishing catalytic/orthosteric active sites from allosteric and non-functional cavities combines curated mechanistic knowledgebases (M-CSA, UniProt, BioLiP2), biochemical residue propensities, evolutionary conservation, energy-landscape minimal frustration, and ligand-conditioned sequence/structure predictors.
**Category**: Pocket-Classification
**Sources**: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf; molecules-27-07103-v2.pdf; Zero-shot_protein-ligand_binding_site_prediction_f.pdf; ct6c00427.pdf; 12_Fantastic_Allosteric_Bindin.pdf
**Last updated**: 2026-12-11

---

## M-CSA: the gold-standard enzyme active-site knowledgebase

The **Mechanism and Catalytic Site Atlas (M-CSA)** (Ribeiro et al., *NAR* 2018) merges **MACiE** (stepwise 2D curly-arrow reaction mechanisms) and **CSA** (manually curated catalytic sites) into a single resource (`www.ebi.ac.uk/thornton-srv/m-csa`) (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf):
- **Curated scale**: **961 manually curated entries** (**423 detailed mechanism entries** + **538 catalytic site entries**), covering **81% (195/241)** of 3rd-level EC numbers and **30% (840/2,793)** of 4th-level EC numbers with PDB structures, plus **845 CATH v4.1 superfamilies** (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf).
- **Homology expansion**: Via **HMMER**, M-CSA maps onto **51,993 homologous PDB structures** and **>5 million UniProtKB sequences**, though only **~40% (PDB)** and **~30% (UniProtKB)** retain a conserved active site (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf).
- **Evidence rating**: Competing mechanism proposals are rated **1 star** (disproved), **2 stars** (incomplete), or **3 stars** (consistent with all evidence), with EMO-ontology residue roles and downloadable flat files (modern M-CSA + legacy CSA formats) (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf).

## Biophysical & evolutionary signatures of orthosteric active sites

Multiple independent lines of evidence distinguish catalytic/orthosteric sites from allosteric or non-functional pockets:
1. **Catalytic amino acid propensity (M-CSA)**: **Charged residues and cysteine** have the highest catalytic propensities; **histidine is 7× more likely** to be catalytic than expected by random chance, whereas abundant hydrophobic residues (**Ala, Leu, Gly, Val**) rarely play direct catalytic roles (propensity < 1) (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf).
2. **Minimal energy-landscape frustration (`frustratometeR`)**: Across 453 human kinases (`KinCoRe`), orthosteric ATP-binding sites (Types I, I.5, II) reside in **minimally frustrated basins ($Z > 0.78$)** for both conformational and mutational frustration, meaning substitutions are strongly destabilizing and evolutionary/geometric constraints are tightly locked—in stark contrast to neutrally frustrated allosteric pockets ($-1.0 \le Z \le 0.78$) (source: ct6c00427.pdf).
3. **High algorithmic visibility across paradigms**:
   - **Geometry + ML (`P2Rank`)**: Achieves **1.000 (100%) orthosteric recall** on 60 human proteins (58 orthosteric sites), vs. 0.659 on allosteric sites (source: 12_Fantastic_Allosteric_Bindin.pdf).
   - **Fine-tuned PLMs (`ESM2-650M`)**: Achieves **AUROC 0.941–0.975**, **AUPR 0.629–0.749**, and **micro-MCC 0.58–0.69** on orthosteric kinase ATP sites (Types I/I.5/II), markedly outperforming `P2Rank` (MCC 0.43–0.50) due to strong evolutionary conservation signals (source: ct6c00427.pdf).
   - **Template-based methods**: Reach up to **70% success** on conserved active sites, dropping to **33%** on non-conserved sites (source: molecules-27-07103-v2.pdf).

## Ligand-aware and zero-shot active-site localization

When a target lacks a 3D structure or co-crystal complex, or when distinguishing sites for specific cofactors/metals/substrates:
- **Ligand-specific predictors**: Target distinct chemical classes—e.g., metal-ion predictors (`CHED`, `FINDSITE-metal`, `IonCom`, `LMetalSite`) exploiting **Asp/Cys/Glu/His** coordination triads, DNA-binding (`TargetDNA`, `DRNApred`), and nucleotide-binding (`TargetS`, `TargetNUCs`) tools (source: molecules-27-07103-v2.pdf; Zero-shot_protein-ligand_binding_site_prediction_f.pdf).
- **Multiligand & zero-shot PLM+CLM prediction (Pourmirzaei et al., *Bioinformatics* 2026)**: On a BioLiP2 benchmark (**5,749 ligands**, 40% within-ligand CD-HIT clustering):
  - **Stage 2** (`ESM-2 650M` + learned ligand embeddings + cross-attention) reaches **0.5832** ligand-macro F1 on 45 overrepresented ligands (and **Zn²⁺ F1 = 0.8180**, beating single-sequence `Boltz-2x` at 0.557) and **0.3752** on 121 underrepresented ligands (source: Zero-shot_protein-ligand_binding_site_prediction_f.pdf).
  - **Stage 3** (`ESM-2 650M` + frozen `MolFormer` SMILES encoder) enables **zero-shot** residue localization for 5,583 unseen ligand IDs (**pooled F1 0.3109**, **ligand-macro F1 0.2338**, precision 0.3722, recall 0.2796), verified by native-vs-constant/mismatched/scrambled SMILES controls, though performance collapses on sugars/small polar ligands (e.g., BMA, MAN) and truncates SMILES >128 tokens (source: Zero-shot_protein-ligand_binding_site_prediction_f.pdf).

## Practical active-site classification hierarchy for `Bio_V2`

1. **Tier 1 — Direct database & homology annotation**: Map detected pockets (`P2Rank` / `fpocket`) against **M-CSA** flat files (exact PDB/UniProt or conserved HMMER catalytic residues), **UniProt** active/binding-site features, and **BioLiP2** co-complexes (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf; Zero-shot_protein-ligand_binding_site_prediction_f.pdf).
2. **Tier 2 — Biophysical & PLM confirmation**: Score pockets with `P2Rank` (high orthosteric recall) + fine-tuned `ESM2-650M` (conserved evolutionary signal) + catalytic-residue propensity (His/Cys/charged enrichment) + minimal frustration ($Z > 0.78$) (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf; ct6c00427.pdf; 12_Fantastic_Allosteric_Bindin.pdf).
3. **Tier 3 — Ligand-conditioned disambiguation**: When multiple plausible pockets exist for a specific query ligand (especially a cofactor, metal, or novel small molecule), use PLM+CLM zero-shot localization to bias pocket prioritization (source: Zero-shot_protein-ligand_binding_site_prediction_f.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: M-CSA flat-file lookup, UniProt feature parsing, catalytic propensity scoring, `P2Rank`, and `ESM2-650M` (+ `MolFormer`) all run **100% offline** in Python/CLI.
- **Scientific guardrails**: (1) **M-CSA coverage gap**: M-CSA covers only 30% of 4th-level EC enzymes with PDB structures and **0% of non-enzymatic targets** (GPCRs, ion channels, nuclear receptors)—absence of an M-CSA hit never implies a pocket is non-orthosteric; (2) **Verify HMMER transfers**: Because only ~40% of M-CSA PDB homologues conserve the catalytic residues, confirm exact residue identity and 3D proximity inside the candidate cavity before assigning an active-site label (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf); (3) **Zero-shot recall caution**: Do not use sequence-only zero-shot PLM+CLM predictions (recall 0.2796) to reject binders or discard valid 3D pockets (source: Zero-shot_protein-ligand_binding_site_prediction_f.pdf).

## Related pages
- [[ribeiro-2018-mcsa]]
- [[active-sites-in-silico-review-2022]]
- [[zero-shot-binding-site-prediction]]
- [[energy-landscape-plm-allostery]]
- [[p2rank-pocket-detection]]
- [[allosteric-site-prediction]]
- [[binding-site-detection]]
- [[pocket-druggability]]
