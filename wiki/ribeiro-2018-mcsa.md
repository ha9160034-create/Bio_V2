# Ribeiro et al. (2018) — Mechanism and Catalytic Site Atlas (M-CSA)

**Summary**: A Nucleic Acids Research database paper introducing M-CSA, which merges MACiE and the Catalytic Site Atlas (CSA) into a unified, manually curated database of enzyme active sites, catalytic residue roles, and stepwise reaction mechanisms.
**Category**: Pocket-Classification
**Sources**: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf
**Last updated**: 2026-12-11

---

## Citation and scope

António J. M. Ribeiro, Gemma L. Holliday, Nicholas Furnham, Jonathan D. Tyzack, Katherine Ferris, and Janet M. Thornton, "Mechanism and Catalytic Site Atlas (M-CSA): a database of enzyme reaction mechanisms and active sites," *Nucleic Acids Research*, 2018, Vol. 46, Database issue, D618–D623, doi:10.1093/nar/gkx1012 (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf).

M-CSA is an open data resource (`www.ebi.ac.uk/thornton-srv/m-csa`) created by merging two predecessor databases: **MACiE** (Mechanism, Annotation and Classification in Enzymes, focused on stepwise 2D curly-arrow reaction mechanisms) and **CSA** (Catalytic Site Atlas, focused on manually curated catalytic residues and PDB homologues) (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf).

## Database scale, coverage, and deduplication

- **Curated entries (as of September 2017)**: 961 total manually curated entries, split into **423 detailed mechanism entries** (MACiE-level stepwise annotation) and **538 catalytic site entries** (CSA-level catalytic residue annotation without full stepwise mechanism) (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf).
- **Enzyme Commission (EC) coverage**: Covers **81% (195/241)** of 3rd-level EC numbers with a PDB structure and **30% (840/2,793)** of 4th-level EC numbers with a PDB structure (out of 6,028 total EC reactions) (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf).
- **Structural domain coverage**: Captures **845 CATH v4.1 homologous superfamilies** out of 1,268 EC-annotated superfamilies (2,737 total in CATH v4.1) (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf).
- **Homology propagation**: Using **HMMER** searches against UniProtRef and wwPDB, M-CSA extends coverage to **51,993 homologous PDB structures** and **over 5 million UniProtKB sequences**, of which approximately **40% (PDB)** and **30% (UniProtKB)** retain a conserved active site (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf).
- **Deduplication during merge**: Manual curation identified and removed **303 CSA entries** that duplicated existing MACiE entries and **127 CSA entries** that duplicated other CSA entries, carefully preserving distinct mechanisms that share an EC number (e.g., three independent evolutionary origins for chloroperoxidase EC 1.11.1.10) or promiscuous structures catalyzing multiple reactions (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf).

## Mechanistic annotation and evidence rating

- **Multiple mechanism proposals**: Unlike legacy MACiE (which stored only one proposal per entry), M-CSA stores all competing literature proposals and rates each from **1 to 3 stars**:
  - **1 star**: Disproved by more recent experimental or computational data;
  - **2 stars**: Does not explain all available evidence;
  - **3 stars**: Consistent with all existing evidence (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf).
  Of the 423 detailed mechanism entries, **50 entries** have more than one mechanism proposal and **10** have more than two (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf).
- **Standardized ontology and reaction encoding**: Catalytic residue and cofactor roles use the **EMO ontology** and controlled vocabulary; overall reactions link to **KEGG**, **RHEA**, **ChEBI**, and **EC** numbers; stepwise electron-flow mechanisms are drawn with **ChemAxon MarvinJS (v17.15.0)** and stored in **MRV** format (embedding 2D coordinates and curly arrows); overall bond changes are computed from RXN files via **Reaction Decoder Tool (RDT)** / **EC-Blast** (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf).

## Amino acid catalytic propensity

M-CSA defines **catalytic propensity** as the ratio between an amino acid's frequency among catalytic residues and its background frequency across complete protein sequences (propensity > 1 indicates enrichment; < 1 indicates depletion) (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf):
- **Charged residues and cysteine** exhibit the highest catalytic propensities (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf).
- **Histidine** is **7 times more likely** to appear as a catalytic residue than expected by random chance (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf).
- **Hydrophobic residues** (alanine, leucine, glycine, valine—the four most abundant residues in these proteins) very rarely play a direct catalytic role (propensity < 1) (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf).

## Data access and technical architecture

- Built on **Django v1.10** + **PostgreSQL** with **LiteMol** 3D structure visualization highlighting active centers, substrates, and cofactors (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf).
- Provides **downloadable flat files** (both modern comprehensive M-CSA tables with reference PDB/UniProtKB IDs, EC numbers, reactants/products, catalytic residues, cofactors, and roles, as well as legacy CSA-format flat files for backward-compatible pipelines) (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf).
- Noted limitation: Homologue transfer relies on 1D sequence similarity (HMMER), which misses distant structural relatives or convergent active sites; future extensions target CATH structural alignment and 3D catalytic-residue template search (source: Mechanism and Catalytic Site Atlas (M-CSA) a database of enzyme reaction mechanisms and active sites.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Fully offline-compatible in Python via M-CSA flat-file downloads (PDB/UniProtKB/residue-number lookup tables) or optional REST/web queries; no external simulation binary is required to map known catalytic residues onto detected pockets.
- **Scientific guardrails**: (1) M-CSA covers only **30%** of 4th-level EC numbers with PDB structures and does not cover non-enzymatic receptors (e.g., GPCRs, ion channels, nuclear receptors), so absence of an M-CSA match never proves a pocket is non-orthosteric; (2) HMMER-transferred catalytic annotations retain a conserved active site in only ~40% of PDB homologues and ~30% of UniProtKB homologues—Bio_V2 must verify catalytic residue conservation and 3D spatial clustering inside the detected pocket before labeling a pocket as an active/orthosteric site; (3) residue catalytic propensity (e.g., His 7x enrichment, polar/charged enrichment vs. hydrophobic depletion) provides a strong biochemical prior for distinguishing catalytic active sites from purely hydrophobic allosteric or non-functional cavities.

## Related pages
- [[active-site-classification-mcsa]]
- [[binding-site-detection]]
- [[pocket-druggability]]
- [[pocket-similarity]]
- [[active-sites-in-silico-review-2022]]
- [[benchmarking-datasets]]
