# Nogrady & Weaver (2005) — Medicinal Chemistry: A Molecular and Biochemical Approach (3rd Ed.)

**Summary**: Foundational 664-page Oxford University Press medicinal chemistry textbook organizing drug design into General Molecular Principles (Chapters 1–3: drug-likeness, physicochemical/electronic/stereochemical properties, multiphore design, SAR/QSAR, and ADME/metabolism) and Target-Centered Drug Design (Chapters 4–9: neurotransmitters, hormones, immunomodulators, ion channels/transporters, enzymes, and pathogens).
**Category**: QSAR-ADMET
**Sources**: medicinal-chemistry.pdf
**Last updated**: 2026-12-11

---

> [!NOTE]
> **Partial Ingestion Notice**: Because `medicinal-chemistry.pdf` is a 664-page textbook, this page extracts only its complete Table of Contents, Preface, Part I conceptual framework, and core SAR/ADME/drug-likeness scope (Chapters 1 & 3) rather than full-text ingestion of Chapters 4–9 (source: medicinal-chemistry.pdf).

## Textbook Organization (9 Chapters, 2 Parts)

- **Part I — General Molecular Principles of Drug Design (Chapters 1–3)**:
  - **Chapter 1**: Drug molecules—definition of a drug-like molecule (DLM), pharmaceutical/pharmacokinetic/pharmacodynamic phases, multiphore fragments (pharmacophore, toxicophore, metabophore), bioisosteres, physicochemical properties (water structure, solubility, partition coefficients, surface activity), shape/conformation/stereochemistry, electronic properties, and QM/MM prediction (source: medicinal-chemistry.pdf).
  - **Chapter 2**: Receptors—binding interactions, classical binding theories, experimental quantification, signal transduction, target selection, and rational polypharmacy (source: medicinal-chemistry.pdf).
  - **Chapter 3**: Designing drug molecules to fit receptors—the multiphore strategy, lead identification (rational design, HTS, focused libraries), lead synthesis, **pharmacodynamic optimization (analog synthesis & QSAR)**, **pharmacokinetic/pharmaceutical optimization (Phase I & Phase II metabolism, ADME)**, and progression to clinical trials (source: medicinal-chemistry.pdf).
- **Part II — Biochemical Considerations: From Druggable Targets to Diseases (Chapters 4–9)**:
  - Chapters 4–6: Endogenous messenger targets (neurotransmitters, steroid/peptide hormones, immunomodulators) (source: medicinal-chemistry.pdf).
  - Chapters 7–8: Endogenous non-messenger cellular/macromolecular targets (membranes, voltage- and ligand-gated ion channels, transporters, enzymes, nucleic acids, lipids) (source: medicinal-chemistry.pdf).
  - Chapter 9: Exogenous pathogens and toxins (prions, viruses, bacteria, fungi, parasites, antidotes) (source: medicinal-chemistry.pdf).

## Core Drug-Likeness, SAR, and ADME Principles Extracted

1. **Drug-Like Molecule (DLM) & Multiphore Concept**: Small organic drugs typically have $\text{MW} < 800\text{ g/mol}$ (most $< 500\text{ g/mol}$, matching Lipinski's Rule of 5), balancing aqueous solubility in blood, lipophilicity to cross lipid barriers, and conformational rigidity (excessive flexibility allows promiscuous off-target binding and toxicity). A drug is conceptualized as a **multiphore** composed of a **pharmacophore** (receptor binding), **metabophore** (metabolic fate), and **toxicophore** (toxicity risk), optimized via **bioisosteric replacement** (source: medicinal-chemistry.pdf).
2. **Three Phases of Drug Processing & Physiological pH**:
   - *Pharmaceutical phase*: Disintegration/dissolution and chemical stability across GI pH gradients—**stomach pH 1.8–2.2** (pepsin, acid hydrolysis of esters) $\to$ **duodenum pH 4.5–7.8** $\to$ **small intestine pH 6.0–8.3 / 7.8–8.4** (main passive absorption site due to villous surface area; arterial/venous blood and CSF **pH 7.4**; urine **pH 5.6–7.0**). Because passive intestinal diffusion favors un-ionized species, **weak bases** absorb more readily in the intestine than weak acids (source: medicinal-chemistry.pdf).
   - *Pharmacodynamic phase*: Lead optimization via analog synthesis (homologation, double-bond rigidification—e.g., prednisone's $\Delta^1$-double bond boosts activity ~30-fold over cortisol—and ring variations) coupled iteratively with **QSAR** modeling (source: medicinal-chemistry.pdf).
   - *Pharmacokinetic phase (Metabolism)*:
     - **Phase I functionalization**: CYP450-mediated oxidations (aliphatic $\omega$/$\omega$-1 oxidation, alkene epoxidation—e.g., carbamazepine $\to$ reactive 10,11-epoxide, aromatic *para*-hydroxylation via arene epoxide, $N$-oxidation/$N$-dealkylation, $O$-dealkylation, $S$-oxidation), reductions (carbonyl, nitro via CYP450/NADPH), and ester/amide hydrolyses (source: medicinal-chemistry.pdf).
     - **Phase II conjugation**: Glucuronidation ($O$-, $N$-, $S$-, $C$-), sulfation, amino acid, acetyl, methyl, and glutathione (GSH) conjugation (source: medicinal-chemistry.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Textbooks provide conceptual chemical/pharmacological priors rather than software; their physiological pH table (stomach 1.8, intestine 6.0–8.3, blood/CSF 7.4) directly informs `Bio_V2`'s pH-dependent ionization/$\log D_{7.4}$ calculations and [[ligand-preparation-and-protonation]] workflows (source: medicinal-chemistry.pdf).
- **Scientific guardrails**:
  - Account for **metabolic soft spots** (alkene epoxidation, aromatic hydroxylation, ester hydrolysis at gastric pH 1.8) and **bioactivation** (reactive epoxides/nitroso intermediates) when interpreting QSAR/ADMET predictions—parent-only models miss active or toxic metabolites (source: medicinal-chemistry.pdf).

## Related pages
- [[admet-prediction-platforms]]
- [[qsar-modeling-and-oecd-principles]]
- [[ligand-preparation-and-protonation]]
- [[daina-2017-swissadme]]
- [[chemical-screening-artifacts]]
