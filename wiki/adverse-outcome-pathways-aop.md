# Adverse Outcome Pathways (AOPs) and Molecular Initiating Events (MIEs)

**Summary**: The OECD-harmonized Adverse Outcome Pathway (AOP) framework linking chemically agnostic Molecular Initiating Events (MIEs) through Key Events (KEs) and Key Event Relationships (KERs) to apical Adverse Outcomes (AOs), and how MIE/KE predictors bridge off-target pharmacology with organ and clinical toxicity.
**Category**: Toxicity-OffTarget
**Sources**: nihms955797.pdf; gkae303.pdf; nihms-1921747.pdf; RA-016-D6RA05786A.pdf; fchem-13-1632046.pdf
**Last updated**: 2026-12-11

---

## Core AOP hierarchy and principles

Developed to translate rapid molecular/in silico/in vitro data streams into regulatory-relevant human and ecological safety decisions under REACH and TSCA, an **Adverse Outcome Pathway (AOP)** is a structured causal chain across biological levels of organization (source: nihms955797.pdf):

1. **Molecular Initiating Event (MIE)**: The initial direct interaction between a chemical stressor and a biological macromolecule (receptor binding/activation/antagonism, covalent protein/DNA modification, transporter or enzyme inhibition) (source: nihms955797.pdf).
2. **Key Events (KEs)**: Measurable intermediate perturbations at molecular, cellular, tissue, or organ scales—detectable within **hours to days** rather than weeks/months/years for apical pathology (source: nihms955797.pdf).
3. **Key Event Relationships (KERs)**: Directed causal linkages validated via weight-of-evidence (tailored Bradford–Hill criteria) (source: nihms955797.pdf).
4. **Adverse Outcome (AO)**: Apical endpoint of clinical or regulatory concern (e.g., cholestatic liver injury, skin sensitization, neoplasia, population decline) (source: nihms955797.pdf).

- **Chemically agnostic & network-extensible**: AOPs encode biological response-response logic independent of any specific chemical structure. Linear AOPs combine into **AOP networks** via shared KEs (capturing multi-pathway and mixture effects) and **quantitative AOPs (qAOPs)** incorporating dose-response and homeostatic feedback (source: nihms955797.pdf).
- **OECD AOP Wiki**: Launched under OECD guidance (since 2012), `https://aopwiki.org` archives **>200 AOPs** for harmonized international regulatory acceptance (source: nihms955797.pdf).

## Mechanistic AOPs implemented in computational toxicology

| Toxicity Domain | Representative AOP / KE | MIEs / Early KEs Modeled In Silico | Apical AO |
|---|---|---|---|
| **Liver injury (DILI/HILI)** | AOP 27 (`BSEP`), AOP 220 (`CYP2E1`), AOP 273 (Mitochondria), AOP 34/36/57–62/232/317 (Steatosis) | `BSEP`/`ABCB11` inhibition; `CYP2E1` ROS/Nrf2-ARE; mitochondrial complexes I–V; `PXR`, `LXR`, `AhR`, `CAR`, `PPARα/β/γ`, `HNF4α`, `FXR`, `GR` | Cholestasis, steatosis, liver necrosis/cancer (source: nihms-1921747.pdf) |
| **Neurotoxicity & endocrine (ProTox 3.0)** | 14 MIE models + 12 Tox21 AOP pathways (7 NR + 5 SR) | `THRα`, `THRβ`, `TTR`, `RYR`, `GABAR`, `NMDAR`, `AMPAR`, `KAR`, `AChE`, `CAR`, `PXR`, `NADHOX`, `VGSC`, `NIS` (external AUROC 0.91–0.99) | Developmental/adult neurotoxicity, endocrine disruption (source: gkae303.pdf) |
| **Mutagenicity** | **KE 185** ("Increase, Mutations") network | Nitroaromatic bioactivation $\rightarrow$ **KE 97** (DNA alkylation); planar intercalation $\rightarrow$ **KE 1635** (strand breaks) & **KE 1194** (DNA damage); electronic stress $\rightarrow$ **KE 1634** (oxidative stress) & **KE 155** (DNA repair) | Gene mutations / carcinogenesis (source: RA-016-D6RA05786A.pdf) |
| **Skin sensitization** | **AOP 40** | Covalent electrophilic modification of skin proteins $\rightarrow$ inflammatory cytokines $\rightarrow$ T-cell proliferation | Allergic contact dermatitis (EU animal-free Bayesian ITS replacement) (source: nihms955797.pdf) |
| **Ecotoxicology / Mixtures** | **AOP 25** & Neonicotinoid network | nAChR activation (honeybees); steroidogenesis inhibition (fish) | Colony decline; reduced egg production (source: nihms955797.pdf) |

## Phenotypic anchoring and integrated testing (IATA)

Rather than treating any single in silico model or in vitro assay as an infallible gold standard, AOPs serve as a scaffold for **Integrated Approaches to Testing and Assessment (IATA)**—for example, combining structural alerts + Nrf2/ARE assays for DILI (source: nihms-1921747.pdf), or weighting multi-KE in vitro batteries via Bayesian networks for skin sensitization (source: nihms955797.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Bio_V2 can embed an offline **MIE $\rightarrow$ KE $\rightarrow$ AO mapping table** (JSON/SQLite curated from AOP-Wiki) that automatically links predicted protein off-targets (from SEA, SwissTargetPrediction, or Tox21/MIE classifiers) to downstream organ/clinical hazards and explains *why* a molecule is flagged (source: nihms955797.pdf; gkae303.pdf).
- **Scientific guardrails**: (1) **MIE activation $\neq$ guaranteed AO**: homeostatic repair, low systemic exposure (ADME/toxicokinetics), and host factors modulate signal propagation from early KEs to apical clinical toxicity (source: nihms955797.pdf). (2) Conceptual alignment of QSAR descriptors to KEs (as in KE 185) aids interpretability but does not substitute for formal Bradford–Hill weight-of-evidence validation (source: RA-016-D6RA05786A.pdf).

## Related pages
- [[aop-21st-century-toxicology]]
- [[banerjee-2024-protox-3]]
- [[dili-hepatotoxicity]]
- [[mutagenicity-ames-and-toxicophores]]
- [[off-target-prediction-sea-and-safety44]]
- [[qsar-modeling-and-oecd-principles]]
