# Zhang & Bowman (2026) — Decrypting Cryptic Pockets with Physics-Based Simulations and Artificial Intelligence

**Summary**: A Current Opinion in Structural Biology review synthesizing physics-based MD/enhanced-sampling pipelines, AI/protein language model predictors, and hybrid simulation-trained deep learning models (PocketMiner, BioEmu) for discovering and targeting cryptic binding pockets.
**Category**: Pocket-Classification
**Sources**: nihms-2147761.pdf
**Last updated**: 2026-12-11

---

## Citation and scope

Si Zhang and Gregory R. Bowman, "Decrypting cryptic pockets with physics-based simulations and artificial intelligence," *Current Opinion in Structural Biology*, 2026, 96:103215, doi:10.1016/j.sbi.2025.103215 (source: nihms-2147761.pdf).

Cryptic pockets are transient cavities formed by thermal conformational fluctuations—typically closed and invisible in experimental ground-state structures, exacerbated by cryogenic crystallography (~100 K) restricting flexibility (source: nihms-2147761.pdf). They arise from four distinct motion classes: (A) loop motion (e.g., DHFR, apo 2W9T / holo 2W9S), (B) secondary structure motion (e.g., LpqN, 6E5D / 6E5F), (C) secondary structure change (e.g., CIB1, 1Y1A chains A/B), and (D) interdomain motion (e.g., nopaline-binding periplasmic protein, 4POI / 5OTA) (source: nihms-2147761.pdf). Clinical and translational successes include the KRAS G12C switch-II cryptic pocket targeted by FDA-approved covalent inhibitors **AMG 510** and **MRTX849**, and an extended cryptic pocket in **CB1** bridging the orthosteric site and signaling residue D2.50 enabling rational design of **VIP36** (source: nihms-2147761.pdf).

## Physics-based simulation methods

Even hundreds of microseconds of unbiased MD can miss high-energy secondary-structure rearrangements occurring on microsecond-to-minute timescales, motivating adaptive and enhanced sampling (source: nihms-2147761.pdf):
- **FAST (Fluctuation Amplification of Specific Traits) + MSMs**: Iteratively runs MD, maps explored conformational space, and launches new trajectories toward larger pocket volumes or inter-residue distances; Markov State Models (MSMs) discretize the landscape and weight conformations for **Boltzmann docking** and **PopShift** (accounting for both state probabilities and binding affinities), discovering ligands for TEM-1 β-lactamase and the 5-HT3A receptor (source: nihms-2147761.pdf).
- **Ebola VP35 case study**: Combining FAST + Folding@home + **Exposons** (residues with highly correlated solvent-exposure changes) + **CARDS** (dihedral-angle correlation for allosteric coupling) + **DiffNets** (supervised autoencoder) uncovered a helix-5-displacement cryptic pocket allosterically coupled to dsRNA-binding residue **F239**, later validated experimentally (source: nihms-2147761.pdf).
- **CV-dependent enhanced sampling**: Well-tempered **Metadynamics** along PCA-derived essential dynamics CVs (from an initial 100 ns unbiased MD) mapped cryptic pockets in Mcl-1; **Weighted Ensemble (WE) + Mixed-Solvent MD (MSMD)** using normal mode analysis (NMA) progress coordinates and **xenon** probes (>400 μs data) mapped dynamic probe binding and allosteric networks in WT KRAS and KRAS G12D (source: nihms-2147761.pdf).
- **CV-independent enhanced sampling**: **SWISH** (Sampling Water Interfaces through Scaled Hamiltonians, HREX-based) scales solvent–apolar protein nonbonded interactions with organic probes to open cryptic sites in TEM-1 β-lactamase, IL-2, and PLK1; **SWISH-X** integrates **OPES MultiThermal** for faster exploration across proteins and PPI interfaces (TEM-1, Bcl-XL, IL-2, MDM2, HPV-11 E2) (source: nihms-2147761.pdf).
- **Mixed-Solvent MD (MSMD) cautions**: Captures induced-fit and quantitative probe-occupancy free energies (e.g., CrypToth with topological data analysis), but risks protein destabilization, insufficient sampling, and probe-selection bias when used alone (source: nihms-2147761.pdf).

## AI-driven cryptic pocket prediction

- **AlphaFold2 / AlphaFold3 ensembles**: Stochastic MSA subsampling generates structural ensembles, but AlphaFold2 recapitulated cryptic pockets in only **6 out of 10 proteins** (Meller et al.) and provides no thermodynamic Boltzmann weights; however, AlphaFold-generated conformers accelerate downstream MD/MSM discovery compared to crystal structures, and **AlphaFold3** supports protein–ligand co-folding (source: nihms-2147761.pdf).
- **Sequence-based PLM predictors**:
  - Škrhák et al. (2023) trained neural networks on **ProtT5-XL-U50**, **ESM-1b**, and **ProtBert-BFD** embeddings evaluated on **CryptoSite** (**93 apo–holo pairs**); ProtT5-XL-U50 and ESM-1b outperformed ProtBert-BFD and slightly surpassed structure-based CryptoSite in ROC-AUC (source: nihms-2147761.pdf).
  - **CryptoBench** (Škrhák et al., 2024): Expanded benchmark of **1,107 apo–holo pairs** curated by pocket RMSD; an **ESM2-3B** neural network achieved higher test AUC than PocketMiner (note: trained on different datasets) (source: nihms-2147761.pdf).
  - **CryptoBank** (Martinez et al., 2025): Largest cryptic-site database built from **>5.5 million apo–holo structural alignments** in the PDB; a supervised classifier (trained on **71 cryptic** and **128 non-cryptic** examples) flagged **~200,000 apo–holo combinations**. Fine-tuned **ProtT5-XL-UniRef50** performed well at **>20% sequence identity** to CryptoBank entries but showed limited generalization to novel sequences. CryptoBank analysis revealed cryptic pockets predominantly bind larger ligands (**MW > 300 Da**) and lie in deeper, buried regions (**RSA < 0.3**) rather than exposed surfaces (**RSA > 0.3**), motivating a ~6,000-fragment cryptic-pocket screening library (source: nihms-2147761.pdf).

## Hybrid simulation + ML models

| Model | Architecture / Inputs | Training Data | Accuracy & Speed | Key Limitation |
|---|---|---|---|---|
| **CryptoSite** (2016) | Structure + on-the-fly MD features | 84 confirmed PDB cryptic pockets (93 apo–holo pairs) | ROC-AUC **0.85**; **~1 day** per protein | Computationally expensive on-the-fly simulation (source: nihms-2147761.pdf) |
| **PocketMiner** (2023) | Geometric Vector Perceptron (GVP) GNN on single static structure (dihedrals, inter-residue distances/directions) | 3,290 MD conformations from **38 proteins** (39 cryptic pockets); labeled by LIGSITE volume change & max fpocket druggability | ROC-AUC **0.87**; **seconds** per protein (**>1,000× faster** than CryptoSite) | Predicts residue participation only, not open 3D coordinates (source: nihms-2147761.pdf) |
| **BioEmu** (2025) | Generative equilibrium ensemble emulator | **>200 ms** MD data (Folding@home), static structures, experimental stabilities | Recovers **86%** of holo structures on 34 validated cryptic pockets, but only **56%** of apo conformations | Apo/holo balance and unbound conformation modeling remain imperfect (source: nihms-2147761.pdf) |

## Bio_V2 Implementation Notes
- **Runtime feasibility**: **PocketMiner** (GVP-GNN, seconds/protein) and PLM-based predictors (**ESM2-3B** / **ProtT5**) can run locally in Python/PyTorch for rapid cryptic-pocket triage on static PDB/AlphaFold structures; full MD/SWISH-X/MSMD pipelines require GPU-accelerated GROMACS/OpenMM simulation workflows (integrated with `Bio_V2` MD tab).
- **Scientific guardrails**: (1) Single-structure AI predictors (PocketMiner, PLM models) flag *which residues* are likely to open, not the open 3D cavity needed for docking—follow up with MD/MSMD/SWISH or BioEmu/AF3 ensemble generation before docking; (2) PLM models degrade sharply below **20% sequence identity** to CryptoBank; (3) Cryptic pocket opening alone does not prove druggability or allosteric coupling—prioritize deeper buried sites (**RSA < 0.3**) and confirm druggability (`fpocket`/[[pocket-druggability]]) and allosteric coupling (exposons/CARDS/mutagenesis) experimentally.

## Related pages
- [[cryptic-and-allosteric-pockets]]
- [[mixed-solvent-molecular-dynamics]]
- [[enhanced-sampling]]
- [[markov-state-models]]
- [[fpocket-and-mdpocket]]
- [[pocket-druggability]]
- [[allosteric-site-prediction]]
- [[binding-site-detection]]
