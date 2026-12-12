# Wiki Index

**Summary**: Table of contents for the Bio_V2 knowledge base covering protein–ligand docking, molecular dynamics, binding thermodynamics and kinetics, functional pocket classification, QSAR/ADMET, comprehensive toxicity, and off-target polypharmacology.
**Last updated**: 2026-12-11

---

## Start here

- [[protein-ligand-docking]] — Core definition of docking, the pose-versus-affinity problem, and the sampling/scoring pipeline.
- [[structure-based-drug-design]] — How docking fits into hit finding, lead optimization, and preclinical development.
- [[molecular-dynamics-simulation]] — What MD computes, how it is run, what it can answer, and where it fails.

## Docking

- [[molecular-docking-algorithms]] — Search strategies: incremental construction, conformer libraries, Monte Carlo, genetic algorithms, and flexible-receptor methods.
- [[autodock-vina]] — The Vina docking engine: scoring function, search algorithm, practical settings, and the 1.2.0 feature set.
- [[binding-site-detection]] — Finding and validating orthosteric, allosteric, and cryptic pockets; box definition and druggability.
- [[cryptic-and-allosteric-pockets]] — Pockets absent from static structures, the raltegravir story, and MD-based discovery.
- [[ligand-preparation-and-protonation]] — SMILES/SDF to docking-ready 3D structures: tautomers, protonation, charges, and PDBQT.
- [[receptor-preparation]] — Choosing, cleaning, protonating, and formatting a receptor; waters, metals, cofactors, and flexible side chains.
- [[docking-failure-modes]] — Physical, algorithmic, and chemical causes of failure in docking and virtual screening: pocket rigidity, MW bias, ligand strain, metal coordination, and false-positive artifacts.
- [[benchmark-drug-targets]] — Reference therapeutic case studies across CADD: HIV-1 protease/integrase, muscarinic M3 receptor, kinase families (c-Abl, Src, p38, CDK8, MAPK2), and COMT metalloenzyme coordination.

## Scoring and machine learning

- [[scoring-functions]] — Force-field, empirical, and knowledge-based scoring; what each can and cannot predict.
- [[machine-learning-scoring-functions]] — From RF-Score to graph neural networks; delta-ML, interaction features, and generalization limits.
- [[deep-learning-docking]] — Generative diffusion, regression, and co-folding docking models (DiffDock, AF3, Chai-1, Boltz-1), PoseBusters validity, dataset memorization, and cross-docking collapse.
- [[structure-based-generative-design-and-kinetics-ml]] — Next-generation AI SBDD cascade: proteome-scale structural search (SSAlign), perturbed flow matching (PFM/PFM-G), language-prior probabilistic rescoring (BioLM-Score), and MoE dissociation kinetics ML (MGCA).
- [[benchmarking-datasets]] — PDBbind, CASF, DUD-E, PoseBusters, DockGen, Astex Diverse, MUV, LIT-PCBA, CSAR, D3R, and CACHE.

## Virtual screening and design

- [[virtual-screening]] — The five-step structure-based VS workflow, ultra-large libraries, enrichment metrics, chemical artifacts (PAINS, aggregators), and multi-tier rescoring cascades.
- [[chemical-screening-artifacts]] — Promiscuous false-positive mechanisms (PAINS electrophiles, colloidal aggregation), detergent counter-screens (Triton X-100), and in silico/in vitro artifact remediation.

## Molecular dynamics and free energy

- [[force-fields]] — Bonded and non-bonded terms, AMBER/CHARMM/OPLS families, water models, polarization, and QM/MM.
- [[gromacs-protein-ligand-protocol]] — Complete step-by-step GROMACS simulation protocol: topology generation, CGenFF/ACPYPE ligand parameterization, position restraints, merged thermostat groups, CHARMM36 force-switch settings, and interaction energy decomposition.
- [[open-force-field-and-ligand-parameterization]] — Modern small-molecule parameterization: direct chemical perception (SMIRNOFF), OpenFF Sage 2.2.0, continuous neural network force fields (Garnet), and comparison with legacy atom-typing workflows (GAFF, CGenFF, OPLS).
- [[mixed-solvent-molecular-dynamics]] — Explicit cosolvent MD (MixMD, SILCS): organic probe sweeps (5% v/v), 3D Grid Free Energy (GFE) hotspot mapping, cryptic pocket induction, and integration into solvent-site-based docking.
- [[simulation-and-benchmark-best-practices]] — Consolidated LiveCoMS best-practice checklists for foundational MD simulation validation (integrators, thermostats, barostats, PBC) and Hahn et al. standards for constructing, preparing, and evaluating protein–ligand binding affinity benchmarks.
- [[hydrogen-mass-repartitioning]] — Biophysical protocol and numerical basis of HMR, transferring mass to hydrogens to enable stable 4.0 fs timesteps in MD without altering thermodynamic ensembles.
- [[enhanced-sampling]] — CV-based vs non-CV methods, Steered MD, ABMD, parallel tempering, scaled MD, τ-RAMD, metadynamics, GaMD, SuMD, and weighted ensemble.
- [[metadynamics]] — History-dependent repulsive bias deposition along collective variables, Well-Tempered convergence, and Infrequent Metadynamics (InMetaD) for drug unbinding kinetics.
- [[umbrella-sampling]] — Stratified equilibrium sampling along reaction coordinates using harmonic bias windows, WHAM/MBAR unbiasing, and standard-state volume corrections ($V_0 = 1661\text{ \AA}^3$).
- [[markov-state-models]] — Master-equation kinetic modeling from distributed MD ensembles: TICA dimensionality reduction, microstate clustering, Chapman–Kolmogorov validation, and transition path flux.
- [[binding-free-energy]] — The computational binding hierarchy from docking to endpoint continuum solvent and alchemical perturbation.
- [[mm-pbsa-and-mm-gbsa]] — Endpoint binding free energy methods: single- vs three-trajectory MD, PB vs GB continuum electrostatics, dielectric constant tuning, and virtual screening rescoring.
- [[alchemical-free-energy-methods]] — Thermodynamic cycles, FEP, TI, BAR, MBAR, soft-core potentials, charge decoupling, buried waters, active learning, and neural network potentials.
- [[water-and-solvation]] — The hydrophobic effect, bridging waters, desolvation barriers, and how docking and MD treat solvent.

## Thermodynamics and kinetics

- [[binding-thermodynamics]] — ΔG, ΔH, ΔS, enthalpy–entropy compensation, ITC, SPR, fluorescence polarization, and heat capacity.
- [[experimental-binding-assays]] — Principles, operational instrumentation, and deconvolution of thermodynamic and kinetic parameters via ITC and SPR, with methods to detect experimental artifacts.
- [[binding-kinetics]] — k_on, k_off, residence time, clinical paradigms (tiotropium vs ipratropium), and computational estimates from unbiased MD, InMetaD, LiGaMD, SuMD, and τ-RAMD.
- [[protein-ligand-interactions]] — Hydrogen bonds, ionic pairs, van der Waals contacts, hydrophobic burial, halogen bonds, and metal coordination.
- [[molecular-recognition-models]] — Lock-and-key, induced fit, conformational selection, and extended conformational selection.

## Pocket Classification

- [[fpocket-and-mdpocket]] — Open-source Voronoi alpha-sphere cavity detection (`fpocket`), trajectory pocket tracking (`mdpocket` on >=200 MD frames), descriptor scoring, and comparison with weighted Delaunay/discrete-flow geometry (`pyCAST`).
- [[p2rank-pocket-detection]] — Fast random-forest SAS-point ligandability prediction (`P2Rank`, 0.9 s/protein), COACH420/HOLO4K benchmarks, and why P2Rank + fpocket outperform 3D deep learning finders on allosteric recall.
- [[pocket-druggability]] — Separating ligandability from druggability: `PockDrug` consensus LDA and residue-count guardrails (<10 decoy, >=14 reliable), `PocketBagger` PU-learning with Isolation Forest AD, and <=30% sequence-cluster validation.
- [[active-site-classification-mcsa]] — Enzyme active-site annotation via M-CSA (catalytic residue conservation, His 7x propensity), ESM2-650M orthosteric prediction, and `frustratometeR` energy-landscape profiling (minimal vs. neutral frustration).
- [[allosteric-site-prediction]] — Allosteric site databases (`ASD2023`), elastic-network perturbation (`AlloPred`), `PASSer` Ensemble/AutoML/LambdaMART ranking, PLM + energy-landscape limits on distal Type IV sites, and cryptic-pocket triage (`PocketMiner`).
- [[pocket-similarity]] — Local subpocket comparison (size-normalized Tanimoto, asymmetric Tversky, ProSPECCTs D2/D7) for off-target and fragment repurposing, plus zero-shot PLM+CLM binding-site localization priors.

## QSAR & ADMET

- [[qsar-modeling-and-oecd-principles]] — Foundational 2D/3D QSAR methodology, molecular fingerprints (ECFP4/Morgan, RDKit2D), OECD 5 validation principles, Piir 4-part provenance reporting, and QSAR-based virtual screening guardrails.
- [[chemical-structure-curation-rdkit]] — Offline `chembl_structure_pipeline` (`Checker`, `Standardizer`, `GetParent`), salt/solvent stripping, tautomer/InChIKey deduplication prior to splitting, and neutral-parent vs. pH 7.4 docking protonation rules.
- [[applicability-domain-and-splitting]] — Dual-axis Applicability Domain (Morgan Tanimoto + robust physicochemical sparsity), Bemis–Murcko scaffold-split blind spots (87.0% median error inflation at structural frontiers), and paired scaffold/frontier/temporal validation.
- [[admet-prediction-platforms]] — Comparative architecture and offline replication of SwissADME (BOILED-Egg, ESOL, Lipinski/PAINS/Brenk), pkCSM (graph-based signatures), ADMETlab 3.0 (DMPNN-Des + evidential uncertainty), and ReMoD-Mol multimodal reliability.
- [[molecular-ml-benchmarks-tdc-moleculenet]] — MoleculeNet and Therapeutics Data Commons (TDC) ADMET/Tox benchmarks, imbalanced-task metrics (PRC-AUC/AUPRC vs. AUROC), and when `RDKit2D + Morgan` GBDT/RF outperforms GNNs.
- [[chembl-bioactivity-curation]] — ChEMBL v33+ relational curation: `confidence_score`, `pChEMBL` normalization, separating `ASSAY_TYPE` (`B`/`F`/`A`/`T`), `VARIANT_SEQUENCES`/`ACTION_TYPE` filtering, `DOCS.YEAR` temporal splits, and `FPSim2` search.

## Toxicity & Off-Target

- [[herg-cardiotoxicity]] — Imbalanced HTS-realistic hERG modeling (MBDS XGBoost + ISE-map AD triage), Tier-2 cryo-EM `7CN1` multi-pose docking (Tyr652/Phe656/Thr623/Ser624), and >=30x free-Cmax cardiac safety margins.
- [[dili-hepatotoxicity]] — Drug- and herb-induced liver injury (`DILIst`/`DILIrank`), Rule-of-Two (dose >=100 mg/day & logP >=3), animal-human concordance ceilings (~55%), and liver AOP MIE/KE sub-models (BSEP, Nrf2-ARE, mitochondrial toxicity).
- [[mutagenicity-ames-and-toxicophores]] — ICH M7 Ames mutagenicity consensus (guided-kNN + XGBoost + GCNN approaching the ~85% assay reproducibility ceiling), nitroaromatic/PAH structural alerts, AOP KE 185 mapping, and clastogenicity gaps.
- [[acute-toxicity-ld50-ghs-and-protox]] — Offline `LD50_Zhu` RF/XGBoost regression, WHO (<5 mg/kg) and 6-class GHS hazard categorization, and ProTox 3.0's 61-endpoint toxicity/MIE/CYP architecture.
- [[adverse-outcome-pathways-aop]] — The MIE → KE → KER → AO mechanistic toxicology hierarchy, Tox21 nuclear receptor and stress-response panels, and guardrails against equating MIE activation with in vivo apical toxicity.
- [[clinical-toxicity-clintox-and-sider]] — Why classical drug-likeness fails clinical safety (QED AUROC 0.581), target-biology integration in PrOCTOR (GTEx/ExAC/network centrality, AUROC 0.8263), ClinTox benchmarks, and SIDER 4 post-market ADR mining.
- [[off-target-prediction-sea-and-safety44]] — Bowes et al. Safety44 in vitro safety panel (24 GPCRs, 8 ion channels, 7 enzymes, 3 transporters, 2 NRs), offline multi-fingerprint SEA (Atom Pair/Topological/Morgan), SwissTargetPrediction 2D/3D similarity, and `maxTC < 0.33` unreliability flags.
- [[drug-drug-interaction-prediction]] — Tier-1 6-CYP/Safety44 metabolic and pharmacodynamic DDI alerts paired with `CSK-DDI` (BRICS + Molecular Graph + DRKG cross-attention) and inductive cold-start (S1/S2) generalization guardrails.

## Source summaries

- [[ma-2024-docking-strategies]] — Zou-group review of docking physics, sampling, scoring, programs, inverse VS, and the CELPP 80.4%/46.3% gap.
- [[huang-2010-scoring-functions]] — Foundational review of the three scoring-function families, consensus scoring, and evaluation criteria.
- [[yang-2022-ml-docking]] — Review of ML scoring functions, datasets, the VS workflow, and the ΔLin_F9 XGB LIT-PCBA benchmark.
- [[durrant-2011-md-drug-discovery]] — MD for cryptic sites, the relaxed complex scheme, and alchemical free energy; the raltegravir case.
- [[hollingsworth-2018-md-for-all]] — Accessible review of MD practice: time steps, force fields, software, applications, and limitations.
- [[du-2016-protein-ligand-interactions]] — Thermodynamics, kinetics, recognition models, ITC/SPR/FP, and the HIV protease inhibitor examples.
- [[decherchi-2020-binding-thermodynamics-kinetics]] — Comprehensive review of enhanced sampling, free-energy methods, kinetics, and practical guidelines.
- [[vina-docs-basic-docking]] — The Vina 1.2.0 manual and tutorials: 1IEP basic docking, flexible receptor, multiple ligands, zinc, water, macrocycles, and Python.
- [[biochemistry-free-for-all]] — OER biochemistry textbook; front matter and scope only, with detailed chapters not yet ingested.
- [[gimeno-2019-virtual-screening-pitfalls]] — Critical review of virtual screening methodologies, benchmark decoy biases, PAINS, colloidal aggregation, and orthogonal assay validation.
- [[salmaso-2018-bridging-docking-md]] — Review bridging molecular docking to MD: molecular recognition models, ensemble docking, enhanced sampling, and Supervised MD (SuMD).
- [[xu-2022-docking-failures-analysis]] — DOCK 3.7 vs AutoDock Vina benchmark on DUD-E: 23x speed difference, Vina's empirical MW bias, 311 irregular torsions, and COMT metalloenzyme collapse.
- [[genheden-2015-mm-pbsa-gbsa]] — Authoritative review of MM/PBSA and MM/GBSA: 1-trajectory vs 3-trajectory, internal dielectric calibration, non-polar terms, and the benefit of omitting normal mode entropy.
- [[poli-2020-mm-pbsa-virtual-screening]] — Application of MM-PBSA in virtual screening: energy minimization vs MD protocols, 1% Enrichment Factor improvements, and dielectric calibration.
- [[bernardi-2015-enhanced-sampling-md]] — Schulten group review of enhanced sampling in biological MD: Replica Exchange (REMD), Metadynamics, and Generalized Simulated Annealing (GSA).
- [[lazim-2020-md-enhanced-sampling-advances]] — Classification of enhanced sampling into CV-based and non-CV-based (GaMD), Hydrogen Mass Repartitioning (4 fs timestep), and GPCR/kinase applications.
- [[york-2023-modern-alchemical-free-energy]] — Detailed physical explanation of alchemical free energy: TI, FEP, BAR, MBAR, soft-core potentials, staged electrostatics, and error diagnostics.
- [[muegge-2023-alchemical-free-energy-advances]] — Industry perspective on alchemical free energy: RBFE vs ABFE, fragment elaboration, 30–50% identity homology models, buried waters with GCMC, and covalent inhibitors.
- [[van-pinxteren-2025-ml-fep-workflows]] — Review of machine learning integration into FEP: active learning with up to 20-fold screening speedups, AIM-Net2 ML potentials, and DL holo structures.
- [[morehead-2026-evaluating-dl-docking]] — Nature Machine Intelligence evaluation of deep learning docking (DiffDock, Boltz-1, Chai-1, AF3) vs P2Rank-Vina on PoseBusters PB-valid compliance and clash rates.
- [[li-2025-decoding-dl-docking-limits]] — Chemical Science benchmark uncovering 0% physical validity in KarmaDock, ligand memorization on DockGen, cross-docking collapse, and virtual screening failure.
- [[ahmad-2022-enhanced-sampling-binding-kinetics]] — Review of enhanced-sampling MD for unbinding kinetics ($k_{\text{off}}$) and residence time: InMetaD, OPES-flooding, $\tau$-RAMD, LiGaMD, and Markov State Models.
- [[adediwura-2024-free-energy-kinetics-drug-discovery]] — Review from the Miao lab unifying alchemical free energy, MM-PBSA/GBSA, LiGaMD kinetics, and clinical residence time paradigms (tiotropium vs ipratropium).
- [[lemkul-gromacs-protein-ligand-tutorial]] — Justin Lemkul's authoritative tutorial detailing the complete simulation workflow for a protein–ligand complex (T4 lysozyme + JZ4) in GROMACS using CHARMM36 and CGenFF.
- [[lemkul-2018-gromacs-tutorials]] — Lemkul's peer-reviewed LiveCoMS article presenting a suite of seven standardized GROMACS tutorials spanning aqueous proteins, membranes, umbrella sampling, biphasic systems, ligands, and alchemical free energy.
- [[braun-2019-foundations-molecular-simulation]] — LiveCoMS foundational best practices guide for molecular simulations: checklist, statistical mechanical ensembles, thermostat/barostat audit, and PBC artifacts.
- [[hahn-2022-binding-affinity-benchmarks]] — LiveCoMS best practices guide for constructing, preparing, and evaluating protein–ligand binding affinity benchmarks (PLBenchmarks and arsenic).
- [[wang-2024-open-force-field-initiative]] — Status report on the Open Force Field Initiative: SMIRNOFF direct chemical perception, ForceBalance optimization, and the evolution of open-source biomolecular force fields from Parsley to Sage 2.2.0.
- [[blanco-gonzalez-2024-garnet-force-field]] — MRC LMB research presenting Garnet: an end-to-end graph neural network parameterizing classical force fields from scratch for proteins and small molecules using double exponential nonbonded potentials.
- [[poziemski-2026-md-time-series-descriptors]] — Large-scale benchmark across 2,752 complexes evaluating machine learning models on MD time-series descriptors, demonstrating superior target and scaffold out-of-distribution generalizability.
- [[biolm-score-probabilistic-potentials]] — BioLM-Score: frozen ESM-C + Chemformer + GatedGCN-MDN residue–atom distance likelihoods improving DEKOIS 2.0 screening (`EF1%` 15.73/17.09) with strict 5 Å unnormalized cutoff rules.
- [[multigranularity-moe-dissociation-kinetics]] — MGCA: 4-window ESM2 + 4-radius Morgan + gated MoE + protein-anchored residuals cutting cold-start `pK_off` MSE by 42.5% (Zhao) / 12.1% (KinetX) at 28–189x faster training.
- [[pfm-perturbed-flow-matching-sbdd]] — PFM / PFM-G: simulation-free perturbed flow matching for 3D pocket-conditioned ligand generation (-7.12/-8.70 avg. Vina Score, 21.3x speedup over IPDiff) with SA and clash guardrails.
- [[ssalign-protein-structure-search]] — SSAlign: frozen SaProt + ERM 512-d whitening + FAISS + Numba 3Di SAligner achieving 103–142x speedup over Foldseek on 53.7M AFDB50 with +20–33% SCOPe40 AUC gains.

### Pocket Classification sources

- [[leguilloux-2009-fpocket]] — Le Guilloux et al. (2009): `fpocket`/`tpocket`/`dpocket` Voronoi alpha-sphere pocket detection (3.0–6.0 Å) and 5-descriptor PLS ligandability scoring.
- [[schmidtke-2010-fpocket-mdpocket]] — Schmidtke et al. (2010): `mdpocket`/`hpocket` 1 Å grid tracking of transient and conserved pockets across MD ensembles (>=200 frames).
- [[ribeiro-2018-mcsa]] — Ribeiro et al. (2018): Mechanism and Catalytic Site Atlas (M-CSA) enzyme mechanism and catalytic residue database (~40% HMMER conservation caveat, His 7x propensity).
- [[asd2023-allosteric-database]] — He et al. (NAR 2024): ASD2023 knowledgebase (2,422 allosteric proteins, 100,320 modulators, 3,102 experimental complexes, 66,589 Human Allosteric Pocketome sites).
- [[krivak-2018-p2rank]] — Krivák & Hoksza (2018): `P2Rank` 200-tree random forest on 35 SAS-point features achieving 72.0% COACH420 / 68.6% HOLO4K Top-n success at 0.9 s/protein.
- [[pycast-cavity-detection]] — `pyCAST` (`pycasta`): open-source Python weighted Delaunay + discrete flow + persistent homology reimplementation of CAST cavity detection.
- [[hussein-2015-pockdrug]] — Hussein et al. (NAR 2015): `PockDrug-Server` 7-model consensus LDA druggability predictor (cutoff P > 0.5) with residue-count guardrails (<10 decoy, >=14 reliable).
- [[pocketbagger-2026-druggability]] — `PocketBagger` (2026, main + supplementary): PU-learning `BalancedBaggingClassifier` + Isolation Forest AD across 5.71M SURFNET pockets and <=30% MMseqs2 clusters.
- [[active-sites-in-silico-review-2022]] — 2022 review of in silico active-site prediction methods spanning geometry, energy, evolutionary conservation, and machine learning.
- [[pocket-similarity-review-2022]] — 2022 review of protein pocket similarity algorithms, size-normalized Tanimoto / asymmetric Tversky metrics, and ProSPECCTs benchmarks.
- [[zero-shot-binding-site-prediction]] — Zero-shot protein–ligand binding-site localization combining protein and chemical language models (Stage 3 pooled F1 0.3109) as a 3D cavity disambiguation prior.
- [[greener-2015-allopred]] — Greener & Sternberg (2015): `AlloPred` combining `fpocket` + ProDy C-alpha ENM active-site stiffening + RBF-SVM (57.5% Top-1 / 70.0% Top-2 on ASBench).
- [[xiao-2022-passer2]] — Xiao et al. (2022): `PASSer2.0` AutoGluon automated ML allosteric pocket predictor (Precision 0.850, Top-1 65.1%, Top-3 82.7%).
- [[tian-2023-passer-webserver]] — Tian et al. (NAR 2023): unified `PASSer` server hosting Ensemble (XGBoost+GCNN, F1 0.782), AutoML, and LambdaMART Learning-to-Rank (Top-3 83.6%).
- [[ml-protein-allostery-review]] — Xiao, Verkhivker & Tao (TiBS 2023): ML across allosteric communication networks, site predictors, reversed allostery, and modulator physicochemical traits.
- [[vora-2025-fantastic-allosteric-sites]] — Vora & Yadav (ICLR 2025 workshop): 60-protein benchmark showing `fpocket` (0.936) and `P2Rank` (0.659) vastly outperform 3D DL models (0.096–0.223) on allosteric recall.
- [[energy-landscape-plm-allostery]] — Combining `ESM2-650M` and `frustratometeR` energy-landscape profiling to contrast minimally frustrated orthosteric sites (Z > 0.78) with neutrally frustrated distal allosteric sites.
- [[cryptic-pockets-physics-ai-review]] — Review integrating physics-based MD/MSM/SWISH-X/MSMD with AI (`PocketMiner`, ROC-AUC 0.87) for cryptic-pocket discovery and druggability validation.

### QSAR & ADMET sources

- [[bento-2020-chembl-structure-curation]] — Bento et al. (2020): open-source `chembl_structure_pipeline` (`Checker`, `Standardizer`, `GetParent` with 163 salts/9 solvents) for reproducible RDKit curation.
- [[zdrazil-2024-chembl-2023]] — Zdrazil et al. (NAR 2024): ChEMBL 2023 (v33) relational schema, `ASSAY_TYPE`/`VARIANT_SEQUENCES`/`ACTION_TYPE`, `pChEMBL`, `FPSim2`, and temporal release provenance.
- [[cherkasov-2014-qsar-modeling]] — Cherkasov, Muratov, Tropsha et al. (2014): 72-page authoritative QSAR modeling guide covering descriptors, external validation, Y-randomization, and Applicability Domain.
- [[oecd-qsar-reporting-best-practices]] — Piir et al. (EHP 2018): OECD 5 QSAR principles and 4-part reproducible QSAR model reporting and provenance checklist.
- [[neves-2018-qsar-virtual-screening]] — Neves et al. (2018): QSAR-based virtual screening workflows, consensus modeling, applicability domain filtering, and experimental hit-rate benchmarks.
- [[molecular-modeling-qsar-docking-ml]] — Integrated review of QSAR, molecular docking, and machine learning pipelines in early-stage drug discovery.
- [[wu-2018-moleculenet]] — Wu et al. (2018): MoleculeNet benchmark suite across quantum, physical chemistry, biophysics, and physiology tasks with scaffold/random/time splits.
- [[huang-2021-therapeutics-data-commons]] — Huang et al. (2021): Therapeutics Data Commons (TDC) 66-dataset ecosystem, ADMET Benchmark Group, and standardized scaffold/cold-start splitters.
- [[scaffold-splits-admet-failures-2026]] — 2026 study showing Bemis–Murcko scaffold splits mask 87.0% median error inflation and ranking inversions at sparse physicochemical frontiers (ECFP vs. physchem $\rho = 0.198$).
- [[daina-2017-swissadme]] — Daina et al. (2017): SwissADME physicochemical, lipophilicity, ESOL solubility, BOILED-Egg GI/BBB, Lipinski/PAINS/Brenk, and CYP models.
- [[pires-2015-pkcsm]] — Pires et al. (2015): pkCSM distance-based graph signatures predicting 30 ADMET endpoints across absorption, distribution, metabolism, excretion, and toxicity.
- [[admetlab-3-2024]] — Fu et al. (NAR 2024): ADMETlab 3.0 multi-task `DMPNN-Des` platform covering 119 ADMET endpoints with evidential uncertainty estimation.
- [[remod-mol-reliability-multimodal]] — ReMoD-Mol: reliability-aware multimodal molecular learning fusing 2D graphs, 3D geometry, and descriptors with calibrated uncertainty.
- [[ugurlu-2025-phd-ml-drug-discovery]] — Ugurlu (2025 PhD thesis, partial ingestion): ML/DL methodology highlights for QSAR, ADMET, and target-activity modeling.
- [[medicinal-chemistry-textbook]] — Medicinal Chemistry textbook (partial ingestion): scope and TOC for SAR, ADME, and drug-likeness foundations.

### Toxicity & Off-Target sources

- [[vittorio-herg-ensemble-profiling]] — Vittorio et al.: structure- and ligand-based ensemble classification for hERG liability profiling using cryo-EM `7CN1` multi-pose docking and QSAR.
- [[falcon-cano-herg-xgboost]] — Falcón-Cano et al.: imbalanced HTS-realistic hERG XGBoost (`MBDS`) with isometric stratified ensemble mapping (ISE-map raising ET I MCC 0.41 → 0.72).
- [[banerjee-2024-protox-3]] — Banerjee et al. (NAR 2024): ProTox 3.0 predicting 61 toxicity endpoints including acute oral LD50/GHS, 14 MIEs, 12 Tox21 AOPs, 6 CYPs, and 15 Novartis targets.
- [[gayvert-2016-clintox-proctor]] — Gayvert et al. (2016): PrOCTOR (AUROC 0.8263) and ClinTox showing target GTEx tissue expression, ExAC LoF, and network centrality outperform QED (0.581) for clinical toxicity.
- [[aop-21st-century-toxicology]] — Adverse Outcome Pathway (AOP) framework linking Molecular Initiating Events (MIE) through Key Events (KE/KER) to apical Adverse Outcomes (AO).
- [[dili-hili-in-silico-nams-review]] — Review of in silico New Approach Methodologies (NAMs) for DILI/HILI, `DILIst`/`DILIrank`, Rule-of-Two, and liver AOP sub-models (BSEP, Nrf2-ARE, mitochondria).
- [[mutagenicity-qsar-dl-read-across]] — Enalos QSAR/DL/read-across consensus for Ames mutagenicity (guided-kNN + XGBoost + GCNN: 82.6% ACC, MCC 0.648) plus nitroaromatic/PAH structural alerts.
- [[ai-drug-toxicity-prediction-2025]] — 2025 review of AI-driven drug toxicity prediction across organ, genetic, acute, and clinical endpoints, highlighting class imbalance and AD limits.
- [[lee-2025-ai-toxicity-prediction]] — Lee et al. (2025): advances in AI-based toxicity prediction spanning GNNs, multimodal fusion, interpretability, and regulatory NAM adoption.
- [[csk-ddi-knowledge-graph]] — `CSK-DDI`: BRICS + Molecular Graph + DRKG cross-attention achieving 0.9114 (Deng) / 0.9716 (Ryu) ACC while documenting inductive cold-start ceilings (S1/S2).
- [[bowes-2012-safety44-profiling]] — Bowes et al. (Nat. Rev. Drug Discov. 2012): industry-standard Safety44 in vitro pharmacological profiling panel (24 GPCRs, 8 ion channels, 7 enzymes, 3 transporters, 2 NRs).
- [[kuhn-2016-sider-database]] — Kuhn et al. (NAR 2016): SIDER 4 database of 1,430 marketed drugs and 5,880 MedDRA side effects mined from package inserts (1.2% indication FP rate).
- [[daina-2019-swisstargetprediction]] — Daina et al. (NAR 2019): SwissTargetPrediction dual 2D (FP2 Tanimoto) + 3D (Electroshape Manhattan) off-target ligand-similarity engine.
- [[wang-2016-improving-sea-target-prediction]] — Wang et al. (2016): improving Similarity Ensemble Approach (SEA) via multi-fingerprint voting (Atom Pair ~ Topological > Morgan; 71–90.6% precision).
- [[target-prediction-similarity-ml-2020]] — 2020 benchmark comparing similarity-based (`maxTC`) and ML target prediction, showing Morgan2 `maxTC` beats per-target RF with 2.4x coverage and flagging `maxTC < 0.33`.

## Reading paths

**Beginner: Foundations of Docking and Screening**: [[protein-ligand-docking]] → [[molecular-docking-algorithms]] → [[scoring-functions]] → [[autodock-vina]] → [[vina-docs-basic-docking]] → [[gimeno-2019-virtual-screening-pitfalls]]

**Intermediate: Practical Workflows, Failures & Rescoring**: [[virtual-screening]] → [[chemical-screening-artifacts]] → [[docking-failure-modes]] → [[benchmark-drug-targets]] → [[xu-2022-docking-failures-analysis]] → [[salmaso-2018-bridging-docking-md]] → [[mm-pbsa-and-mm-gbsa]] → [[genheden-2015-mm-pbsa-gbsa]] → [[poli-2020-mm-pbsa-virtual-screening]]

**Advanced: Rigorous Free Energy, Kinetics & Deep Learning**: [[alchemical-free-energy-methods]] → [[york-2023-modern-alchemical-free-energy]] → [[muegge-2023-alchemical-free-energy-advances]] → [[van-pinxteren-2025-ml-fep-workflows]] → [[simulation-and-benchmark-best-practices]] → [[hahn-2022-binding-affinity-benchmarks]] → [[deep-learning-docking]] → [[morehead-2026-evaluating-dl-docking]] → [[li-2025-decoding-dl-docking-limits]] → [[structure-based-generative-design-and-kinetics-ml]] → [[binding-kinetics]] → [[experimental-binding-assays]] → [[markov-state-models]] → [[metadynamics]] → [[ahmad-2022-enhanced-sampling-binding-kinetics]] → [[adediwura-2024-free-energy-kinetics-drug-discovery]]

**MD and Enhanced Sampling Specialist**: [[molecular-dynamics-simulation]] → [[force-fields]] → [[open-force-field-and-ligand-parameterization]] → [[wang-2024-open-force-field-initiative]] → [[blanco-gonzalez-2024-garnet-force-field]] → [[gromacs-protein-ligand-protocol]] → [[lemkul-gromacs-protein-ligand-tutorial]] → [[lemkul-2018-gromacs-tutorials]] → [[simulation-and-benchmark-best-practices]] → [[braun-2019-foundations-molecular-simulation]] → [[mixed-solvent-molecular-dynamics]] → [[hydrogen-mass-repartitioning]] → [[enhanced-sampling]] → [[umbrella-sampling]] → [[metadynamics]] → [[bernardi-2015-enhanced-sampling-md]] → [[lazim-2020-md-enhanced-sampling-advances]] → [[binding-free-energy]]

**Tab 4: Functional Pocket, QSAR & Comprehensive Safety**: [[binding-site-detection]] → [[fpocket-and-mdpocket]] → [[p2rank-pocket-detection]] → [[pocket-druggability]] → [[active-site-classification-mcsa]] → [[allosteric-site-prediction]] → [[pocket-similarity]] → [[chemical-structure-curation-rdkit]] → [[chembl-bioactivity-curation]] → [[qsar-modeling-and-oecd-principles]] → [[applicability-domain-and-splitting]] → [[molecular-ml-benchmarks-tdc-moleculenet]] → [[admet-prediction-platforms]] → [[herg-cardiotoxicity]] → [[dili-hepatotoxicity]] → [[mutagenicity-ames-and-toxicophores]] → [[acute-toxicity-ld50-ghs-and-protox]] → [[adverse-outcome-pathways-aop]] → [[clinical-toxicity-clintox-and-sider]] → [[off-target-prediction-sea-and-safety44]] → [[drug-drug-interaction-prediction]]
