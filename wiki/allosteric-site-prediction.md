# Allosteric Site Prediction

**Summary**: Allosteric site prediction identifies regulatory pockets distal to the orthosteric active site—a challenging task where general-purpose deep learning pocket finders collapse due to neutral energy-landscape frustration and training bias, making geometric enumeration (`fpocket`) paired with specialized ML rankers (`PASSer`), NMA perturbation (`AlloPred`), and MD/MSM dynamics essential.
**Category**: Pocket-Classification
**Sources**: ASD2023 towards the integrating landscapes of allosteric knowledgebase.pdf; 12859_2015_Article_771.pdf; fmolb-09-879251.pdf; gkad303.pdf; nihms-1855599.pdf; 12_Fantastic_Allosteric_Bindin.pdf; ct6c00427.pdf; nihms-2147761.pdf
**Last updated**: 2026-12-11

---

## Knowledgebases and benchmarks (`ASD2023`, `ASBench`, `CASBench`, `KinCoRe`)

- **ASD2023** (He et al., *NAR* 2024; `http://mdl.shsmu.edu.cn/ASD`): Curates **2,422 allosteric proteins** (+24.3% over ASD 2019; kinases 301, GPCRs 200, hydrolases 196, ion channels 194), **100,320 modulators** (38,459 activators, 48,245 inhibitors, 15,113 regulators), **3,102 protein–modulator complexes**, **50/748 Allosteric PPI** targets/modulators, **87/6,565 Hit-to-Lead** optimization series, and **456 dualsteric modulators**. Its **Human Allosteric Pocketome** ran `AlloSitePro` on 20,386 AlphaFold human proteins, identifying **66,589 potential allosteric sites** across **17,767 proteins** (>70% with **AlloSite score > 0.6**), contrasted with <10% of the human proteome having experimentally confirmed allosteric sites (source: ASD2023 towards the integrating landscapes of allosteric knowledgebase.pdf).
- **Standard ML benchmarks**: **ASBench Core-Diversity** (127–138 proteins), **CASBench** (1,049 cleaned external test proteins), **PASSerRank cleaned ASD** (207 proteins: resolution ≤ 3 Å, no missing site residues, ≤ 30% sequence identity, FPocket CoM < 10 Å to modulator), and **KinCoRe** (453 human kinases, 294 Type III proximal and 675 Type IV distal allosteric complexes) (source: gkad303.pdf; ct6c00427.pdf; 12859_2015_Article_771.pdf).

## Why general-purpose AI/DL pocket finders fail on allosteric sites

Two independent 2025–2026 studies converge on a fundamental **orthosteric-vs-allosteric predictability gap**:
1. **Empirical collapse of 3D deep learning (Vora & Yadav, ICLR 2025)**: Across 60 human proteins (58 orthosteric, 94 allosteric sites), general-purpose DL detectors collapse on allosteric pockets—**`PUResNetV2.0` drops from 0.845 to 0.223 recall** and **`VNEGNN` drops from 0.707 to 0.096 recall**—missing canonical distal pockets such as the ABL1 myristoyl site (`5MO4`). In contrast, pure geometric **`Fpocket` achieves 0.936 allosteric recall** (0.983 orthosteric) and **`P2Rank` achieves 0.659 allosteric recall** (1.000 orthosteric) (source: 12_Fantastic_Allosteric_Bindin.pdf).
2. **Biophysical origin — neutral energy-landscape frustration (Riedlová et al., JCTC 2026)**: Benchmarking a leakage-controlled (`LIGYSIS_SI30`) fine-tuned `ESM2-650M` PLM and `P2Rank v2.5` on 10,301 `KinCoRe` kinase complexes shows sharp precision collapse as distance from the ATP site increases: PLM AUPR falls from **0.629–0.749** (orthosteric Types I/I.5/II) to **0.363** (proximal Type III) and **0.077** (distal Type IV ALLO; AUROC 0.676, MCC ~0.14). Independent **`frustratometeR`** local frustration profiling explains why: orthosteric pockets occupy **minimally frustrated basins ($Z > 0.78$)** with strong coevolutionary/geometric signals, whereas allosteric pockets occupy **neutrally frustrated zones ($-1.0 \le Z \le 0.78$)** permitting conformational plasticity and mutational tolerance, rendering them statistically indistinguishable from non-functional neutral surface residues (source: ct6c00427.pdf).

## Specialized allosteric site predictors

| Method / Tool | Candidate Detector | Core Algorithm & Features | Benchmark Performance | Active-Site Required? |
|---|---|---|---|---|
| **PASSer Ensemble** (Tian et al., 2021/2023) | `FPocket` (19 descriptors) | **XGBoost + GCNN** (DGL atomic pocket graph); outputs probability | Precision 0.726, Recall **0.847**, **F1 0.782**, Top-1 60.7%, **Top-3 84.9%** (1–2 s) | No (source: gkad303.pdf) |
| **PASSer2.0 AutoML** (Xiao et al., 2022) | `FPocket` (19 descriptors) | **AutoGluon** (14-model stack, top-6 rank undersampling); outputs probability | Test **Precision 0.850**, Recall 0.616, F1 0.701, **Top-1 65.1%**, Top-3 82.7% (72% Top-3 on 50 novel ASBench); ~20 s | No (source: fmolb-09-879251.pdf; gkad303.pdf) |
| **PASSerRank** (Tian et al., 2023) | `FPocket` (19 descriptors) | **LightGBM LambdaMART** learning-to-rank (`scale_pos_weight`); outputs rank score | Top-1 59.5%, **Top-3 83.6%** (1–2 s, fastest) | No (source: gkad303.pdf) |
| **AlloPred** (Greener & Sternberg, 2015) | `FPocket v2.0` | **ProDy $C_\alpha$ ENM stiffening** ($k = 1.0 \to 1.5\text{ kcal/mol/\AA}^2, R_c = 15\text{ \AA}$) + **RBF-SVM** (7 features, $C=1, \gamma=10^{-4}$) | 40-protein ASBench test: **Top-1 57.5% (23/40; 59.0% avg. 20 splits)**, **Top-2 70.0% (28/40)** vs. AlloSite 52.5% & PARS 25.0% | **Yes** (CSA/UniProt) (source: 12859_2015_Article_771.pdf) |
| **Allosite / AllositePro** | `FPocket` | SVM (`Allosite`) or Logistic Regression + NMA perturbation (`AllositePro`) | `AllositePro` used for ASD2023 Human Allosteric Pocketome (threshold **> 0.6**) | `Allosite`: No; `AllositePro`: NMA (source: nihms-1855599.pdf; ASD2023 towards the integrating landscapes of allosteric knowledgebase.pdf) |
| **FPocket #1 Baseline** | `FPocket` | Predicts only the #1 FPocket-scored pocket as allosteric | 204-protein set: Precision 0.706, Recall 0.574, F1 0.633, Top-1 70.6% | No (source: fmolb-09-879251.pdf) |

## Beyond static pockets: dynamics, pathways, and cryptic allostery

Static ML classifiers trained on `FPocket` descriptors **cannot verify whether a pocket is dynamically coupled to the orthosteric site** and miss closed cryptic allosteric pockets (source: nihms-1855599.pdf; 12_Fantastic_Allosteric_Bindin.pdf):
- **Allosteric coupling & pathway inference**: **NMA perturbation** (`AlloPred`), **Exposons + CARDS + DiffNets** (which uncovered and validated the Ebola VP35 helix-5 cryptic allosteric pocket coupled to RNA-binding F239), **NRI** (GNN over MD trajectories), **REDAN** (relative-entropy pathways), **GLOW** (GaMD + CNN), and **allosteric communities** (source: nihms-1855599.pdf; nihms-2147761.pdf).
- **Reversed allosteric communication & cryptic discovery**: Perturbing the orthosteric site in MD + **Markov State Models (MSMs)**, **FAST**, **SWISH/SWISH-X**, **Mixed-Solvent MD**, or fast GVP-GNN triage (**PocketMiner**, ROC-AUC 0.87 in seconds) uncovers transient allosteric cavities (source: nihms-1855599.pdf; nihms-2147761.pdf).
- **Modulator chemistry prior**: Allosteric modulators are typically **more aromatic, rigid, and hydrophobic** than competitive orthosteric ligands, and often exhibit flat SAR / lower initial affinity requiring pocket "optimizability" assessment (ASD2023 Hit-to-Lead map) (source: nihms-1855599.pdf; ASD2023 towards the integrating landscapes of allosteric knowledgebase.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: `Bio_V2` can run a **two-stage offline allosteric pipeline** in seconds-to-minutes: (1) enumerate candidate cavities with `fpocket` (0.936 allosteric recall) + query cached `ASD2023` annotations; (2) rank cavities with a local `LightGBM LambdaMART` / `XGBoost` classifier trained on `PASSerRank`'s cleaned ASD pipeline (`scale_pos_weight`)—or call `https://passer.smu.edu/api`—and, whenever the active site is known (via [[active-site-classification-mcsa]]), add an offline `ProDy` $C_\alpha$-ENM stiffening (`AlloPred`) coupling score.
- **Scientific guardrails**: (1) **Never use general-purpose 3D DL pocket finders (`PUResNetV2.0`, `VNEGNN`) or low PLM scores to rule out allosteric sites**; (2) Always inspect **Top-3** predicted pockets (to guard against FPocket pocket-splitting artifacts) and distinguish experimentally validated ASD sites from computationally predicted Human Allosteric Pocketome sites (`AlloSite score > 0.6`); (3) Do not apply $C_\alpha$-ENM perturbation (`AlloPred`) to oligomeric cooperativity targets or IDPs—escalate high-priority allosteric hypotheses to MD/MSM/MSMD ([[cryptic-and-allosteric-pockets]], [[mixed-solvent-molecular-dynamics]]) to confirm signal transduction.

## Related pages
- [[asd2023-allosteric-database]]
- [[greener-2015-allopred]]
- [[xiao-2022-passer2]]
- [[tian-2023-passer-webserver]]
- [[ml-protein-allostery-review]]
- [[vora-2025-fantastic-allosteric-sites]]
- [[energy-landscape-plm-allostery]]
- [[cryptic-pockets-physics-ai-review]]
- [[cryptic-and-allosteric-pockets]]
- [[fpocket-and-mdpocket]]
- [[p2rank-pocket-detection]]
- [[active-site-classification-mcsa]]
