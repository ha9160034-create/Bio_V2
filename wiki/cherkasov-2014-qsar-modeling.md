# Cherkasov et al. (2014) — QSAR Modeling: Where Have You Been? Where Are You Going To?

**Summary**: Landmark 72-page *Journal of Medicinal Chemistry* perspective by 20 QSAR leaders reviewing 50+ years of QSAR evolution (Hansch–Fujita $\log P/\sigma/\pi$, CoMFA/Topomer 3D-QSAR, 2D topological/fragment descriptors), Dearden's 21 pitfalls, Fourches' mandatory data curation workflow, activity cliffs and dataset modelability (`MODI`), OECD 5 principles, universal fragment-based model interpretation, multi-task learning, and prospective experimental validation.
**Category**: QSAR-ADMET
**Sources**: nihms553656.pdf
**Last updated**: 2026-12-11

---

## Evolution and Molecular Descriptors (1D to 3D)

- **Foundations**: Modern QSAR began with Hansch & Fujita (1962–1964) combining Hammett electronic constants ($\sigma$) and octanol–water hydrophobicity ($\pi/\log P$), followed by Craig plots, Topliss schemes, CLOGP fragment additivity, Kubinyi's bilinear $\log P$ model, Klopman's 2D fragment CASE/MultiCASE, and Cramer's 3D-QSAR **CoMFA** (steric + electrostatic fields via PLS) and **CoMSIA** (adding H-bond and hydrophobic fields) (source: nihms553656.pdf).
- **2D descriptors**: Topological graph invariants (topostructural vs. topochemical), Moreau–Broto autocorrelations, MACCS keys, circular fingerprints, and fragment descriptors (MNA, ISIDA, Simplex/SiRMS) are roto-translation invariant and require no 3D conformational optimization (source: nihms553656.pdf).
- **3D-QSAR alignment bottleneck**: CoMFA/CoMSIA remain sensitive to subjective ligand alignment and are largely restricted to local congeneric series; **Topomer CoMFA** automates alignment by maximizing steric overlap of identical moieties, achieving a prospective standard error of $\sim 0.6\text{ pIC}_{50}$ units (~4-fold potency error) across 144 synthesized compounds in 4 discovery organizations (source: nihms553656.pdf).

## Dearden's 21 Pitfalls in QSAR Modeling

Cherkasov et al. (2014) highlight 21 recurring modeling errors (after Dearden et al., 2009) that undermine published QSARs (source: nihms553656.pdf):

1. **Data heterogeneity** (mixing species, assay protocols, or pH-dependent solubility states);
2. **Inappropriate endpoint units** (using mass units like $\text{mg/kg}$ instead of molar units like $\text{mol/kg}$);
3. **Confounded / collinear descriptors** (scrutinize pairwise $r^2 > 0.8$);
4. **Non-interpretable descriptors**;
5. **Errors in descriptor values** (e.g., 7 measured $\log P$ values for 4-nitrophenol span 0.76–2.08);
6. **Poor transferability / lateral validation** (undocumented descriptor versions);
7. **Inadequate or undefined Applicability Domain (AD)**;
8. **Unacknowledged omission of outliers** (outliers may only be removed with an independent mechanistic/experimental justification);
9. **Inadequate / erroneous structures** (public/private databases exhibit 0.1%–3.4% structural error rates; WOMBAT up to 8%; ~2 annotation errors per medicinal chemistry paper);
10. **Replication of chemicals across train and test sets** (often accidentally caused by indiscriminate desalting without deduplication);
11. **Narrow endpoint dynamic range** (rule of thumb: at least **$\ge 1.0\text{ log unit}$**, exceeding the ~0.5–0.6 log-unit experimental error floor);
12. **Overfitting / violating the Topliss–Costello rule** (keep training-set-to-descriptor ratio $\ge 5:1$ for linear regression);
13. **Excessive descriptors** (violating Occam's Razor);
14. **Inadequate statistics** (omitting $R^2_{\text{adj}}$, $Q^2$, $s$, Fisher $F$, or $p < 0.05$ checks);
15. **Incorrect calculations**;
16. **Lack of descriptor auto-scaling**;
17. **Misuse of statistics** (e.g., claiming prediction error of 0.08 log units for aqueous solubility when experimental error is ~0.6 log units);
18. **Ignoring residual distributions** (systematic bias vs. random noise);
19. **Inadequate train/test set selection** (clustered or overly similar test sets);
20. **Inadequate external validation** (lack of repeated external validation or Sheridan's **time-split**);
21. **Lack of mechanistic interpretation**.

## Mandatory Chemical & Biological Data Curation (Fourches Protocol)

Because erroneous structures and duplicates fatally degrade QSAR models, the authors propose adding a **6th regulatory principle**: mandatory curation of both chemical structures and biological labels (source: nihms553656.pdf):
- Remove inorganics, organometallics, counterions, and mixtures (retain largest organic fragment only when smaller moieties are inert counterions/solvents; delete stereoisomeric/equal-MW mixtures unless active isomer is known);
- Detect valence violations, aromatize rings, normalize functional groups (nitro, carboxyl, sulfonyl, quaternary ammonium, tautomers);
- **Deduplicate** after standardization: drop exact duplicates with identical activity; if activities differ, discard erroneous entries, discard salt-derived duplicates in favor of the parent, or aggregate/average true replicates;
- Perform **final manual inspection** (cross-checking IUPAC names vs. 2D structures) and compute descriptors from curated 2D/3D structures rather than raw SMILES (source: nihms553656.pdf).

## Validation, Activity Cliffs, Interpretability, and OECD Principles

- **OECD 5 Principles (2004, from 2002 Setúbal Principles)** for regulatory QSAR (REACH, TSCA, Health Canada, FDA): (1) defined endpoint, (2) unambiguous algorithm, (3) defined applicability domain, (4) appropriate measures of goodness-of-fit, robustness, and predictivity, and (5) mechanistic interpretation, if possible (documented via **QMRF** in the JRC database and OECD **QSAR Toolbox**) (source: nihms553656.pdf).
- **Best-practice workflow (Tropsha)**: Rigorous $n$-fold external cross-validation (or prospective time-split), **$Y$-scrambling (randomization)** to rule out chance correlations, **consensus modeling** (which improves both accuracy and AD coverage over single models), and **external validation of the AD itself** (proving test error is lower inside the AD than outside) (source: nihms553656.pdf).
- **Activity cliffs & Dataset Modelability (`MODI`)**: Structurally similar compounds with sharply different activities (quantified by SALI/ISAC) can render a dataset unmodelable; Golbraikh et al.'s **MODelability Index (MODI)** estimates *a priori* whether an externally predictive QSAR can be built for a binary dataset (source: nihms553656.pdf).
- **Universal model-independent interpretation (Polishchuk et al.)**: Quantify any fragment's contribution $P'(B) = P_{\text{QSAR}}(AB) - P_{\text{QSAR}}(A)$ by virtual fragment deletion—enabling chemical interpretation of *any* black-box ML model without sacrificing external predictive accuracy (source: nihms553656.pdf).
- **Multi-task learning (MTL) vs. Feature Net (FN) vs. Multi-target (PCM)**: MTL shares internal representations across correlated endpoints; FN feeds predictions of auxiliary models (e.g., $\log P$, $\text{p}K_a$) as descriptors; both rescued small datasets (27–38 compounds) where single-task learning failed (9/11 vs. 4/11 successful tissue–air $\log K$ models) (source: nihms553656.pdf).
- **Toxicity ("QSAR21" / MoA-QSAR) & Metabolism**: Complex in vivo toxicity benefits from linking `genotype <-> chemotype <-> phenotype` using qHTS (Tox21/ToxCast) biological descriptors and Mode-of-Action chemotypes combined with Bayesian/Dempster–Shafer decision theory; metabolism models must separately address **enzyme selectivity, chemoselectivity, and regioselectivity** (~58% of 1st-generation drug metabolites are CYP-mediated, dropping to 32% in 2nd and 21% in 3rd generation) (source: nihms553656.pdf).
- **Prospective experimental validation**: Highlights confirmed QSAR/SEA hits including Keiser et al. (23/30 novel off-targets confirmed, 5 $<100\text{ nM}$), Lounkine et al. (151/694 side-effect targets confirmed $<30\text{ }\mu\text{M}$, 48 sub-$\mu$M), Besnard et al. (75% of >800 designed GPCR polypharmacology predictions confirmed), Hajjo et al. (9/10 5-HT2B valvulopathy actives confirmed), Zhang et al. (25/176 antimalarials + 41/41 negative controls confirmed), and Cherkasov AMP QSAR (49/50 top-quartile virtual peptides beat Bac2a control) (source: nihms553656.pdf).
- **Emerging domains**: Atom-based QSAR for antimicrobial peptides, non-additive Simplex/ISIDA descriptors for mixtures (requiring rigorous **"compounds-out"** external validation rather than "points-out"), and **QNAR** for manufactured nanoparticles (source: nihms553656.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: The full Tropsha/Fourches QSAR pipeline (RDKit curation, deduplication, molar unit conversion, MODI check, $Y$-scrambling, $n$-fold external CV / time-split, consensus RF/XGBoost/SVM, Polishchuk fragment attribution, and AD validation) runs 100% offline in Python (source: nihms553656.pdf).
- **Scientific guardrails**:
  - **Enforce molar units and dynamic range ($\ge 1.0\text{ log unit}$)** before training any continuous QSAR/ADMET model, and flag any reported model RMSE below the ~0.5–0.6 log-unit experimental noise floor as overfit (source: nihms553656.pdf).
  - **Validate the Applicability Domain externally**: Verify that `Bio_V2`'s AD metric actually separates lower-error in-domain predictions from higher-error out-of-domain predictions on held-out test sets (source: nihms553656.pdf).
  - **Prioritize external predictivity over linear simplicity**, then apply model-independent attribution (e.g., Polishchuk fragment deletion or SHAP) to satisfy OECD Principle 5 (source: nihms553656.pdf).

## Related pages
- [[qsar-modeling-and-oecd-principles]]
- [[chemical-structure-curation-rdkit]]
- [[applicability-domain-and-splitting]]
- [[oecd-qsar-reporting-best-practices]]
- [[neves-2018-qsar-virtual-screening]]
