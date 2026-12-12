# SSAlign: Fast and Sensitive Protein Structure Search at Scale

**Summary**: SSAlign combines frozen SaProt structure-aware language-model embeddings, an Entropy Reduction Module (ERM) whitening transform, FAISS dense vector retrieval, a linear TM-score estimator (SS-score), and Numba-accelerated 3Di global alignment (SAligner) to achieve 103×–142× speedups over Foldseek on AFDB50 with higher remote-homolog and simple-fold sensitivity.
**Category**: Docking
**Sources**: SSAlign_fast_and_sensitive_protein_structure_searc.pdf
**Last updated**: 2026-12-11

---

## Pipeline Architecture

SSAlign (*Bioinformatics*, 2026, 42(10), btag789; Wang et al.) addresses proteome-scale structural retrieval across hundreds of millions of predicted structures (e.g., >214M in AFDB, >617M in ESM Atlas) where exhaustive TM-align takes over a month per query and Foldseek's 3Di $k$-mer prefilter can discard remote or low-complexity/simple-fold homologs (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf).

### Stage 1: Structure-Aware Encoding and Entropy Reduction Module (ERM)
- **SaProt encoder**: Structures are first discretized into Foldseek's 20-state 3Di alphabet, paired with amino-acid residues into structure-aware (SA) tokens, and encoded by the 650M-parameter **SaProt** PLM using its final (33rd) layer (1280 dimensions) (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf).
- **Entropy Reduction Module (ERM)**: Raw SaProt embeddings suffer from anisotropy (inter-dimensional correlation and unequal variance) that distorts cosine similarity (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf). ERM computes the mean $\mu$ and covariance $\Sigma$ incrementally in $O(d^2)$ memory, performs SVD ($\Sigma = U \Lambda U^T$), and applies whitening + dimensionality reduction via $W = (U \Lambda^{-1/2})[:, :k]$ to transform $\tilde{x}_i = (x_i - \mu)W$ into **512-dimensional** isotropic vectors (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf).
  - *Impact of ERM*: On Foldseek-overlap validation, ERM raises Top-1000/2000/4000 overlap from $53.32\% / 57.69\% / 62.17\%$ (raw 1280-d) to $85.36\% / 89.94\% / 92.41\%$ (ERM 1280-d) and $83.70\% / 89.36\% / 92.86\%$ (ERM 512-d), cutting memory by ~50% with no material accuracy loss (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf).

### Stage 2: FAISS Prefilter, SS-Score Predictor, and SAligner Refinement
- **Dense retrieval (`SSAlign-prefilter`)**: L2-normalized 512-d vectors are indexed in a **FAISS `IndexFlatIP`** exact inner-product (cosine similarity) index (default `--prefilter_target 2000`, `--prefilter_threshold 0.3`, `--max_target 1000`) (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf).
- **SS-score predictor**: Maps prefilter cosine similarity to an estimate of length-symmetric global structural similarity, $\text{avg\_TM-score} = \frac{1}{2}(\text{TM-score}_{\text{query}} + \text{TM-score}_{\text{target}})$, via a dataset-specific linear fit (for Swiss-Prot 512-d: $\text{SS-score} = 0.69 \times \text{Cosine Similarity} + 0.39$, Pearson $r = 0.69$ against $\text{avg\_TM-score}$) (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf).
- **SAligner (two-stage rescoring)**: Candidates below the confidence threshold are retrieved from an indexed 3Di sequence database and globally aligned using a **Numba-compiled** (`fastmath`, AOT `numba.pycc` option, linear memory, 64 parallel workers) **Needleman–Wunsch** dynamic-programming kernel with a 21-state 3Di substitution matrix (20 3Di states + unknown) and affine gap penalties (gap-open $-10$, gap-extend $-1$) (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf).

---

## Benchmark Performance

### AFDB50 Runtime (1,000 Queries vs. 53,665,860 Structures; 64 CPU Threads / 3× RTX A6000)
| Method / Stage | CPU Time (s) | GPU Time (s) | CPU Speedup | GPU Speedup |
| :--- | :---: | :---: | :---: | :---: |
| Foldseek (`easy-search`, 64 threads) | 325,081 (~90 h) | – | $1.0\times$ | – |
| SSAlign — Preload | 634 | 898 | – | – |
| SSAlign — Prefilter (FAISS) | 1,645 | 521 | – | – |
| SSAlign — SAligner (CPU only) | 871 | 871 | – | – |
| **SSAlign — Total** | **3,150** | **2,290** | **$103.2\times$** | **$141.9\times$** |

All timings above are from Table 2 (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf). Most of the speedup stems from the dense retrieval + two-stage pipeline rather than GPU hardware alone (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf).

### Structural Sensitivity and Alignment Quality
- **SCOPe40 (11,211 domains @ 40% seq. identity, all-vs-all)**: SSAlign increases AUC up to the first false positive by **+20.19%** at the family level ($0.213 \to 0.256$) and **+33.33%** at the superfamily level ($0.186 \to 0.248$) relative to Foldseek (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf).
- **AFDB50 quality (100 high-hit queries)**: Mean $\text{avg\_TM-score}$ across all 100 queries was **0.774** for SSAlign vs. **0.715** for Foldseek (~10% higher $\text{avg\_TM-score}$ and ~4.6% lower RMSD overall), outperforming Foldseek across every protein-length bin ($+0.030$ for $\le 100$ aa up to $+0.066$ for $401\text{--}700$ aa) (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf). Among unique hits, SSAlign-only matches had ~16.9% higher $\text{avg\_TM-score}$ and ~6.3% lower RMSD than Foldseek-only matches (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf).
- **Swiss-Prot (100 random queries)**: SSAlign returned more TM-align-supported pairs than Foldseek while maintaining high cumulative $\text{avg\_TM-score}$ and low RMSD close to the TM-align reference (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf).
- **GPCR membrane-protein example (human NPY2R, UniProt P49146, 381 aa)**: Top-4 SSAlign hits were NPY2R orthologs across diverse vertebrates with post hoc TM-align $\text{avg\_TM-score}$ of $0.806\text{--}0.918$ (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf).
- **Simple-fold & antimicrobial peptide (AMP) recovery**: Because Foldseek's 20-state nearest-neighbor 3Di alphabet collapses repetitive motifs into low-complexity strings discarded by $k$-mer prefiltering, Foldseek missed 13 repetitive simple-fold pairs in SCOPe40 and several $\alpha$-helical Swiss-Prot AMPs (P84381–P84387, e.g., XT-2/P84382) that SSAlign successfully retrieved (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf).

---

## Bio_V2 Implementation Notes

- **Runtime feasibility**: Open-source Python/Numba/FAISS codebase (`https://github.com/ISYSLAB-HUST/SSAlign`, Zenodo DOI `10.5281/zenodo.23432919`, prebuilt indices at `http://bioinfo.isyslab.info/ssalign/download/section/ssalign/`) (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf). Runs on CPU-only or multi-GPU servers, requiring Foldseek's 3Di encoder and frozen 650M-parameter SaProt for query encoding (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf). Ideal in Bio_V2 for rapid **structural homolog discovery**, template selection for homology modeling, and global off-target/fold-neighbor retrieval prior to local [[pocket-similarity]] comparison (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf).
- **Scientific guardrails**:
  - **Exact-index RAM bottleneck**: Exact float32 FAISS storage scales linearly as $4Nd$ bytes—for 53.67M AFDB50 entries at 512 dimensions, raw vectors alone require **~102.4 GiB RAM** (51.2 / 25.6 / 12.8 GiB at 256 / 128 / 64 dimensions), excluding metadata and OS overhead (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf). On workstation hardware, restrict indices to curated subsets (e.g., Swiss-Prot, human proteome, or druggable PDB/ChEMBL targets) or benchmark lower-dimensional ERM projections (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf).
  - **First-pass retrieval, not exact local alignment**: TM-align remains more precise for top-ranked geometric superpositions, and SSAlign's global SAligner/SS-score targets full-chain fold similarity rather than local binding-pocket similarity (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf). Always verify top structural hits with TM-align and dedicated [[pocket-similarity]] tools for multi-domain proteins, protein–protein complexes, or active-site-only off-target screening (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf).
  - **Linear SS-score calibration**: The SS-score linear coefficients are dataset-specific ($r = 0.69$ on Swiss-Prot) and should not be assumed calibrated across novel structural distributions without recalibration (source: SSAlign_fast_and_sensitive_protein_structure_searc.pdf).

## Related pages
- [[pocket-similarity]]
- [[binding-site-detection]]
- [[receptor-preparation]]
- [[structure-based-drug-design]]
- [[structure-based-generative-design-and-kinetics-ml]]
