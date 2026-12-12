# Fpocket and MDpocket

**Summary**: Fpocket is an open-source C platform using Voronoi tessellation and alpha-sphere clustering for sub-second static pocket detection, while MDpocket and hpocket extend it via 1 Å 3D grid tracking to detect persistent, transient, and cryptic pockets across MD trajectories and homologous families.
**Category**: Pocket-Classification
**Sources**: Fpocket An open source platform for ligand pocket detection.pdf; fpocket online tools for protein ensemble pocket detection and tracking.pdf; 13321_2018_Article_285.pdf; 12_Fantastic_Allosteric_Bindin.pdf; Nucl.AcidsRes.-2015-Hussein-W436-421.pdf; fmolb-09-879251.pdf; gkad303.pdf; 12859_2015_Article_771.pdf; main.pdf
**Last updated**: 2026-12-11

---

## Core Voronoi and alpha-sphere algorithm (`fpocket`)

`fpocket` (Le Guilloux et al., 2009; written in C on top of `Qhull`/`qvoronoi`, GNU GPL) detects surface cavities directly from 3D protein coordinates without grid-orientation bias (source: Fpocket An open source platform for ligand pocket detection.pdf):
1. **Alpha-sphere generation**: An alpha sphere touches exactly 4 protein heavy atoms on its boundary and contains no internal atoms (centered at Voronoi vertices). Hydrogen atoms and most `HETATM` records are stripped while whitelisted cofactors (e.g., heme, zinc) are retained (source: Fpocket An open source platform for ligand pocket detection.pdf).
2. **Radius & polarity filtering**: Retains spheres with radii between **3.0 Å and 6.0 Å** (excluding buried core micro-voids and bulk exterior). Spheres are typed **apolar (`APOL`)** if contacting ≥3 atoms with electronegativity < 2.8 (C, S), and **polar (`POL`)** if contacting ≥2 polar atoms (O, N) (source: Fpocket An open source platform for ligand pocket detection.pdf).
3. **Three-stage clustering & pruning**: (i) Voronoi-connected vertices within **1.73 Å**; (ii) barycenter merging within **2.5 Å**; (iii) multiple-linkage merging within **4.0 Å**; (iv) pruning clusters with **< 35 alpha spheres** (source: Fpocket An open source platform for ligand pocket detection.pdf).
4. **Companion tools & geometric alternatives**: `tpocket` benchmarks pocket detection on pre-superimposed apo/holo pairs, and `dpocket` extracts atom-, residue-, alpha-sphere-, and volume-based descriptors (19–20 descriptors routinely fed into downstream ML models like AlloPred and PASSer) (source: Fpocket An open source platform for ligand pocket detection.pdf; 12859_2015_Article_771.pdf; fmolb-09-879251.pdf). For a pure-Python geometric alternative using weighted Delaunay triangulation, alpha-complex persistent homology ($\alpha = 2.8\text{ \AA}$), and CAST discrete-flow cavity extraction rather than alpha-sphere clustering, see [[pycast-cavity-detection]] (source: main.pdf).

## Scoring, ligandability vs. druggability, and benchmark trade-offs

- **PLS ligandability score (not druggability)**: `fpocket` 1.0 ranks cavities using a 3-component PLS model over 5 descriptors (normalized alpha-sphere count, normalized mean local hydrophobic density, normalized apolar sphere proportion, polarity score, and alpha-sphere density). The authors explicitly emphasize this measures generic small-molecule binding capacity (including sugars and cofactors), **not clinical druggability** (source: Fpocket An open source platform for ligand pocket detection.pdf).
- **Speed & recall vs. ranking precision (cross-source synthesis)**:
  - *Speed*: **0.2 s** per ~2,500-atom protein on a modern single CPU core (<1–3 s on 2009 hardware) (source: 13321_2018_Article_285.pdf; Fpocket An open source platform for ligand pocket detection.pdf).
  - *Classical benchmarks*: On PocketPicker (48 pairs), `fpocket` achieves **69% Rank-1 / 94% Rank-3** (unbound) and **83% Rank-1 / 92% Rank-3** (bound); on Astex Diverse (82), **67% / 82%** (PPc) or **73% / 88%** (Mutual Overlap Criterion: ≥50% ligand atoms within 3 Å of alpha spheres and ≥20% spheres within 3 Å of ligand) (source: Fpocket An open source platform for ligand pocket detection.pdf).
  - *Modern large-scale ranking vs. allosteric recall (explicit trade-off)*: On large benchmarks (`COACH420` / `HOLO4K`), `fpocket`'s default Top-$n$ ranking (**56.4% / 52.4%**) lags behind `P2Rank` (**72.0% / 68.6%**) because `fpocket` emits many candidate cavities (avg. 14.6 on COACH420, 27.0 on HOLO4K) (source: 13321_2018_Article_285.pdf). Conversely, on the 60-protein human allosteric benchmark (Vora & Yadav, 2025), that same exhaustive geometric enumeration gives `fpocket` the **highest allosteric recall (0.936)** and **0.983 orthosteric recall**, vastly outperforming deep learning detectors (`PUResNetV2.0` 0.223, `VNEGNN` 0.096) and exceeding `P2Rank` (0.659) (source: 12_Fantastic_Allosteric_Bindin.pdf).
  - *Druggability limitation*: On `Apo139`, the native `fpocket` druggability score achieved only **47.5% accuracy (MCC 0.198)** compared to **91.4% (MCC 0.450)** when the exact same `fpocket` cavities were rescored by `PockDrug` (source: Nucl.AcidsRes.-2015-Hussein-W436-421.pdf). Similarly, rescoring `fpocket` pockets with `PRANK` lifts COACH420 Top-$n$ from 56.4% to 63.6% (source: 13321_2018_Article_285.pdf).

## Ensemble and MD trajectory tracking (`mdpocket` & `hpocket`)

`mdpocket` (for aligned MD trajectories) and `hpocket` (for `CS-Blast`/`ASTRAL-SCOP` + `TM-align` superimposed homologs) iteratively run `fpocket` on each frame and aggregate alpha-sphere occupancy on a **1 Å-spaced 3D Cartesian grid** over **$8\text{ \AA}^3$ boxes** ($(x,y,z) \pm 1.0\text{ \AA}$) (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf):
- **Mode 1 (Discovery)**: Outputs frame-averaged density and pocket-score grids (default iso-value **3** highlights persistent cavities; lower iso-values expose transient/cryptic cavities) and maps log-scaled scores to B-factors for PyMOL/VMD visualization. Authors recommend **≥ 200 MD snapshots** in practice (though coarse cavities like the Ahb1 FB10L sub-heme pocket emerged with 17 frames) (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).
- **Mode 2 (Targeted descriptor tracking)**: Takes user-selected grid points from Mode 1 and computes frame-by-frame `fpocket` descriptors (volume, polarity, etc.), capturing dynamic gating (e.g., Ahb1 **Y145** channel gating across 267 frames) and pocket breathing (e.g., P38 MAPK binding-site volume shifting from ~1,000 Å³ to ~600 Å³ over 50 ns / 1,000 frames) to select open conformers for ensemble docking (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: `fpocket`, `dpocket`, and `mdpocket` are standalone open-source C CLI binaries (GNU GPL) that run 100% offline in milliseconds per structure (or minutes for 200–1,000 MD frames), making `fpocket` the ideal **high-recall cavity generator and volumetric descriptor extractor** for `Bio_V2`.
- **Scientific guardrails**: (1) **Never rely solely on `fpocket` Rank 1 or its native druggability score**—use `fpocket` to enumerate cavities (0.936 allosteric recall) and extract 3D volumes/descriptors, then rescore with [[p2rank-pocket-detection]], [[pocket-druggability]] (PU-learning / PockDrug), or [[allosteric-site-prediction]] (PASSer / AlloPred); (2) Watch for **pocket-splitting boundary artifacts** where `fpocket` divides one biological site into adjacent sub-cavities (observed in PASSer2.0 for `1XMV` and `2OZ6`) (source: fmolb-09-879251.pdf); (3) Before running `mdpocket`, always PBC-unwrap (`trjconv -pbc mol -ur compact`) and structurally superimpose all MD frames, as the 1 Å grid is fixed in Cartesian space (source: fpocket online tools for protein ensemble pocket detection and tracking.pdf).

## Related pages
- [[leguilloux-2009-fpocket]]
- [[schmidtke-2010-fpocket-mdpocket]]
- [[pycast-cavity-detection]]
- [[binding-site-detection]]
- [[p2rank-pocket-detection]]
- [[pocket-druggability]]
- [[allosteric-site-prediction]]
- [[cryptic-and-allosteric-pockets]]
- [[mixed-solvent-molecular-dynamics]]
- [[molecular-dynamics-simulation]]
