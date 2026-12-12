# Kuhn et al. (2016) — The SIDER 4 Database of Drugs and Side Effects

**Summary**: Describes SIDER 4 (`http://sideeffects.embl.de`), a freely downloadable human adverse drug reaction (ADR) database covering 1,430 drugs, 5,880 MedDRA-standardized side effects, and 140,064 drug–ADR pairs extracted from regulatory package inserts with frequency tables, placebo comparisons, and NLP-filtered drug indications.
**Category**: Toxicity-OffTarget
**Sources**: The SIDER database of drugs and side effects.pdf
**Last updated**: 2026-12-11

---

## Database scale and growth

SIDER ("Side Effect Resource") aggregates human clinical ADR data recorded during Phase III placebo-controlled trials and Phase IV post-marketing surveillance directly from official regulatory package inserts (FDA Structured Product Labels in XML plus converted PDF labels from national registries) (source: The SIDER database of drugs and side effects.pdf).

| Metric | SIDER 1 (2009) | SIDER 2 (2012) | **SIDER 4 (2015)** | Growth (v2 $\rightarrow$ v4) |
|---|---|---|---|---|
| **Drugs** | 888 | 996 | **1,430** | +44% |
| **Unique ADRs** | 1,450 | 4,192 | **5,880** | +40% |
| **Total drug–ADR pairs** | 62,269 | 99,423 | **140,064** | +41% |
| **Pairs with frequency data** | 25,068 | 42,331 | **54,772 (39%)** | +29% |
| **Pairs with placebo frequency** | 3,640 | 6,334 | **10,790 (19% of freq.)** | +70% |

(source: The SIDER database of drugs and side effects.pdf)

- **Version numbering & chemical IDs**: SIDER 4 is the third public release, numbered "4" to synchronize its chemical identifiers directly with **STITCH 4** (enabling seamless cross-linking to STITCH drug–target interactions and STRING 9.1 proteins). Download files provide both stereochemistry-merged and stereochemistry-resolved IDs alongside PubChem links (source: The SIDER database of drugs and side effects.pdf).

## Text-mining, NER, and NLP false-positive filtering

1. **MedDRA / UMLS Named Entity Recognition (NER)**: Dictionary constructed from **UMLS Metathesaurus 2014AA** mapped to **MedDRA v16.1**, expanded via automated word-order/synonym permutation (e.g., `"blood pressure decreased"` $\rightarrow$ `"lower blood pressure"`) with manual curation of all concepts occurring $\ge 100$ times and exclusion of non-ADR phrases (e.g., `"HIV positive"`, `"family history of suicide"`) and negated/speculative sentences (`"has not been observed"`, `"is suspected"`) (source: The SIDER database of drugs and side effects.pdf).
2. **Stanford Dependencies NLP for indication extraction**: Replaces multi-word entities with single tokens and parses syntactic dependency triplets (e.g., `DRUG, used treatment, INDICATION`) to separate **indications** (1,236 drugs, 4,681 pairs) and **pre-existing patient conditions** (826 drugs, 2,616 pairs) from true ADRs (source: The SIDER database of drugs and side effects.pdf).
3. **Indication-based false-positive filtering**: Free-text ADR mentions matching an NLP-detected indication (on any label of that drug) or an NER-detected indication (on the same label) are discarded (source: The SIDER database of drugs and side effects.pdf).
4. **External quality benchmark (`drugs.com`)**: Among 28,343 SIDER drug–ADR pairs matchable to `drugs.com`, only **349 (1.2%)** were listed as drug indications on `drugs.com`, confirming a very low indication-as-ADR false-positive rate (source: The SIDER database of drugs and side effects.pdf).
5. **Label traceability**: Tightly coupled HTML markup highlights every extracted ADR, chemical, and protein directly on the source package insert so users can audit provenance (source: The SIDER database of drugs and side effects.pdf).

## Scientific applications and limitations

- **Applications**: Phenotypic drug–target prediction (side-effect similarity), causal target–ADR mapping, multi-label clinical toxicity benchmarking (MoleculeNet/TDC SIDER 27-SOC tasks), and validation of clinical-risk scores like **PrOCTOR** (source: The SIDER database of drugs and side effects.pdf).
- **Limitations**: Post-marketing (Phase IV) label additions suffer from confounding biases and weaker causality than placebo-controlled Phase III tables; frequency data is missing for **61%** of drug–ADR pairs, and placebo comparisons exist for only **19%** of frequency-annotated pairs (source: The SIDER database of drugs and side effects.pdf).

## Bio_V2 Implementation Notes
- **Runtime feasibility**: Full flat-file downloads (TSV with PubChem/STITCH IDs, MedDRA Preferred Terms, frequencies, and indications) are freely available for offline ingestion in Python (commercial use requires licensing via biobyte solutions GmbH for EMBL) (source: The SIDER database of drugs and side effects.pdf).
- **Scientific guardrails**: When using SIDER for ML training or clinical-risk lookup in Bio_V2, distinguish placebo-controlled frequencies from unquantified post-marketing mentions, and be aware that SIDER's 1,430 drugs are heavily biased toward marketed/approved therapeutics (not failed preclinical series) (source: The SIDER database of drugs and side effects.pdf).

## Related pages
- [[clinical-toxicity-clintox-and-sider]]
- [[gayvert-2016-clintox-proctor]]
- [[molecular-ml-benchmarks-tdc-moleculenet]]
- [[off-target-prediction-sea-and-safety44]]
- [[ai-drug-toxicity-prediction-2025]]
