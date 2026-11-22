x# Phase 3 Statistical Report: Genome-Wide Exon Architecture, Initiation Zone Proximity, and gnomAD v4.1 Constraint

## 1. Data Provenance & Join Integrity

- **Canonical Transcripts & Exons**: NCBI/Ensembl MANE Select v1.4 (`MANE.GRCh38.v1.4.ensembl_genomic.gff.gz`), filtered to primary chromosomes `chr1..chr22`, `chrX`, `chrY` (`tag=MANE_Select`).
- **Origin-Proximal CpG Initiation Zones**: UCSC hg38 `cpgIslandExt.txt.gz` (27,949 islands across all 24 primary chromosomes); exact nucleotide distances computed via WSL1 Ubuntu `bedtools v2.31.1` (`bedtools sort` + `bedtools closest -d -t first`).
- **Purifying Selection / Constraint**: gnomAD v4.1 (`gnomad.v4.1.constraint_metrics.tsv`), Ensembl `ENST*` rows where `canonical = true` or `mane_select = true`.
- **Unified Dataset (`data/grch38_exon_architecture_constraint.parquet`)**: SHA256 `88ad35073db7`
  - Total MANE Select exons: **202,265** across **19,276** transcripts
  - Exons joined to canonical/MANE gnomAD v4.1 transcript: **189,381** (93.63%) across **17,712** transcripts (91.89%)
  - Exons with non-null gnomAD v4.1 LOEUF (`lof.oe_ci.upper`): **189,077** (93.48%) across **17,545** transcripts (91.02%)

## 2. Hypothesis 1 — Mononucleosome / Okazaki Unit Quantization (110–185 bp Structural Band)

Exact modal length of human `Internal_Exon` intervals: **96 bp** (n = 1,707 exons).

| Exon Class | n Exons | In 110–185 bp Band (n) | In 110–185 bp Band (%) | Median (bp) | Q25 (bp) | Q75 (bp) | IQR (bp) | Mean (bp) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `Internal_Exon` | 164,803 | 70,392 | 42.71% | 123.0 | 89.0 | 165.0 | 76.0 | 152.7 |
| `First_5Prime` | 18,186 | 4,599 | 25.29% | 177.0 | 105.0 | 315.0 | 210.0 | 270.3 |
| `Last_3Prime` | 18,186 | 405 | 2.23% | 1470.0 | 636.0 | 2901.0 | 2265.0 | 2150.5 |
| `Single_Exon` | 1,090 | 12 | 1.10% | 1253.5 | 933.0 | 2409.8 | 1476.8 | 1941.2 |

### Hypothesis 1 Non-Parametric & Band-Enrichment Comparisons

| Comparison | Band % (A vs B) | Band Enrichment OR | Fisher Exact p | Mann-Whitney U | MWU p-value | KS D-statistic | KS p-value |
| :--- | :---: | ---: | :---: | ---: | :---: | ---: | :---: |
| `Internal_vs_First_5Prime` | 42.71% vs 25.29% | 2.203 | < 1e-300 | 1.030e+09 | < 1e-300 | 0.3074 | < 1e-300 |
| `Internal_vs_Last_3Prime` | 42.71% vs 2.23% | 32.734 | < 1e-300 | 6.768e+07 | < 1e-300 | 0.8748 | < 1e-300 |
| `Internal_vs_Terminal_Combined` | 42.71% vs 13.76% | 4.674 | < 1e-300 | 1.098e+09 | < 1e-300 | 0.5800 | < 1e-300 |

## 3. Hypothesis 2 — Initiation Zone Proximity vs. Internal Exon Length & gnomAD v4.1 LOEUF Constraint

Restricted strictly to `Internal_Exon` intervals (`n = 164,803`), stratified across 4 exact nucleotide distance regimes to the nearest UCSC hg38 CpG initiation zone:

| Initiation Zone Regime | n Internal Exons | In 110–185 bp (%) | Length Median (bp) | Length IQR (Q25–Q75) | n with LOEUF | LOEUF Median | LOEUF IQR (Q25–Q75) | pLI Median | mis.oe Median | mis.z Median |
| :--- | ---: | ---: | ---: | :---: | ---: | ---: | :---: | ---: | ---: | ---: |
| 0 bp Direct Overlap | 6,485 | 38.01% | 162.0 | 115.0–243.0 (128.0) | 6,249 | 0.8980 | 0.5860–1.2210 (0.6350) | 4.83e-08 | 0.9597 | 0.398 |
| 1–2.5 kb Origin-Proximal | 17,791 | 41.38% | 118.0 | 85.0–160.0 (75.0) | 16,865 | 0.8750 | 0.5930–1.1590 (0.5660) | 1.572e-07 | 0.9240 | 0.744 |
| 2.5–25 kb Intermediate | 64,065 | 42.68% | 120.0 | 88.0–161.0 (73.0) | 60,587 | 0.8080 | 0.5330–1.0400 (0.5070) | 2.817e-06 | 0.8736 | 1.268 |
| >25 kb Origin-Distal | 76,462 | 43.45% | 124.0 | 90.0–166.0 (76.0) | 71,071 | 0.7070 | 0.4490–0.9660 (0.5170) | 1.796e-05 | 0.8782 | 1.488 |

### Hypothesis 2 Global Rank Tests & Correlations

| Test | Metric / Variables | Sample Size (n) | Statistic | p-value |
| :--- | :--- | ---: | ---: | :---: |
| Kruskal-Wallis (4 regimes) | Internal Exon Length (`length_bp`) | 164,803 | H = 2221.722 | < 1e-300 |
| Kruskal-Wallis (4 regimes) | gnomAD v4.1 LOEUF (`lof.oe_ci.upper`) | 154,772 | H = 3527.842 | < 1e-300 |
| Kruskal-Wallis (4 regimes) | gnomAD v4.1 `mis.oe` | 154,772 | H = 3670.226 | < 1e-300 |
| Kruskal-Wallis (4 regimes) | gnomAD v4.1 `lof.pLI` | 154,772 | H = 537.772 | 3.107e-116 |
| Spearman Rank Correlation | `dist_to_cpg_bp` vs `length_bp` | 164,803 | rho = -0.00294 | 0.2334 |
| Spearman Rank Correlation | `dist_to_cpg_bp` vs `loeuf` | 154,772 | rho = -0.14883 | < 1e-300 |
| Spearman Rank Correlation | `length_bp` vs `loeuf` | 154,772 | rho = -0.06083 | 8.406e-127 |
| Mann-Whitney U (Extremes) | `0 bp Overlap` vs `>25 kb Distal` (`length_bp`) | 82,947 | U = 3.258e+08 | < 1e-300 |
| Mann-Whitney U (Extremes) | `0 bp Overlap` vs `>25 kb Distal` (`loeuf`) | 77,320 | U = 2.802e+08 | 6.856e-259 |
| Transcript-Level Sensitivity (Spearman) | Transcript median `dist_to_cpg_bp` vs `loeuf` | 15,600 | rho = -0.16189 | 4.359e-92 |
| Transcript-Level Sensitivity (Spearman) | Transcript median `dist_to_cpg_bp` vs median `length_bp` | 15,600 | rho = -0.03169 | 7.534e-05 |

## 4. Output Artifacts

- Unified Parquet: `data/grch38_exon_architecture_constraint.parquet` (`88ad35073db7`)
- Figure 1 (Vector PDF, 300 DPI): `figures/fig1_structural_error_threshold.pdf` (`8cb922dde64f`)
- Figure 1 (Raster PNG, 300 DPI): `figures/fig1_structural_error_threshold.png` (`6d7855424f4e`)
