# Analysis Pipeline and Benchmark Datasets for: *The Structural Error Threshold*

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24742797.svg)](https://doi.org/10.5281/zenodo.24742797)

Reproducible computational genomics pipeline, statistical models, and benchmark datasets accompanying the manuscript:

> **The Structural Error Threshold: How Replication-Fork Geometry and Multimer Stoichiometry Constrain the Exon Architecture of Biological Materials**
>
> **Author:** Manas Desai (Independent Researcher, Woodbridge Township, NJ, USA)  
> **ORCID:** [0009-0001-3700-2056](https://orcid.org/0009-0001-3700-2056) · **Email:** `desaimanas12@gmail.com`  
> **Repository:** [https://github.com/desaimanas12/structural-error-threshold](https://github.com/desaimanas12/structural-error-threshold)  
> **Zenodo Concept DOI:** [10.5281/zenodo.24742797](https://doi.org/10.5281/zenodo.24742797)  
> **Release:** `v1.1.0` (`2026-12-02`) · **License:** MIT

---

## Overview

Repetitive structural proteins exhibit sharply divergent exon architectures across metazoan lineages, ranging from quantized `54 bp` micro-exons in fibrillar collagens to `>10 kb` single coding exons in fibroins, mucins, and epidermal barrier proteins. This repository implements the biophysical, sequence-alignment, and population-genetic pipeline testing a two-channel structural instability and stoichiometric poisoning framework: how intra-exonic G-quadruplex (G4) stall avoidance ($\Psi_{\text{micro}}$), lagging-strand Okazaki initiation-zone ssDNA exposure ($\Phi_{\text{fork}}$, $L_c \approx 180\text{ bp}$), and dominant-negative multimer poisoning ($P_{\text{poison}}[M, m] = 1 - 2^{-m}$ for $M \ge 2$; $0$ for $M = 1$) jointly partition exon architectures across `202,265` human GRCh38 MANE Select v1.4 exons (`19,276` canonical transcripts) and `13` cross-kingdom structural protein loci.

Key analytical components include:
1. **Genome-wide MANE Select v1.4 & CpG initiation-zone proximity** (`202,265` exons intersected against `27,949` primary-chromosome UCSC `cpgIslandExt` initiation zones and gnomAD v4.1 selective constraint metrics, with partial Spearman rank-residualization controls).
2. **Exact global `CpG`-count-conserving synonymous codon null model (Null C2)** via log-space dynamic-programming partition functions (`seed = 2026`, `10,000` Monte Carlo trials) quantifying non-overlapping `25 nt` G4Hunter (`|S| >= 1.50`) stall elimination across fibrillar and network-forming collagens, alongside `128` adjacent helical exon-pair (`d_intron`) inter-exonic homology and `20-bp` MEPS-width boundary tests.
3. **Exhaustive `1-bp` prefix-sum lag autocorrelation, contiguous `20-bp` MEPS seed, and Smith-Waterman gapped self-alignment audits** across all `3,000` human MANE Select v1.4 giant coding exons (`CDS > 1,000 bp`), accompanied by a `5 x 5` $(L_c, I_{\text{MEPS}})$ threshold sensitivity grid, threshold-free continuous IRLS logistic and `HC3` OLS regressions, gnomAD v4.1 `lof.oe` / `LOEUF` / `MOEUF` sensitivity tests, continuous repeat-unit scaling ($L_{\text{unit}}$ vs. `LOEUF`) visualization across $L_c = 180\text{ bp}$, and HGNC paralog-family deduplication.
4. **Mechanistic long-read VNTR slippage, multi-lineage OK-seq + single-cell S-phase/germline coupling, blind UniProt stoichiometry, and 1.5-Byr comparative phylogenomics (`v1.1.0`)**: PacBio HiFi (`HPRC256`, `AoU1027`) coding-VNTR polymorphism across `TRExplorer V2`, six-lineage human `OK-seq` fork polarity paired with U-2 OS `FUCCI` S-phase and unfiltered HPA mitotic `Spermatogonia` expression, blind UniProtKB `Coiled coil` vs. `Disordered` residue-overlap validation, and `43` Ensembl orthologs across `10` crown eukaryotes.

---

## System Requirements & Environment Setup

- **Python `>= 3.12`** with [`uv`](https://docs.astral.sh/uv/) for deterministic dependency locking (`uv.lock`).
- **`bedtools` (`>= 2.31`)** for genome-wide nearest-feature genomic interval calculation in `scripts/02_ingest_genome_wide.py` (invoked natively on Linux/macOS or via WSL Ubuntu Bioconda on Windows).
- **[Quarto](https://quarto.org/) (`>= 1.5`) + LuaLaTeX (`tinytex`)** for compiling `manuscript/paper.qmd`.

Install the locked Python environment from the repository root:

```bash
uv sync
```

---

## External Reference Data Configuration (`STRUCTURAL_SHARED_DATA`)

Large public reference archives (`MANE*`, `gnomad*`, `*.parquet`, `*.bed`, and cached GenBank records) are excluded from Git/Zenodo via `.gitignore` and resolved portably via the `STRUCTURAL_SHARED_DATA` environment variable, falling back automatically to `./data/raw/` if `STRUCTURAL_SHARED_DATA` is unset or does not exist:

```bash
# Linux / macOS
export STRUCTURAL_SHARED_DATA="/path/to/shared_reference_data"

# Windows PowerShell
$env:STRUCTURAL_SHARED_DATA = "C:\Research\99_SHARED_DATA"
```

Scripts resolve the following public GRCh38 / RefSeq reference files from either structured subdirectories (`genomes_GRCh38/` and `gnomad_and_variants/`) or a flat `./data/raw/` directory (downloading automatically on first run if missing and network access is enabled):

| Reference Dataset | Filename | Official Source |
| :--- | :--- | :--- |
| NCBI / EMBL-EBI MANE Select v1.4 GFF3 | `MANE.GRCh38.v1.4.ensembl_genomic.gff.gz` | `https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.4/` |
| NCBI / EMBL-EBI MANE Select v1.4 mRNA FASTA | `MANE.GRCh38.v1.4.ensembl_rna.fna.gz` | `https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.4/` |
| UCSC hg38 CpG Islands (`cpgIslandExt`) | `hg38_cpgIslandExt.txt.gz` | `https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cpgIslandExt.txt.gz` |
| gnomAD v4.1 Transcript Constraint Metrics | `gnomad.v4.1.constraint_metrics.tsv` | `https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/` |
| 13-Locus RefSeq / GenBank Sequence Cache | `./data/genbank_cache/*.gb` | Fetched automatically via NCBI Entrez on first run and reused automatically from local cache |

---

## Deterministic Reproduction Pipeline

All stochastic simulations use fixed seed `seed = 2026` (`10,000` trials). Run the pipeline scripts sequentially from the repository root:

```bash
# 0. (Optional) Live REST/GraphQL endpoint schema preflight check (Ensembl, UCSC, gnomAD)
uv run python scripts/01_preflight_endpoints.py

# 1. Ingest GRCh38 MANE Select v1.4 exons & compute nearest CpG initiation-zone distances
uv run python scripts/02_ingest_genome_wide.py

# 2. Join gnomAD v4.1 constraint metrics, run partial Spearman controls & render Figure 1
uv run python scripts/03_constraint_and_fork_geometry.py

# 3. Validate 13 cross-kingdom loci & run Exact CpG-Conserving Null C2 benchmark (seed = 2026)
uv run python scripts/fetch_and_validate_13_loci.py

# 4. Run exact 1-bp lag autocorrelation audit on all 3,000 MANE v1.4 giant coding exons & render Figure 4
uv run python scripts/audit_mane_giant_cds_exons.py

# 5. Render two-panel Figure 5 (whole-exome giant-exon constraint & continuous L_unit scaling transition)
uv run python scripts/05_plot_giant_exon_regime_transition.py

# 6. Run v1.1 mechanistic & phylogenomic suite (TRExplorer V2 HiFi VNTRs, OK-seq + FUCCI/HPA, 10-species orthologs, UniProt/continuous audit & Figure 6)
uv run python scripts/05b_preflight_v11_endpoints.py
uv run python scripts/06_trexplorer_hifi_vntrs.py
uv run python scripts/07_okseq_sphase_rfd.py
uv run python scripts/08_multispecies_orthologs.py
uv run python scripts/10_uniprot_germline_and_continuous_audit.py
uv run python scripts/09_plot_v11_mechanistic_phylogenomic.py

# 7. Render manuscript (Quarto + LuaLaTeX; inline Figures 2 & 3 are generated from data/table1_*.csv & data/table2_*.csv)
uv run quarto render manuscript/paper.qmd

# 8. Execute 7-part mathematical, alignment, gnomAD v4.1, 5x5 sensitivity & compiled PDF glyph verification suite
uv run python scripts/04_sensitivity_and_robustness_checks.py
```

*(Note: `scripts/04_sensitivity_and_robustness_checks.py` is strictly read-only on `data/`, `figures/`, and `manuscript/`; Checks 1–6 verify all sequence, null-model, and population-genetic datasets directly, while Check 7 programmatically audits embedded glyph streams and delimiter balance in `manuscript/paper.pdf` rendered by Step 7.)*

---

## Repository Layout & Tracked Benchmark Datasets

```text
structural-error-threshold/
├── scripts/
│   ├── 01_preflight_endpoints.py                   # Live Ensembl / UCSC / gnomAD schema preflight check
│   ├── 02_ingest_genome_wide.py                    # MANE v1.4 exon parsing & bedtools CpG distance calculation
│   ├── 03_constraint_and_fork_geometry.py          # Genome-wide constraint join, partial Spearman & Figure 1
│   ├── fetch_and_validate_13_loci.py               # 13-locus validator & Exact CpG Null C2 DP sampler (Table 1 & 2)
│   ├── audit_mane_giant_cds_exons.py               # Exhaustive 1-bp periodicity scan of 3,000 giant CDS exons & Figure 4
│   ├── 04_sensitivity_and_robustness_checks.py     # 7-part sensitivity, Smith-Waterman, 5x5 grid & PDF glyph audit suite
│   ├── 05_plot_giant_exon_regime_transition.py     # Two-panel Figure 5 regime constraint & L_unit scaling transition
│   ├── 05b_preflight_v11_endpoints.py              # v1.1 endpoint & schema verification (TRExplorer, OK-seq, HPA, Ensembl)
│   ├── 06_trexplorer_hifi_vntrs.py                 # PacBio HiFi coding-VNTR slippage across 3,000 giant exons (Table 4)
│   ├── 07_okseq_sphase_rfd.py                      # Multi-lineage human OK-seq liftover & U-2 OS FUCCI S-phase coupling
│   ├── 08_multispecies_orthologs.py                # 10-species comparative phylogenomic sweep across 43 orthologs (Table 5)
│   ├── 09_plot_v11_mechanistic_phylogenomic.py     # Multi-panel Figure 6 mechanistic & comparative phylogenomic plot
│   ├── 10_uniprot_germline_and_continuous_audit.py # Continuous regressions, blind UniProt stoichiometry & germline nCPM
│   ├── 11_apply_v11_polish.py                      # Deterministic v1.1.0 manuscript polish & Unicode preflight gate
│   └── 12_final_v11_expurgation.py                 # Final production polish, Crossref BibTeX update & pre-submission checks
├── data/
│   ├── table1_codon_g4_benchmark.{csv,json}        # Collagen synonymous codon & Exact CpG Null C2 G4 benchmark
│   ├── table2_13_loci_phase_diagram.{csv,json}     # 13 cross-kingdom structural loci stoichiometry & homology table
│   ├── validation_summary.json                     # Summary metadata (v1.1.0) for 13-locus sequence validation
│   ├── mane_v14_giant_cds_audit.csv                # All 3,000 human MANE v1.4 coding exons with pure CDS > 1,000 bp
│   ├── mane_v14_high_identity_hits.csv             # All 543 Class B & Class C high-identity giant coding exons
│   ├── table4_trexplorer_giant_exon_vntrs.csv      # Long-read PacBio HiFi & TRExplorer V2 coding-VNTR metrics (n = 3,000)
│   ├── okseq_fucci_benchmark.csv                   # Multi-lineage OK-seq RFD_tx & FUCCI S-phase benchmark table
│   ├── table5_multispecies_ortholog_benchmark.csv  # 43-ortholog comparative phylogenomic table across 10 eukaryotes
│   └── uniprot_germline_sensitivity.csv            # Per-exon UniProt feature overlap & HPA mitotic spermatogonia nCPM
├── figures/
│   ├── README.md                                   # Figure manifest and generating script index
│   ├── fig1_structural_error_threshold.{pdf,png}   # Figure 1: Genome-wide exon size & CpG initiation-zone constraint
│   ├── fig2_codon_g4_benchmark.{pdf,png}           # Figure 2: Collagen synonymous wobble partitioning & Null C2 G4 suppression
│   ├── fig3_13_loci_phase_diagram.{pdf,png}        # Figure 3: Four-quadrant structural genome phase diagram (13 loci)
│   ├── fig_mane_cds_quantization_clean.{pdf,png}   # Figure 4: Pure CDS exon-length distributions across 191,797 MANE v1.4 coding exons
│   ├── fig5_giant_exon_regime_transition.{pdf,png} # Figure 5: Giant-exon regime constraint & L_unit transition across L_c = 180 bp
│   └── fig6_mechanistic_and_phylogenomic_validation.{pdf,png} # Figure 6: HiFi VNTRs, OK-seq + S-phase/germline, and 1.5-Byr phylogenomics
├── results/
│   ├── phase3_statistical_report.md                # Genome-wide constraint & partial Spearman statistical report
│   ├── 13_loci_audit_report.md                     # 13-locus sequence & biophysical audit summary
│   ├── mane_giant_cds_audit_report.md              # Summary report of MANE v1.4 giant coding exon scan
│   ├── track1_class_bc_catalog.csv                 # Full 543-row biological family & domain stoichiometry catalog
│   ├── sensitivity_and_robustness_audit.{md,json}  # Complete outputs of all 7 methodological sensitivity & robustness checks
│   ├── v11_endpoint_preflight.md                   # v1.1 external endpoint & schema verification report
│   ├── trexplorer_vntr_audit.md                    # Long-read PacBio HiFi coding-VNTR slippage audit report
│   ├── okseq_fucci_audit.md                        # Multi-lineage OK-seq fork polarity & FUCCI S-phase audit report
│   ├── multispecies_phylogenomics_audit.md         # 10-species comparative phylogenomic audit report
│   └── uniprot_germline_and_continuous_audit.md    # Threshold-free regression, blind UniProt & spermatogonia audit report
├── manuscript/
│   ├── paper.qmd                                   # Quarto manuscript source (LuaLaTeX PDF + HTML; inline Figs 2 & 3)
│   └── references.bib                              # BibTeX bibliography (53 entries, 100% resolved DOIs)
├── pyproject.toml                                  # Project metadata (v1.1.0) & Python >=3.12 dependencies
├── uv.lock                                         # Deterministic uv dependency lockfile
├── CITATION.cff                                    # Citation File Format (CFF 1.2.0) metadata
├── .zenodo.json                                    # Zenodo software archive metadata
└── LICENSE                                         # MIT License
```

---

## Data, Code Availability & Citation

All reproducible pipeline code, statistical simulation engines, and benchmark datasets are openly available at [https://github.com/desaimanas12/structural-error-threshold](https://github.com/desaimanas12/structural-error-threshold) with release `v1.1.0` archived under Zenodo Concept DOI [`10.5281/zenodo.24742797`](https://doi.org/10.5281/zenodo.24742797).

Released under the [MIT License](LICENSE). If you use this software or benchmark datasets, please cite using [`CITATION.cff`](CITATION.cff):

> Desai, M. (2026). *Analysis pipeline and benchmark datasets for: The Structural Error Threshold* (Version 1.1.0) [Software]. Zenodo. https://doi.org/10.5281/zenodo.24742797
