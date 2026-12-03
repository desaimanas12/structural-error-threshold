# Manuscript Figures (`v1.1.0`)

This directory stores the standalone vector (`.pdf`) and high-resolution raster (`.png`) figures accompanying *The Structural Error Threshold*:

| Figure | Files | Generating Script | Description |
| :--- | :--- | :--- | :--- |
| **Figure 1** (`@fig-genome-baseline`) | `fig1_structural_error_threshold.{pdf,png}` | `scripts/03_constraint_and_fork_geometry.py` | Genome-wide human exon length quantization and UCSC CpG initiation-zone constraint across `202,265` GRCh38 MANE Select v1.4 exons. |
| **Figure 2** (`@fig-codon-g4-benchmark`) | `fig2_codon_g4_benchmark.{pdf,png}` *(+ inline Quarto)* | `manuscript/paper.qmd` (from `data/table1_codon_g4_benchmark.csv`) | Synonymous glycine wobble partitioning and exact `CpG`-conserving Null C2 G4Hunter stall suppression across fibrillar and network collagens. |
| **Figure 3** (`@fig-phase-diagram`) | `fig3_13_loci_phase_diagram.{pdf,png}` *(+ inline Quarto)* | `manuscript/paper.qmd` (from `data/table2_13_loci_phase_diagram.csv`) | Four-quadrant structural genome phase diagram across 13 live-validated RefSeq/GenBank biological material loci. |
| **Figure 4** (`@fig-mane-cds-clean`) | `fig_mane_cds_quantization_clean.{pdf,png}` | `scripts/audit_mane_giant_cds_exons.py` | Pure coding-sequence (CDS) exon length distributions across `191,797` UTR-stripped MANE Select v1.4 coding exons. |
| **Figure 5** (`@fig-giant-exon-transition`) | `fig5_giant_exon_regime_transition.{pdf,png}` | `scripts/05_plot_giant_exon_regime_transition.py` | Two-panel whole-exome giant-exon (`n = 3,000`) selective constraint across Classes A–C and continuous repeat-unit scaling transition across $L_c = 180\text{ bp}$. |
| **Figure 6** (`@fig-mechanistic-phylogenomic`) | `fig6_mechanistic_and_phylogenomic_validation.{pdf,png}` | `scripts/09_plot_v11_mechanistic_phylogenomic.py` | Multi-panel mechanistic and comparative phylogenomic validation: `TRExplorer V2` PacBio HiFi coding-VNTR slippage across 3,000 giant exons, multi-lineage human `OK-seq` fork polarity + U-2 OS `FUCCI` S-phase expression, 450-Myr *Takifugu* intron compaction, and 1.5-Byr *UBI4*$\to$*UBC* conservation at $L_{\text{unit}} = 228\text{ bp}$. |
