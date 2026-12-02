# Manuscript Figures (`v1.0.2`)

This directory stores the standalone vector (`.pdf`) and high-resolution raster (`.png`) figures accompanying *The Structural Error Threshold*:

| Figure | Files | Generating Script | Description |
| :--- | :--- | :--- | :--- |
| **Figure 1** (`@fig-genome-baseline`) | `fig1_structural_error_threshold.{pdf,png}` | `scripts/03_constraint_and_fork_geometry.py` | Genome-wide human exon length quantization and UCSC CpG initiation-zone constraint across `202,265` GRCh38 MANE Select v1.4 exons. |
| **Figure 2** (`@fig-codon-g4-benchmark`) | *(Rendered inline via Quarto)* | `manuscript/paper.qmd` (from `data/table1_codon_g4_benchmark.csv`) | Synonymous glycine wobble partitioning and exact `CpG`-conserving Null C2 G4Hunter stall suppression across fibrillar and network collagens. |
| **Figure 3** (`@fig-phase-diagram`) | *(Rendered inline via Quarto)* | `manuscript/paper.qmd` (from `data/table2_13_loci_phase_diagram.csv`) | Four-quadrant structural genome phase diagram across 13 live-validated RefSeq/GenBank biological material loci. |
| **Figure 4** (`@fig-mane-cds-clean`) | `fig_mane_cds_quantization_clean.{pdf,png}` | `scripts/audit_mane_giant_cds_exons.py` | Pure coding-sequence (CDS) exon length distributions across `191,797` UTR-stripped MANE Select v1.4 coding exons. |
| **Figure 5** (`@fig-giant-exon-transition`) | `fig5_giant_exon_regime_transition.{pdf,png}` | `scripts/05_plot_giant_exon_regime_transition.py` | Two-panel whole-exome giant-exon (`n = 3,000`) selective constraint across Classes A–C and continuous repeat-unit scaling transition across $L_c = 180\text{ bp}$. |
