#!/usr/bin/env python3
"""
09_plot_v11_mechanistic_phylogenomic.py
=======================================
Generates publication-grade multi-panel Figure 6 (`figsize=(13.5, 9.2)`, `dpi=350`,
`bbox_inches="tight"`, `pad_inches=0.22`):
  - figures/fig6_mechanistic_and_phylogenomic_validation.pdf
  - figures/fig6_mechanistic_and_phylogenomic_validation.png

Panels:
  - Panel A: TRExplorer V2 long-read PacBio HiFi (HPRC256 / AoU1027 & T2T/Vamos)
             empirical coding-VNTR polymorphism across Class A, Class B, Class C (All),
             and Class C (Non-ZNF) human giant coding exons (n = 3,000).
  - Panel B: Empirical human OK-seq replication-fork directionality (RFD_tx) across
             helical exons of COL1A1 vs. COL1A2 & COL3A1 in primary mesenchymal
             fibroblasts (IMR90) vs. silent HeLa/GM06990, coupled with U-2 OS FUCCI
             single-cell S-phase transcription (GSE146773).
  - Panel C (Left & Right): 450-Myr jawed-vertebrate intron compaction (Takifugu
             rubripes vs. tetrapods showing preservation of the 2b + d_intron > 180 bp
             Okazaki floor and micro-exon GGG purge) alongside the 1.5-Byr crown-
             eukaryote 228-bp polyubiquitin super-Okazaki boundary (UBI4 -> UBC) and
             Drosophila Type IV collagen phase-interruption controls.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

WORKSPACE = Path(__file__).resolve().parent.parent
DATA_DIR = WORKSPACE / "data"
FIG_DIR = WORKSPACE / "figures"

VNTR_CSV = DATA_DIR / "table4_trexplorer_giant_exon_vntrs.csv"
OKSEQ_CSV = DATA_DIR / "okseq_fucci_benchmark.csv"
ORTHO_CSV = DATA_DIR / "table5_multispecies_ortholog_benchmark.csv"

OUT_PDF = FIG_DIR / "fig6_mechanistic_and_phylogenomic_validation.pdf"
OUT_PNG = FIG_DIR / "fig6_mechanistic_and_phylogenomic_validation.png"


def draw_bracket(
    ax: plt.Axes,
    x1: float,
    x2: float,
    y: float,
    h: float,
    text: str,
    color: str = "#1E293B",
    fontsize: float = 7.2,
) -> None:
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], lw=1.05, color=color, clip_on=False)
    ax.text(
        0.5 * (x1 + x2),
        y + h + 0.9,
        text,
        ha="center",
        va="bottom",
        fontsize=fontsize,
        fontweight="bold",
        color=color,
    )


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    df_vntr = pd.read_csv(VNTR_CSV)
    df_ok = pd.read_csv(OKSEQ_CSV)
    df_ort = pd.read_csv(ORTHO_CSV)

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 8.7,
            "axes.titlesize": 9.4,
            "axes.labelsize": 9.0,
            "xtick.labelsize": 8.0,
            "ytick.labelsize": 8.1,
            "legend.fontsize": 7.3,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.9,
        }
    )

    fig = plt.figure(figsize=(13.5, 9.2))
    fig.patch.set_facecolor("white")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.03], width_ratios=[1.0, 1.08], hspace=0.40, wspace=0.28)

    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c1 = fig.add_subplot(gs[1, 0])
    ax_c2 = fig.add_subplot(gs[1, 1])

    # =========================================================================
    # PANEL A: TRExplorer V2 Long-Read Coding-VNTR Polymorphism (n = 3,000)
    # =========================================================================
    sub_a = df_vntr[df_vntr["regime_class"] == "Class A"]
    sub_b = df_vntr[df_vntr["regime_class"] == "Class B"]
    sub_c = df_vntr[df_vntr["regime_class"] == "Class C"]
    sub_cnz = df_vntr[(df_vntr["regime_class"] == "Class C") & (~df_vntr["is_znf346"])]

    groups_a = [
        ("Class A\n(n=2,457)", sub_a),
        ("Class B\n(n=28)", sub_b),
        ("Class C All\n(n=515)", sub_c),
        ("Class C Non-ZNF\n(n=169)", sub_cnz),
    ]
    x_a = np.arange(len(groups_a))
    bw = 0.255

    pct_hprc = [100.0 * g["has_hprc_poly_vntr"].mean() for _, g in groups_a]
    pct_aou = [100.0 * (g["aou_vntr_count"] > 0).mean() for _, g in groups_a]
    pct_t2t = [100.0 * g["has_t2t_or_hifi_poly_vntr"].mean() for _, g in groups_a]

    b1 = ax_a.bar(x_a - bw, pct_hprc, width=bw, color="#0B4F6C", edgecolor="white", lw=0.6, label="HPRC256 HiFi (N=256)")
    b2 = ax_a.bar(x_a, pct_aou, width=bw, color="#2E86AB", edgecolor="white", lw=0.6, label="AoU1027 HiFi (N=1,027)")
    b3 = ax_a.bar(x_a + bw, pct_t2t, width=bw, color="#C83E37", edgecolor="white", lw=0.6, label="TRGT-LPS + T2T/Vamos")

    for s_idx, (bars, col_txt) in enumerate([(b1, "#0B4F6C"), (b2, "#1B5E7A"), (b3, "#991B1B")]):
        for g_idx, rect in enumerate(bars):
            val = rect.get_height()
            extra_y = 3.8 if (s_idx == 1 and g_idx == 0) else 0.9
            ax_a.text(
                rect.get_x() + rect.get_width() * 0.5,
                val + extra_y,
                f"{val:.1f}%",
                ha="center",
                va="bottom",
                fontsize=6.7,
                fontweight="bold",
                color=col_txt,
            )

    draw_bracket(
        ax_a,
        0.0 - bw,
        3.0 - bw,
        y=77.5,
        h=2.6,
        text="HPRC256 Non-ZNF OR = 52.2, p = 7.5e-39  |  0/6 Collagens (0%)",
        color="#0B4F6C",
        fontsize=7.1,
    )
    draw_bracket(
        ax_a,
        0.0 + bw,
        3.0 + bw,
        y=89.5,
        h=2.6,
        text="Long-Read Catalog OR = 72.4, p = 1.7e-112  |  44.9% TenK10K Dropout",
        color="#991B1B",
        fontsize=7.1,
    )

    ax_a.text(
        0.02,
        0.58,
        "Flagship HPRC256 Coding VNTRs:\n"
        "• ACAN: 22 alleles (ΔL = 1,311 bp)\n"
        "• TCHH: 17 alleles (ΔL = 306 bp)\n"
        "• MUC20: 13 alleles (ΔL = 969 bp)\n"
        "• DSPP: 10 alleles | PRDM9: 5 alleles\n"
        "• Class B sub-180bp VNTRs: 0/28 (0.0%)\n"
        "  (sole Class B hit: UBC 228-bp unit)",
        transform=ax_a.transAxes,
        fontsize=6.95,
        va="top",
        ha="left",
        bbox=dict(boxstyle="round,pad=0.33", facecolor="#F8FAFC", edgecolor="#CBD5E1", alpha=0.96),
    )

    ax_a.set_xticks(x_a)
    ax_a.set_xticklabels([g[0] for g in groups_a], fontsize=8.0)
    ax_a.set_xlim(-0.54, 3.54)
    ax_a.set_ylim(0, 118)
    ax_a.set_yticks([0, 20, 40, 60, 80, 100])
    ax_a.set_ylabel("Giant Exons w/ Polymorphic Coding VNTR (%)", labelpad=5)
    ax_a.set_title("A. Long-Read Coding-VNTR Slippage (TRExplorer V2, n = 3,000)", loc="left", fontweight="bold", pad=10)
    ax_a.legend(
        loc="upper center",
        bbox_to_anchor=(0.50, 1.01),
        ncol=3,
        frameon=True,
        facecolor="#F8FAFC",
        edgecolor="#CBD5E1",
        fontsize=6.8,
        columnspacing=0.75,
        handletextpad=0.35,
        borderpad=0.28,
    )
    ax_a.grid(axis="y", linestyle=":", alpha=0.38, zorder=0)

    # =========================================================================
    # PANEL B: Empirical OK-seq Fork Polarity & FUCCI S-Phase Coupling
    # =========================================================================
    sub_ce = df_ok[(df_ok["record_type"] == "Collagen_Exon") & (df_ok["regime_class"] == "Helical_Cassette")].copy()
    c1_ex = sub_ce[sub_ce["gene_symbol"] == "COL1A1"].sort_values("exon_rank")
    c2_ex = sub_ce[sub_ce["gene_symbol"] == "COL1A2"].sort_values("exon_rank")
    c3_ex = sub_ce[sub_ce["gene_symbol"] == "COL3A1"].sort_values("exon_rank")

    ax_b.axhspan(0.0, 0.96, color="#FDEDEC", alpha=0.28, zorder=0)
    ax_b.axhspan(-0.96, 0.0, color="#EBF5FB", alpha=0.32, zorder=0)
    ax_b.axhline(0.0, color="#1E293B", linestyle="--", lw=1.1, zorder=2)
    ax_b.axhline(0.96, color="#CBD5E1", linestyle="-", lw=0.75, zorder=1)
    ax_b.axvline(49.8, color="#CBD5E1", linestyle=":", lw=0.9, ymin=0.05, ymax=0.72, zorder=2)

    ax_b.plot(
        c1_ex["exon_rank"],
        c1_ex["rfd_tx_IMR90"],
        color="#C83E37",
        lw=2.15,
        marker="o",
        ms=3.0,
        label="COL1A1 IMR90 (+0.44, 100% co-dir.)",
        zorder=5,
    )
    ax_b.plot(
        c2_ex["exon_rank"],
        c2_ex["rfd_tx_IMR90"],
        color="#0B4F6C",
        lw=1.85,
        marker="s",
        ms=2.7,
        label="COL1A2 IMR90 (+0.61, 100% co-dir.)",
        zorder=4,
    )
    ax_b.plot(
        c3_ex["exon_rank"],
        c3_ex["rfd_tx_IMR90"],
        color="#117A65",
        lw=1.95,
        marker="^",
        ms=3.0,
        label="COL3A1 IMR90 (-0.20, head-on; p=9.6e-16)",
        zorder=4,
    )
    ax_b.plot(
        c1_ex["exon_rank"],
        c1_ex["rfd_tx_HeLa"],
        color="#64748B",
        lw=1.55,
        linestyle="--",
        label="COL1A1 Silent HeLa (-0.53) / Raji (-0.46)",
        zorder=3,
    )
    ax_b.plot(
        c1_ex["exon_rank"],
        c1_ex["rfd_tx_RPE1"],
        color="#8E44AD",
        lw=1.35,
        linestyle=":",
        label="COL1A1 RPE-1 (-0.02, transitional)",
        zorder=3,
    )

    ax_b.text(
        6.0,
        0.84,
        "Co-Directional (RFD_tx > 0): Sense Strand = Lagging ssDNA",
        fontsize=6.9,
        fontweight="bold",
        color="#991B1B",
    )
    ax_b.text(
        6.0,
        -0.90,
        "Head-On (RFD_tx < 0): Antisense (CCC) = Lagging ssDNA",
        fontsize=6.95,
        fontweight="bold",
        color="#0B4F6C",
    )

    # Dedicated right-side sidebar (x = 50.6..68.5) free of any exon curves (Exons 6..49)
    ax_b.text(
        50.6,
        -0.02,
        "U-2 OS FUCCI\nS-Phase (GSE146773)\n"
        "──────────────\n"
        "Class B (100% CCD+):\n"
        "• UBC:   826.6 TPM\n"
        "• PLEC:   85.8 TPM\n"
        "• MKI67:  35.9 TPM\n"
        "• CENPF:  33.5 TPM\n"
        "• KNL1:   25.4 TPM\n"
        "• SGO2:   19.3 TPM\n\n"
        "Secreted Class C:\n"
        "• MUC5B:  0.01 TPM\n"
        "• DSPP:   0.01 TPM\n"
        "• ACAN:   0.20 TPM\n"
        "• TCHH:   0.24 TPM\n"
        "MWU p = 0.0094",
        fontsize=6.65,
        va="center",
        ha="left",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#FFFBEB", edgecolor="#D97706", alpha=0.96),
        zorder=6,
    )

    ax_b.set_xlim(5.0, 69.5)
    ax_b.set_xticks([10, 20, 30, 40, 49])
    ax_b.set_ylim(-0.98, 1.48)
    ax_b.set_yticks([-0.75, -0.50, -0.25, 0.0, 0.25, 0.50, 0.75])
    ax_b.set_xlabel("Triple-Helical Exon Rank (5' → 3' Transcript Orientation, Exons 6–49)", labelpad=5)
    ax_b.set_ylabel("Transcription-Oriented OK-seq RFD_tx", labelpad=5)
    ax_b.set_title("B. Empirical OK-seq Fork Polarity & FUCCI S-Phase Coupling", loc="left", fontweight="bold", pad=10)
    ax_b.legend(
        loc="upper center",
        bbox_to_anchor=(0.50, 1.005),
        ncol=2,
        frameon=True,
        facecolor="#F8FAFC",
        edgecolor="#CBD5E1",
        fontsize=6.65,
        columnspacing=0.8,
        handletextpad=0.35,
        borderpad=0.26,
        labelspacing=0.22,
    )
    ax_b.grid(axis="y", linestyle=":", alpha=0.35, zorder=0)

    # =========================================================================
    # PANEL C (LEFT - ax_c1): 450-Myr Jawed-Vertebrate Intron Compaction & GGG Floor
    # =========================================================================
    sp_order = [
        ("homo_sapiens", "Human\n(3.10 Gb)"),
        ("mus_musculus", "Mouse\n(2.73 Gb)"),
        ("xenopus_tropicalis", "Xenopus\n(1.45 Gb)"),
        ("danio_rerio", "Zebrafish\n(1.37 Gb)"),
        ("gallus_gallus", "Chicken\n(1.05 Gb)"),
        ("oryzias_latipes", "Medaka\n(0.73 Gb)"),
        ("takifugu_rubripes", "Takifugu\n(0.39 Gb, 8x)"),
    ]
    sub_fib = df_ort[df_ort["sub_family"] == "Fibrillar_Split"]
    sub_net = df_ort[df_ort["sub_family"] == "Network_SingleExon"]

    x_c1 = np.arange(len(sp_order))
    med_2bd, min_2bd, max_med_2bd, fib_ggg, net_ggg = [], [], [], [], []
    for sp_key, _ in sp_order:
        sf = sub_fib[sub_fib["species"] == sp_key]
        sn = sub_net[sub_net["species"] == sp_key]
        typ_spans = 108.0 + sf["median_d_intron_bp"].to_numpy(dtype=float)
        med_2bd.append(float(np.median(typ_spans)))
        min_2bd.append(float(sf["min_2b_plus_d_bp"].min()))
        max_med_2bd.append(float(np.max(typ_spans)))
        fib_ggg.append(float(sf["pct_GGG"].mean()))
        net_ggg.append(float(sn["pct_GGG"].mean()))

    med_2bd_arr = np.array(med_2bd)
    min_2bd_arr = np.array(min_2bd)
    max_2bd_arr = np.array(max_med_2bd)

    ax_c1.axhspan(60, 180, color="#FDEDEC", alpha=0.40, zorder=0)
    ax_c1.axhline(180, color="#991B1B", linestyle="--", lw=1.35, zorder=2)
    ax_c1.text(
        0.05,
        82,
        "Okazaki Co-Exposure Forbidden Zone (2b + d ≤ 180 bp)",
        fontsize=7.2,
        fontweight="bold",
        color="#991B1B",
    )

    ax_c1.fill_between(x_c1, min_2bd_arr, max_2bd_arr, color="#0B4F6C", alpha=0.14, zorder=1)
    l_med = ax_c1.plot(x_c1, med_2bd_arr, color="#0B4F6C", lw=2.2, marker="o", ms=5.2, label="Fibrillar Median 2b + d_intron (bp)", zorder=4)
    l_min = ax_c1.plot(x_c1, min_2bd_arr, color="#117A65", lw=1.7, linestyle="-.", marker="v", ms=4.8, label="Hard Minimum 2b + d_intron (177–191 bp)", zorder=4)

    ax_c1_r = ax_c1.twinx()
    ax_c1_r.spines["top"].set_visible(False)
    l_fggg = ax_c1_r.plot(x_c1, fib_ggg, color="#C83E37", lw=1.85, marker="s", ms=4.6, label="Split Fibrillar % GGG (0.1% in Takifugu)", zorder=5)
    l_nggg = ax_c1_r.plot(x_c1, net_ggg, color="#D97706", lw=1.55, linestyle=":", marker="D", ms=4.4, label="Intronless COL10A1 % GGG (p = 3.1e-4)", zorder=3)

    ax_c1.annotate(
        "Takifugu 8x Compaction Floor:\nmean Λ_exon = 1.07–1.17 > 1\nmin(2b+d) = 178–184 bp\n0 / 265 pairs ≥20-bp MEPS",
        xy=(6.0, min_2bd_arr[6] + 4),
        xytext=(3.55, 455),
        arrowprops=dict(arrowstyle="->", color="#0B4F6C", lw=1.15, connectionstyle="arc3,rad=-0.12"),
        fontsize=7.0,
        fontweight="bold",
        color="#0B4F6C",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#0B4F6C", alpha=0.95),
        zorder=6,
    )

    ax_c1.set_xticks(x_c1)
    ax_c1.set_xticklabels([lbl for _, lbl in sp_order], fontsize=7.5)
    ax_c1.set_xlim(-0.35, 6.35)
    ax_c1.set_ylim(65, 720)
    ax_c1_r.set_ylim(-3.8, 29.5)
    ax_c1_r.set_yticks([0, 5, 10, 15, 20, 25])
    ax_c1.set_ylabel("Helical Contour Span 2b + d_intron (bp)", color="#0B4F6C", labelpad=5)
    ax_c1_r.set_ylabel("Glycine GGG Wobble Usage (%)", color="#991B1B", labelpad=6)
    ax_c1.set_title("C (Left). 450-Myr Vertebrate Intron Compaction & GGG Purge", loc="left", fontweight="bold", pad=10)

    handles_c1 = l_med + l_min + l_fggg + l_nggg
    labels_c1 = [h.get_label() for h in handles_c1]
    ax_c1.legend(
        handles_c1,
        labels_c1,
        loc="upper left",
        bbox_to_anchor=(0.01, 0.995),
        frameon=True,
        facecolor="white",
        edgecolor="#CBD5E1",
        fontsize=6.8,
        borderpad=0.28,
        labelspacing=0.22,
    )
    ax_c1.grid(axis="y", linestyle=":", alpha=0.35, zorder=0)

    # =========================================================================
    # PANEL C (RIGHT - ax_c2): 1.5-Byr UBI4->UBC 228-bp Boundary & Phase Controls
    # =========================================================================
    sub_ub = df_ort[(df_ort["panel_group"] == "3_Polyubiquitin_Sweep") & (df_ort["sub_family"] == "Polyubiquitin")].copy()
    sub_bm = df_ort[df_ort["panel_group"] == "2_Basement_Membrane_ColIV"].copy()

    ax_c2.axhspan(70.0, 118.0, color="#EBF5FB", alpha=0.42, zorder=0)
    ax_c2.axhspan(18.0, 70.0, color="#EAFAF1", alpha=0.40, zorder=0)
    ax_c2.axhline(70.0, color="#1E293B", linestyle="--", lw=1.2, zorder=2)
    ax_c2.axvline(180.0, color="#991B1B", linestyle=":", lw=1.25, zorder=2)

    ax_c2.scatter(
        sub_ub["max_domain_b_bp"],
        sub_ub["offdiag_180bp_max_I_seq_pct"],
        s=68,
        color="#6C3483",
        marker="^",
        edgecolors="white",
        lw=0.7,
        zorder=5,
        label="1.5-Byr Polyubiquitin (10/10 at L_unit = 228 bp > L_c)",
    )
    ax_c2.scatter(
        sub_net["modal_or_max_b_bp"],
        sub_net["offdiag_180bp_max_I_seq_pct"],
        s=54,
        color="#117A65",
        marker="D",
        edgecolors="white",
        lw=0.6,
        zorder=4,
        label="Vertebrate COL10A1 Exon 3 (7/7 w/ 8 Interruptions)",
    )

    dm_bm = sub_bm[sub_bm["species"] == "drosophila_melanogaster"]
    hs_bm = sub_bm[sub_bm["species"] == "homo_sapiens"]
    ax_c2.scatter(
        dm_bm["max_domain_b_bp"],
        dm_bm["offdiag_180bp_max_I_seq_pct"],
        s=70,
        color="#0B4F6C",
        marker="s",
        edgecolors="white",
        lw=0.7,
        zorder=5,
        label="Drosophila Col IV Giant Exons (vkg 22, Cg25C 16 imp.)",
    )
    ax_c2.scatter(
        hs_bm["max_domain_b_bp"],
        hs_bm["offdiag_180bp_max_I_seq_pct"],
        s=58,
        color="#2E86AB",
        marker="o",
        edgecolors="white",
        lw=0.7,
        zorder=4,
        label="Human COL4A1/COL4A2 (52/47 Exons, 21–23 imp.)",
    )

    # Disjoint data-coordinate callouts with crisp leader lines (zero collisions)
    ub_BySp = sub_ub.set_index("species")
    ub_placements = [
        ("gallus_gallus", "Chicken UBB (690 bp, 3x)", (195, 105.0), "left"),
        ("caenorhabditis_elegans", "C. elegans ubq-1 (684 bp, 88%)", (190, 81.5), "left"),
        ("takifugu_rubripes", "Takifugu ubc (991 bp, 95%)", (190, 91.0), "left"),
        ("saccharomyces_cerevisiae", "Yeast UBI4 (1,146 bp, 5x)", (670, 112.0), "center"),
        ("danio_rerio", "Zebrafish ubc (1,602 bp)", (1420, 82.0), "center"),
        ("homo_sapiens", "Human UBC (2,058 bp, 9x)", (2150, 111.5), "center"),
        ("drosophila_melanogaster", "Fly Ubi-p63E (2,292 bp, 10x)", (3300, 91.5), "center"),
        ("xenopus_tropicalis", "Xenopus ubc (3,198 bp, 14x)", (4200, 106.5), "center"),
    ]
    for sp, lbl, (tx, ty), ha in ub_placements:
        r = ub_BySp.loc[sp]
        ax_c2.annotate(
            lbl,
            xy=(float(r["max_domain_b_bp"]), float(r["offdiag_180bp_max_I_seq_pct"])),
            xytext=(tx, ty),
            ha=ha,
            va="center",
            fontsize=6.65,
            fontweight="bold",
            color="#5B2C6F",
            arrowprops=dict(arrowstyle="-", color="#A569BD", lw=0.75, shrinkA=2, shrinkB=3),
        )

    ax_c2.annotate(
        "7 Vertebrate COL10A1\n(1,371–1,389 bp, 8 imp.,\n57.2%–62.2% < I_MEPS)",
        xy=(1380, 60.6),
        xytext=(380, 56.5),
        ha="center",
        va="center",
        fontsize=6.7,
        fontweight="bold",
        color="#117A65",
        arrowprops=dict(arrowstyle="->", color="#117A65", lw=0.85),
    )

    dm_vkg = dm_bm[dm_bm["symbol"] == "vkg"].iloc[0]
    dm_cg = dm_bm[dm_bm["symbol"] != "vkg"].iloc[0]
    ax_c2.annotate(
        "Fly Cg25C (1,451 bp,\n16 imp., 57.8%)",
        xy=(float(dm_cg["max_domain_b_bp"]), float(dm_cg["offdiag_180bp_max_I_seq_pct"])),
        xytext=(1650, 44.5),
        ha="center",
        va="center",
        fontsize=6.7,
        fontweight="bold",
        color="#0B4F6C",
        arrowprops=dict(arrowstyle="->", color="#0B4F6C", lw=0.8),
    )
    ax_c2.annotate(
        "Fly vkg (2,611 bp,\n22 imp., 54.4%)",
        xy=(float(dm_vkg["max_domain_b_bp"]), float(dm_vkg["offdiag_180bp_max_I_seq_pct"])),
        xytext=(3850, 60.5),
        ha="center",
        va="center",
        fontsize=6.7,
        fontweight="bold",
        color="#0B4F6C",
        arrowprops=dict(arrowstyle="->", color="#0B4F6C", lw=0.8),
    )
    ax_c2.annotate(
        "Human COL4A1/4A2\n(213–287 bp, 32–35%)",
        xy=(287, 35.0),
        xytext=(530, 42.0),
        ha="center",
        va="center",
        fontsize=6.65,
        color="#1B5E7A",
        arrowprops=dict(arrowstyle="->", color="#2E86AB", lw=0.75),
    )

    ax_c2.text(
        192,
        71.6,
        "I_MEPS = 70% (Survived Above ONLY via L_unit = 228 bp > L_c)",
        fontsize=6.75,
        fontweight="bold",
        color="#1E293B",
    )

    ax_c2.set_xscale("log")
    ax_c2.set_xlim(140, 6800)
    ax_c2.set_xticks([180, 500, 1000, 2000, 4000])
    ax_c2.set_xticklabels(["180\n(L_c)", "500", "1,000", "2,000", "4,000"])
    ax_c2.minorticks_off()
    ax_c2.set_ylim(18, 118)
    ax_c2.set_yticks([30, 50, 70, 90, 100])
    ax_c2.set_xlabel("Longest Uninterrupted Coding Exon Length b (bp, log scale)", labelpad=5)
    ax_c2.set_ylabel("Peak 180-bp Off-Diagonal Identity I_seq^max (%)", labelpad=5)
    ax_c2.set_title("C (Right). 1.5-Byr Polyubiquitin (228 bp) & Phase Controls", loc="left", fontweight="bold", pad=10)
    ax_c2.legend(
        loc="lower left",
        bbox_to_anchor=(0.01, 0.01),
        frameon=True,
        facecolor="white",
        edgecolor="#CBD5E1",
        fontsize=6.65,
        borderpad=0.26,
        labelspacing=0.20,
    )
    ax_c2.grid(axis="both", linestyle=":", alpha=0.35, zorder=0)

    fig.savefig(OUT_PDF, bbox_inches="tight", pad_inches=0.22)
    fig.savefig(OUT_PNG, dpi=350, bbox_inches="tight", pad_inches=0.22)
    plt.close(fig)
    print(f"[DONE] Saved {OUT_PDF} ({OUT_PDF.stat().st_size:,} B) and {OUT_PNG} ({OUT_PNG.stat().st_size:,} B)", flush=True)


if __name__ == "__main__":
    main()
