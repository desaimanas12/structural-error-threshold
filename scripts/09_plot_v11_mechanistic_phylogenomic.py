#!/usr/bin/env python3
"""
09_plot_v11_mechanistic_phylogenomic.py
=======================================
Publication-grade multi-panel Figure 6 (figsize=(13.5, 9.2), dpi=350,
bbox_inches="tight", pad_inches=0.22) with Matplotlib mathtext symbols, collision-aware
automatic label placement, and a programmatic zero-overlap assertion:

  - figures/fig6_mechanistic_and_phylogenomic_validation.pdf
  - figures/fig6_mechanistic_and_phylogenomic_validation.png

Panels:
  A  TRExplorer V2 long-read coding-VNTR polymorphism across giant-exon classes (n = 3,000).
  B  Human OK-seq transcription-oriented fork polarity across COL1A1 / COL1A2 / COL3A1
     helical exons, with a dedicated side table of U-2 OS FUCCI S-phase TPM and HPA
     spermatogonia nCPM (no overlap with any data trace).
  C (left)   450-Myr vertebrate fibrillar-collagen contour span 2b + d_intron (top) and
             micro-exon GGG usage (bottom) from human to ~8x compacted Takifugu.
  C (right)  1.5-Byr polyubiquitin exons (L_unit = 228 bp) vs. phase-interrupted
             Col IV / COL10A1 controls.
"""

from __future__ import annotations

import itertools
from pathlib import Path
from typing import List, Optional, Sequence, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.text as mtext
from matplotlib.collections import PathCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.transforms import Bbox
import numpy as np
import pandas as pd
from scipy import stats

WORKSPACE = Path(__file__).resolve().parent.parent
DATA_DIR = WORKSPACE / "data"
FIG_DIR = WORKSPACE / "figures"

VNTR_CSV = DATA_DIR / "table4_trexplorer_giant_exon_vntrs.csv"
OKSEQ_CSV = DATA_DIR / "okseq_fucci_benchmark.csv"
ORTHO_CSV = DATA_DIR / "table5_multispecies_ortholog_benchmark.csv"
GERM_CSV = DATA_DIR / "uniprot_germline_sensitivity.csv"

OUT_PDF = FIG_DIR / "fig6_mechanistic_and_phylogenomic_validation.pdf"
OUT_PNG = FIG_DIR / "fig6_mechanistic_and_phylogenomic_validation.png"

PAD_PX = 1.5


# ---------------------------------------------------------------------------
# Geometry helpers
# ---------------------------------------------------------------------------

def text_bbox(t: mtext.Text, renderer) -> Bbox:
    """Text-only display bbox (excludes annotation arrows); includes bbox patch if present."""
    if isinstance(t, mtext.Annotation):
        t.update_positions(renderer)
    bb = mtext.Text.get_window_extent(t, renderer)
    patch = t.get_bbox_patch()
    if patch is not None:
        bb = Bbox.union([bb, patch.get_window_extent(renderer)])
    return bb


def expand(bb: Bbox, px: float) -> Bbox:
    return Bbox.from_extents(bb.x0 - px, bb.y0 - px, bb.x1 + px, bb.y1 + px)


def data_obstacles(ax: plt.Axes, renderer, skip: Sequence = ()) -> List[Bbox]:
    """Display-space boxes for every data marker, densely sampled line vertex, and bar."""
    obs: List[Bbox] = []
    for ln in ax.get_lines():
        if ln in skip or not ln.get_visible():
            continue
        xy = ln.get_transform().transform(np.column_stack(ln.get_data(orig=False)).astype(float))
        xy = xy[np.all(np.isfinite(xy), axis=1)]
        if len(xy) == 0:
            continue
        ms = (ln.get_markersize() * renderer.points_to_pixels(1.0)) / 2.0 if ln.get_marker() not in (None, "None", "", " ") else 0.0
        r = max(ms, ln.get_linewidth() * renderer.points_to_pixels(1.0) / 2.0) + 0.5
        pts = [xy[0]]
        for a, b in zip(xy[:-1], xy[1:]):
            n = int(max(1, np.hypot(*(b - a)) // 3))
            pts.extend(a + (b - a) * k / n for k in range(1, n + 1))
        for x, y in pts:
            obs.append(Bbox.from_extents(x - r, y - r, x + r, y + r))
    for coll in ax.collections:
        if not isinstance(coll, PathCollection) or coll in skip:
            continue
        offs = coll.get_offset_transform().transform(coll.get_offsets())
        sizes = coll.get_sizes()
        for i, (x, y) in enumerate(offs):
            s = sizes[i % len(sizes)] if len(sizes) else 36.0
            r = np.sqrt(s) * renderer.points_to_pixels(1.0) / 2.0 + 0.5
            obs.append(Bbox.from_extents(x - r, y - r, x + r, y + r))
    for p in ax.patches:
        # Background shading (axhspan/axvspan, zorder 0) is not a data obstacle; bars are (zorder >= 1)
        if isinstance(p, Rectangle) and p not in skip and p.get_height() > 0 and p.get_zorder() >= 1:
            obs.append(p.get_window_extent(renderer))
    return obs


def overlaps(bb: Bbox, others: Sequence[Bbox], pad: float = PAD_PX) -> bool:
    e = expand(bb, pad)
    return any(e.overlaps(o) for o in others)


def segment_points(p0: np.ndarray, p1: np.ndarray, step: float = 2.0) -> np.ndarray:
    n = int(max(2, np.hypot(*(p1 - p0)) // step))
    return np.array([p0 + (p1 - p0) * k / n for k in range(n + 1)])


def leader_endpoint(xy_disp: np.ndarray, bb: Bbox) -> np.ndarray:
    """Closest point on the text bbox to the anchored data point (where the leader line ends)."""
    return np.array([min(max(xy_disp[0], bb.x0), bb.x1), min(max(xy_disp[1], bb.y0), bb.y1)])


def place_label(
    ax: plt.Axes,
    renderer,
    xy: Tuple[float, float],
    text: str,
    candidates: Sequence[Tuple[float, float]],
    placed: List[Bbox],
    obstacles: List[Bbox],
    segments: Optional[List[np.ndarray]] = None,
    **kw,
) -> mtext.Annotation:
    """Greedy collision-free placement: first candidate offset (points) whose text bbox stays
    inside the axes, clears every placed label, data marker, and existing leader line, and whose
    own leader line crosses no other label or foreign marker."""
    segments = segments if segments is not None else []
    ax_bb = ax.get_window_extent(renderer)
    ax_inner = Bbox.from_extents(ax_bb.x0 + 3, ax_bb.y0 + 3, ax_bb.x1 - 3, ax_bb.y1 - 3)
    xy_disp = ax.transData.transform(xy)
    own_r = 6.0
    foreign = [o for o in obstacles if not (o.x0 - own_r <= xy_disp[0] <= o.x1 + own_r and o.y0 - own_r <= xy_disp[1] <= o.y1 + own_r)]
    for dx, dy in candidates:
        ha = "left" if dx > 4 else ("right" if dx < -4 else "center")
        ann = ax.annotate(
            text,
            xy,
            xytext=(dx, dy),
            textcoords="offset points",
            ha=ha,
            va="center",
            arrowprops=dict(arrowstyle="-", lw=0.7, color=kw.get("color", "#333333"), shrinkA=1.5, shrinkB=3.0),
            **kw,
        )
        bb = text_bbox(ann, renderer)
        inside = ax_inner.containsx(bb.x0) and ax_inner.containsx(bb.x1) and ax_inner.containsy(bb.y0) and ax_inner.containsy(bb.y1)
        ok = inside and not overlaps(bb, placed) and not overlaps(bb, obstacles)
        if ok:
            eb = expand(bb, PAD_PX)
            for seg in segments:
                if np.any((seg[:, 0] >= eb.x0) & (seg[:, 0] <= eb.x1) & (seg[:, 1] >= eb.y0) & (seg[:, 1] <= eb.y1)):
                    ok = False
                    break
        if ok:
            seg = segment_points(xy_disp, leader_endpoint(xy_disp, bb))
            trimmed = seg[np.hypot(seg[:, 0] - xy_disp[0], seg[:, 1] - xy_disp[1]) > own_r]
            for pb in placed + foreign:
                e = expand(pb, 0.5)
                if len(trimmed) and np.any((trimmed[:, 0] >= e.x0) & (trimmed[:, 0] <= e.x1) & (trimmed[:, 1] >= e.y0) & (trimmed[:, 1] <= e.y1)):
                    ok = False
                    break
            if ok and len(trimmed):
                for seg_o in segments:
                    if len(seg_o) and np.min(np.hypot(trimmed[:, None, 0] - seg_o[None, :, 0], trimmed[:, None, 1] - seg_o[None, :, 1])) < 2.0:
                        ok = False
                        break
        if ok:
            # Pin the rendered leader to start at the exact bbox point used by the collision model
            # (Matplotlib otherwise starts it at the text centre, relpos=(0.5, 0.5), which can make
            # the drawn line cross neighbouring labels that the model considered clear).
            end = leader_endpoint(xy_disp, bb)
            relpos = ((end[0] - bb.x0) / max(bb.width, 1e-9), (end[1] - bb.y0) / max(bb.height, 1e-9))
            ann.remove()
            ann = ax.annotate(
                text,
                xy,
                xytext=(dx, dy),
                textcoords="offset points",
                ha=ha,
                va="center",
                arrowprops=dict(arrowstyle="-", lw=0.7, color=kw.get("color", "#333333"), shrinkA=1.5, shrinkB=3.0,
                                relpos=relpos),
                **kw,
            )
            placed.append(bb)
            segments.append(trimmed)
            return ann
        ann.remove()
    raise RuntimeError(f"ABORT: no collision-free placement found for label '{text}'")


def ring_candidates() -> List[Tuple[float, float]]:
    """Dense grid of offsets (points), nearest first, preferring vertical displacement."""
    out = [(float(dx), float(dy)) for dx in range(-170, 171, 10) for dy in range(-120, 121, 6) if abs(dy) >= 10 or abs(dx) >= 20]
    out.sort(key=lambda d: (np.hypot(d[0] / 1.8, d[1]), abs(d[0])))
    return out


# ---------------------------------------------------------------------------
# Figure
# ---------------------------------------------------------------------------

def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    df_vntr = pd.read_csv(VNTR_CSV)
    df_ok = pd.read_csv(OKSEQ_CSV)
    df_ort = pd.read_csv(ORTHO_CSV)
    df_g = pd.read_csv(GERM_CSV)

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "mathtext.fontset": "dejavusans",
        "font.size": 8.6,
        "axes.titlesize": 9.4,
        "axes.labelsize": 8.9,
        "xtick.labelsize": 7.9,
        "ytick.labelsize": 8.0,
        "legend.fontsize": 7.0,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.9,
    })

    fig = plt.figure(figsize=(13.5, 9.2))
    fig.patch.set_facecolor("white")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.0, 1.06], width_ratios=[1.0, 1.10], hspace=0.42, wspace=0.24)
    ax_a = fig.add_subplot(gs[0, 0])
    gs_b = gs[0, 1].subgridspec(1, 2, width_ratios=[2.75, 1.0], wspace=0.04)
    ax_b = fig.add_subplot(gs_b[0, 0])
    ax_bt = fig.add_subplot(gs_b[0, 1])
    gs_c = gs[1, 0].subgridspec(2, 1, height_ratios=[1.75, 1.0], hspace=0.10)
    ax_c1 = fig.add_subplot(gs_c[0, 0])
    ax_c1g = fig.add_subplot(gs_c[1, 0], sharex=ax_c1)
    ax_c2 = fig.add_subplot(gs[1, 1])

    # ======================= PANEL A =======================
    groups = [
        ("Class A\n(n=2,457)", df_vntr[df_vntr["regime_class"] == "Class A"]),
        ("Class B\n(n=28)", df_vntr[df_vntr["regime_class"] == "Class B"]),
        ("Class C All\n(n=515)", df_vntr[df_vntr["regime_class"] == "Class C"]),
        ("Class C non-ZNF\n(n=169)", df_vntr[(df_vntr["regime_class"] == "Class C") & (~df_vntr["is_znf346"])]),
    ]
    x_a = np.arange(len(groups))
    bw = 0.26
    series = [
        ("HPRC256 HiFi (N = 256)", "#0B4F6C", [100.0 * g["has_hprc_poly_vntr"].mean() for _, g in groups]),
        ("AoU1027 HiFi (N = 1,027)", "#2E86AB", [100.0 * (g["aou_vntr_count"] > 0).mean() for _, g in groups]),
        ("TRGT + T2T/Vamos catalog", "#C83E37", [100.0 * g["has_t2t_or_hifi_poly_vntr"].mean() for _, g in groups]),
    ]
    for k, (lbl, col, vals) in enumerate(series):
        bars = ax_a.bar(x_a + (k - 1) * bw, vals, width=bw, color=col, edgecolor="white", lw=0.6, label=lbl, zorder=3)
        for gi, rect in enumerate(bars):
            v = rect.get_height()
            lift = 1.0
            ax_a.text(rect.get_x() + rect.get_width() / 2, v + lift, f"{v:.1f}%", ha="center", va="bottom",
                      fontsize=6.3, fontweight="bold", color=col, rotation=90)

    def bracket(x1: float, x2: float, y: float, txt: str, col: str) -> None:
        ax_a.plot([x1, x1, x2, x2], [y, y + 2.4, y + 2.4, y], lw=1.0, color=col, clip_on=False)
        ax_a.text((x1 + x2) / 2, y + 3.2, txt, ha="center", va="bottom", fontsize=6.9, fontweight="bold", color=col)

    bracket(-bw, 3 - bw, 80.0, "HPRC256 non-ZNF C vs. A: OR = 52.2, $p = 7.5\\times10^{-39}$", "#0B4F6C")
    bracket(bw, 3 + bw, 92.0, "Long-read catalog: OR = 72.4, $p = 1.7\\times10^{-112}$", "#991B1B")
    ax_a.text(
        0.02, 0.63,
        "Flagship HPRC256 coding VNTRs\n"
        "ACAN: 22 alleles ($\\Delta L$ = 1,311 bp)\n"
        "TCHH: 17 alleles ($\\Delta L$ = 306 bp)\n"
        "MUC20: 13 alleles ($\\Delta L$ = 969 bp)\n"
        "Giant collagens: 0 / 6\n"
        "Class B sub-180-bp VNTRs: 0 / 28\n"
        "TenK10K short-read dropout: 44.9%",
        transform=ax_a.transAxes, fontsize=6.8, va="top", ha="left",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#F8FAFC", edgecolor="#CBD5E1"),
    )
    ax_a.set_xticks(x_a)
    ax_a.set_xticklabels([g[0] for g in groups])
    ax_a.set_xlim(-0.55, 3.55)
    ax_a.set_ylim(0, 122)
    ax_a.set_yticks([0, 20, 40, 60, 80])
    ax_a.set_ylabel("Giant exons with polymorphic coding VNTR (%)")
    ax_a.set_title("A. Long-read coding-VNTR slippage (TRExplorer V2, n = 3,000)", loc="left", fontweight="bold", pad=8)
    ax_a.legend(loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=3, frameon=True, facecolor="#F8FAFC",
                edgecolor="#CBD5E1", fontsize=6.6, columnspacing=0.8, handletextpad=0.35, borderpad=0.3)
    ax_a.grid(axis="y", linestyle=":", alpha=0.35, zorder=0)

    # ======================= PANEL B =======================
    ce = df_ok[(df_ok["record_type"] == "Collagen_Exon") & (df_ok["regime_class"] == "Helical_Cassette")]
    c1 = ce[ce["gene_symbol"] == "COL1A1"].sort_values("exon_rank")
    c2 = ce[ce["gene_symbol"] == "COL1A2"].sort_values("exon_rank")
    c3 = ce[ce["gene_symbol"] == "COL3A1"].sort_values("exon_rank")
    p13 = stats.mannwhitneyu(c1["rfd_tx_IMR90"], c3["rfd_tx_IMR90"], alternative="two-sided").pvalue

    ax_b.axhspan(0.0, 1.0, color="#FDEDEC", alpha=0.30, zorder=0)
    ax_b.axhspan(-1.0, 0.0, color="#EBF5FB", alpha=0.34, zorder=0)
    ax_b.axhline(0.0, color="#1E293B", linestyle="--", lw=1.0, zorder=2)
    ax_b.plot(c1["exon_rank"], c1["rfd_tx_IMR90"], color="#C83E37", lw=2.0, marker="o", ms=2.8,
              label=f"COL1A1, IMR90 (mean {c1['rfd_tx_IMR90'].mean():+.2f})", zorder=5)
    ax_b.plot(c2["exon_rank"], c2["rfd_tx_IMR90"], color="#0B4F6C", lw=1.7, marker="s", ms=2.5,
              label=f"COL1A2, IMR90 ({c2['rfd_tx_IMR90'].mean():+.2f})", zorder=4)
    ax_b.plot(c3["exon_rank"], c3["rfd_tx_IMR90"], color="#117A65", lw=1.8, marker="^", ms=2.8,
              label=f"COL3A1, IMR90 ({c3['rfd_tx_IMR90'].mean():+.2f})", zorder=4)
    ax_b.plot(c1["exon_rank"], c1["rfd_tx_HeLa"], color="#64748B", lw=1.4, linestyle="--",
              label=f"COL1A1, HeLa ({c1['rfd_tx_HeLa'].mean():+.2f})", zorder=3)
    ax_b.plot(c1["exon_rank"], c1["rfd_tx_RPE1"], color="#8E44AD", lw=1.25, linestyle=":",
              label=f"COL1A1, RPE-1 ({c1['rfd_tx_RPE1'].mean():+.2f})", zorder=3)
    ax_b.text(6.0, 0.86, r"Co-directional ($\mathrm{RFD}_{\mathrm{tx}} > 0$): sense strand lagging", fontsize=6.8,
              fontweight="bold", color="#991B1B", va="center")
    ax_b.text(6.0, -0.90, r"Head-on ($\mathrm{RFD}_{\mathrm{tx}} < 0$): antisense strand lagging", fontsize=6.8,
              fontweight="bold", color="#0B4F6C", va="center")
    ax_b.set_xlim(5.0, 50.0)
    ax_b.set_xticks([10, 20, 30, 40, 49])
    ax_b.set_ylim(-1.0, 1.62)
    ax_b.set_yticks([-0.75, -0.5, -0.25, 0.0, 0.25, 0.5, 0.75])
    ax_b.set_xlabel("Triple-helical exon rank (5' to 3', exons 6-49)")
    ax_b.set_ylabel(r"OK-seq $\mathrm{RFD}_{\mathrm{tx}}$ (transcription-oriented)")
    ax_b.set_title("B. OK-seq fork polarity, S-phase and germline expression", loc="left", fontweight="bold", pad=8)
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.5, 1.0), ncol=2, frameon=True, facecolor="#F8FAFC",
                edgecolor="#CBD5E1", fontsize=6.3, columnspacing=0.7, handletextpad=0.3, borderpad=0.25, labelspacing=0.2)
    ax_b.grid(axis="y", linestyle=":", alpha=0.35, zorder=0)

    # Side table: U-2 OS FUCCI S-phase TPM and HPA spermatogonia nCPM
    ax_bt.axis("off")
    gb = df_g.drop_duplicates(["gene_symbol"])
    gidx = gb.set_index("gene_symbol")

    def row(g: str) -> str:
        r = gidx.loc[g]
        return f"{g:<6s}{r['u2os_sphase_tpm']:>7.1f}{r['ncpm_spermatogonia_max']:>7.1f}"

    cb = df_g[df_g["regime_class"] == "Class B"]
    cnz = df_g[(df_g["regime_class"] == "Class C") & (~df_g["is_znf"].astype(bool))]
    p_fucci = stats.mannwhitneyu(cb["u2os_sphase_tpm"].dropna(), cnz["u2os_sphase_tpm"].dropna(), alternative="two-sided").pvalue
    p_spg = stats.mannwhitneyu(cb["ncpm_spermatogonia_max"].dropna(), cnz["ncpm_spermatogonia_max"].dropna(), alternative="two-sided").pvalue
    table_txt = "\n".join(
        ["Gene   S-ph   SPG", "       TPM   nCPM", "Class B"]
        + [row(g) for g in ["UBC", "PLEC", "MKI67", "CENPF", "KNL1", "SGO2"]]
        + ["", "Class C (secreted)"]
        + [row(g) for g in ["MUC5B", "DSPP", "ACAN", "TCHH", "HRNR"]]
    )
    ax_bt.text(0.04, 0.985, "U-2 OS FUCCI S-phase\n& HPA spermatogonia", transform=ax_bt.transAxes, ha="left", va="top",
               fontsize=6.8, fontweight="bold", color="#7C2D12")
    ax_bt.text(0.04, 0.875, table_txt, transform=ax_bt.transAxes, ha="left", va="top", fontsize=6.2, family="monospace",
               bbox=dict(boxstyle="round,pad=0.35", facecolor="#FFFBEB", edgecolor="#D97706"))
    ax_bt.text(0.04, 0.02, f"COL1A1 vs. COL3A1 RFD\n(IMR90) $p$ = {p13:.1e}\n\nB vs. non-ZNF C\nS-phase $p$ = {p_fucci:.3f}\nSPG $p$ = {p_spg:.3f}",
               transform=ax_bt.transAxes, ha="left", va="bottom", fontsize=6.4, color="#7C2D12")

    # ======================= PANEL C (LEFT) =======================
    sp_order = [
        ("homo_sapiens", "Human\n3.10 Gb"), ("mus_musculus", "Mouse\n2.73 Gb"), ("xenopus_tropicalis", "Xenopus\n1.45 Gb"),
        ("danio_rerio", "Zebrafish\n1.37 Gb"), ("gallus_gallus", "Chicken\n1.05 Gb"), ("oryzias_latipes", "Medaka\n0.73 Gb"),
        ("takifugu_rubripes", "Takifugu\n0.39 Gb"),
    ]
    fib = df_ort[df_ort["sub_family"] == "Fibrillar_Split"]
    net = df_ort[df_ort["sub_family"] == "Network_SingleExon"]
    xs = np.arange(len(sp_order))
    med_span, min_span, hi_span, fib_ggg, net_ggg = [], [], [], [], []
    for sp, _ in sp_order:
        f = fib[fib["species"] == sp]
        spans = 108.0 + f["median_d_intron_bp"].to_numpy(dtype=float)
        med_span.append(float(np.median(spans)))
        hi_span.append(float(spans.max()))
        min_span.append(float(f["min_2b_plus_d_bp"].min()))
        fib_ggg.append(float(f["pct_GGG"].mean()))
        net_ggg.append(float(net[net["species"] == sp]["pct_GGG"].mean()))
    tak_lam = fib[fib["species"] == "takifugu_rubripes"]["mean_lambda_exon"]
    tak_min = fib[fib["species"] == "takifugu_rubripes"]["min_2b_plus_d_bp"]

    ax_c1.axhspan(60, 180, color="#FDEDEC", alpha=0.45, zorder=0)
    ax_c1.axhline(180, color="#991B1B", linestyle="--", lw=1.25, zorder=2)
    ax_c1.fill_between(xs, min_span, hi_span, color="#0B4F6C", alpha=0.12, zorder=1, label="Range across paralogs")
    ax_c1.plot(xs, med_span, color="#0B4F6C", lw=2.0, marker="o", ms=4.8, label=r"Median $2b + d_{\mathrm{intron}}$", zorder=4)
    ax_c1.plot(xs, min_span, color="#117A65", lw=1.5, linestyle="-.", marker="v", ms=4.6,
               label=f"Minimum $2b + d_{{\\mathrm{{intron}}}}$ ({int(min(min_span))}-{int(max(min_span))} bp)", zorder=4)
    ax_c1.text(0.02, 0.055, r"Okazaki co-exposure zone ($2b + d_{\mathrm{intron}} \leq L_c = 180$ bp)",
               transform=ax_c1.transAxes, fontsize=6.7, fontweight="bold", color="#991B1B", va="bottom")
    ax_c1.text(
        0.985, 0.955,
        "Takifugu (~8x compacted genome)\n"
        f"mean $\\Lambda_{{\\mathrm{{exon}}}}$ = {tak_lam.min():.2f}-{tak_lam.max():.2f} > 1\n"
        f"min $2b + d_{{\\mathrm{{intron}}}}$ = {int(tak_min.min())}-{int(tak_min.max())} bp\n"
        r"0 adjacent pairs with $\geq$20-bp MEPS seed",
        transform=ax_c1.transAxes, ha="right", va="top", fontsize=6.7, color="#0B4F6C", fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#0B4F6C"),
    )
    ax_c1.set_ylim(60, 830)
    ax_c1.set_yticks([180, 300, 450, 600])
    ax_c1.set_ylabel(r"$2b + d_{\mathrm{intron}}$ (bp)", color="#0B4F6C")
    ax_c1.set_title("C (left). 450-Myr vertebrate intron compaction and GGG purge", loc="left", fontweight="bold", pad=8)
    ax_c1.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.5, borderpad=0.28, labelspacing=0.2)
    ax_c1.grid(axis="y", linestyle=":", alpha=0.35, zorder=0)
    plt.setp(ax_c1.get_xticklabels(), visible=False)

    ax_c1g.plot(xs, fib_ggg, color="#C83E37", lw=1.8, marker="s", ms=4.2, label="Split fibrillar collagens")
    ax_c1g.plot(xs, net_ggg, color="#D97706", lw=1.5, linestyle=":", marker="D", ms=4.0, label="Single-exon COL10A1")
    ax_c1g.set_ylim(-2.0, 30.0)
    ax_c1g.set_yticks([0, 10, 20])
    ax_c1g.set_ylabel("GGG (% of Gly)", color="#991B1B")
    ax_c1g.set_xticks(xs)
    ax_c1g.set_xticklabels([lbl for _, lbl in sp_order], fontsize=7.3)
    ax_c1g.set_xlim(-0.35, 6.35)
    p_ggg = stats.mannwhitneyu(fib["pct_GGG"], net["pct_GGG"], alternative="two-sided").pvalue
    ax_c1g.legend(loc="upper right", ncol=2, frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.4,
                  borderpad=0.25, columnspacing=0.8, title=None)
    ax_c1g.text(0.015, 0.93, f"MWU $p$ = {p_ggg:.1e}", transform=ax_c1g.transAxes, fontsize=6.4, va="top", color="#7C2D12")
    ax_c1g.grid(axis="y", linestyle=":", alpha=0.35, zorder=0)

    # ======================= PANEL C (RIGHT) =======================
    ub = df_ort[(df_ort["panel_group"] == "3_Polyubiquitin_Sweep") & (df_ort["sub_family"] == "Polyubiquitin")]
    bm = df_ort[df_ort["panel_group"] == "2_Basement_Membrane_ColIV"]
    ax_c2.axhspan(70.0, 136.0, color="#EBF5FB", alpha=0.42, zorder=0)
    ax_c2.axhspan(14.0, 70.0, color="#EAFAF1", alpha=0.40, zorder=0)
    ax_c2.axhline(70.0, color="#1E293B", linestyle="--", lw=1.1, zorder=2)
    ax_c2.axvline(180.0, color="#991B1B", linestyle=":", lw=1.2, zorder=2)
    ax_c2.scatter(ub["max_domain_b_bp"], ub["offdiag_180bp_max_I_seq_pct"], s=56, color="#6C3483", marker="^",
                  edgecolors="white", lw=0.6, zorder=5, label=r"Polyubiquitin, 10 species ($L_{\mathrm{unit}}$ = 228 bp)")
    ax_c2.scatter(net["modal_or_max_b_bp"], net["offdiag_180bp_max_I_seq_pct"], s=46, color="#117A65", marker="D",
                  edgecolors="white", lw=0.5, zorder=4, label="Vertebrate COL10A1 exon 3 (8 interruptions)")
    dm = bm[bm["species"] == "drosophila_melanogaster"]
    hs = bm[bm["species"] == "homo_sapiens"]
    ax_c2.scatter(dm["max_domain_b_bp"], dm["offdiag_180bp_max_I_seq_pct"], s=58, color="#0B4F6C", marker="s",
                  edgecolors="white", lw=0.6, zorder=5, label="Drosophila Col IV (vkg, Cg25C)")
    ax_c2.scatter(hs["max_domain_b_bp"], hs["offdiag_180bp_max_I_seq_pct"], s=48, color="#2E86AB", marker="o",
                  edgecolors="white", lw=0.6, zorder=4, label="Human COL4A1 / COL4A2")
    ax_c2.set_xscale("log")
    ax_c2.set_xlim(140, 6000)
    ax_c2.set_xticks([180, 500, 1000, 2000, 4000])
    ax_c2.set_xticklabels(["180\n($L_c$)", "500", "1,000", "2,000", "4,000"])
    ax_c2.minorticks_off()
    ax_c2.set_ylim(14, 136)
    ax_c2.set_yticks([30, 50, 70, 90, 100])
    ax_c2.set_xlabel(r"Longest uninterrupted coding exon $b$ (bp, log scale)")
    ax_c2.set_ylabel(r"Peak 180-bp off-diagonal identity $I_{\mathrm{seq}}^{\max}$ (%)")
    ax_c2.set_title("C (right). 1.5-Byr polyubiquitin (228 bp) and phase controls", loc="left", fontweight="bold", pad=8)
    leg_c2 = ax_c2.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=6.4,
                          borderpad=0.25, labelspacing=0.2)
    ax_c2.text(198, 71.4, r"$I_{\mathrm{MEPS}}$ = 70%", fontsize=6.7, fontweight="bold", color="#1E293B", va="bottom", ha="left")
    ax_c2.grid(axis="both", linestyle=":", alpha=0.32, zorder=0)

    # ---------------- Collision-aware labels (Panel C right) ----------------
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    placed: List[Bbox] = []
    for t in ax_c2.texts:
        placed.append(text_bbox(t, renderer))
    placed.append(leg_c2.get_window_extent(renderer))
    obstacles = data_obstacles(ax_c2, renderer)

    ub_names = {
        "saccharomyces_cerevisiae": "Yeast UBI4", "caenorhabditis_elegans": "C. elegans ubq-1",
        "drosophila_melanogaster": "Fly Ubi-p63E", "danio_rerio": "Zebrafish ubc", "oryzias_latipes": "Medaka ubb",
        "takifugu_rubripes": "Takifugu ubc", "gallus_gallus": "Chicken UBB", "xenopus_tropicalis": "Xenopus ubc",
        "mus_musculus": "Mouse Ubc", "homo_sapiens": "Human UBC",
    }
    cands = ring_candidates()
    # Collect every label request, then search deterministic orderings until all fit collision-free
    requests: List[Tuple[Tuple[float, float], str, dict]] = []
    for _, r in ub.iterrows():
        requests.append(((float(r["max_domain_b_bp"]), float(r["offdiag_180bp_max_I_seq_pct"])),
                         f"{ub_names[r['species']]} ({int(r['domain_exons'])}$\\times$)",
                         dict(fontsize=6.3, color="#5B2C6F", fontweight="bold")))
    col10_mid = (float(net["modal_or_max_b_bp"].median()), float(net["offdiag_180bp_max_I_seq_pct"].median()))
    requests.append((col10_mid, f"7 COL10A1 ({net['offdiag_180bp_max_I_seq_pct'].min():.0f}-{net['offdiag_180bp_max_I_seq_pct'].max():.0f}%)",
                     dict(fontsize=6.3, color="#117A65", fontweight="bold")))
    for _, r in dm.iterrows():
        nm = "vkg" if r["symbol"] == "vkg" else "Cg25C"
        requests.append(((float(r["max_domain_b_bp"]), float(r["offdiag_180bp_max_I_seq_pct"])),
                         f"Fly {nm} ({int(r['gly_xy_interruptions'])} interr.)", dict(fontsize=6.3, color="#0B4F6C", fontweight="bold")))
    hs_mid = (float(hs["max_domain_b_bp"].max()), float(hs["offdiag_180bp_max_I_seq_pct"].max()))
    requests.append((hs_mid, "Human COL4A1/4A2", dict(fontsize=6.3, color="#1B5E7A")))

    lx = np.log10([q[0][0] for q in requests])
    ly = np.array([q[0][1] for q in requests])
    crowd = np.array([np.sum((np.abs(lx - lx[i]) < 0.15) & (np.abs(ly - ly[i]) < 5.0)) for i in range(len(lx))])
    base_order = list(np.lexsort((lx, -crowd)))
    rng = np.random.default_rng(2026)
    orders = [base_order] + [list(rng.permutation(len(requests))) for _ in range(400)]
    base_placed = list(placed)
    success = False
    for order_idx in orders:
        placed_try = list(base_placed)
        segs: List[np.ndarray] = []
        made: List[mtext.Annotation] = []
        try:
            for i in order_idx:
                xy_i, txt_i, kw_i = requests[i]
                made.append(place_label(ax_c2, renderer, xy_i, txt_i, cands, placed_try, obstacles, segs, **kw_i))
            success = True
            break
        except RuntimeError:
            for a in made:
                a.remove()
    if not success:
        raise RuntimeError("ABORT: no collision-free label layout found for Panel C (right)")

    fig.savefig(OUT_PDF, bbox_inches="tight", pad_inches=0.22)
    fig.savefig(OUT_PNG, dpi=350, bbox_inches="tight", pad_inches=0.22)

    # ---------------- Programmatic overlap assertion ----------------
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    all_axes = [ax_a, ax_b, ax_bt, ax_c1, ax_c1g, ax_c2]
    labels: List[Tuple[str, Bbox, Optional[plt.Axes]]] = []
    for ax in all_axes:
        for t in ax.texts:
            if t.get_text().strip():
                labels.append((f"{ax.get_title(loc='left')[:6] or 'side'}:{t.get_text()[:28]!r}", text_bbox(t, renderer), ax))
        leg = ax.get_legend()
        if leg is not None:
            labels.append((f"{ax.get_title(loc='left')[:6]}:legend", leg.get_window_extent(renderer), ax))
        for t in [ax.title, ax._left_title, ax.xaxis.label, ax.yaxis.label]:
            if t.get_text().strip() and t.get_visible():
                labels.append((f"axis-text:{t.get_text()[:28]!r}", t.get_window_extent(renderer), None))
        for t in ax.get_xticklabels() + ax.get_yticklabels():
            if t.get_text().strip() and t.get_visible():
                labels.append((f"tick:{t.get_text()[:12]!r}", t.get_window_extent(renderer), None))

    text_collisions = []
    for (n1, b1, _), (n2, b2, _) in itertools.combinations(labels, 2):
        if b1.overlaps(b2) and not (n1.startswith("tick") and n2.startswith("tick")):
            inter = Bbox.intersection(b1, b2)
            if inter is not None and inter.width > 0.5 and inter.height > 0.5:
                text_collisions.append((n1, n2))

    data_collisions = []
    for ax in all_axes:
        obs = data_obstacles(ax, renderer)
        for name, bb, owner in labels:
            if owner is not ax:
                continue
            if overlaps(bb, obs, pad=0.0):
                data_collisions.append(name)

    leader_collisions = []
    for ax in all_axes:
        for t in ax.texts:
            if isinstance(t, mtext.Annotation) and t.arrow_patch is not None:
                own = text_bbox(t, renderer)
                anchor = ax.transData.transform(t.xy)
                # Ground truth: sample the leader exactly as rendered (display coordinates)
                path, _ = t.arrow_patch._get_path_in_displaycoord()
                paths = path if isinstance(path, (list, tuple)) else [path]
                verts = [p.vertices for p in paths if len(p.vertices)]
                pts = [segment_points(v[k], v[k + 1], step=1.0) for v in verts for k in range(len(v) - 1)]
                seg = np.vstack(pts) if pts else np.empty((0, 2))
                seg = seg[np.hypot(seg[:, 0] - anchor[0], seg[:, 1] - anchor[1]) > 6.0]
                for name, bb, _ in labels:
                    if bb.bounds == own.bounds or not len(seg):
                        continue
                    if np.any((seg[:, 0] > bb.x0) & (seg[:, 0] < bb.x1) & (seg[:, 1] > bb.y0) & (seg[:, 1] < bb.y1)):
                        leader_collisions.append((t.get_text()[:24], name))

    fig_bb = fig.get_tightbbox(renderer)
    print(f"[CHECK] text-text collisions: {len(text_collisions)}  {text_collisions[:8]}")
    print(f"[CHECK] text/legend-data collisions: {len(data_collisions)}  {data_collisions[:8]}")
    print(f"[CHECK] leader-line/label crossings: {len(leader_collisions)}  {leader_collisions[:8]}")
    plt.close(fig)
    assert not text_collisions, f"Figure 6 text collisions: {text_collisions}"
    assert not data_collisions, f"Figure 6 label/data collisions: {data_collisions}"
    assert not leader_collisions, f"Figure 6 leader-line crossings: {leader_collisions}"
    print(f"[DONE] Saved {OUT_PDF.name} ({OUT_PDF.stat().st_size:,} B) and {OUT_PNG.name} ({OUT_PNG.stat().st_size:,} B); 0 collisions across 4 panels.")


if __name__ == "__main__":
    main()
