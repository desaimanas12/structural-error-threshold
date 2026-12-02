#!/usr/bin/env python3
"""
05_plot_giant_exon_regime_transition.py
=======================================
Generates publication-grade two-panel Figure 5:
  - figures/fig5_giant_exon_regime_transition.pdf
  - figures/fig5_giant_exon_regime_transition.png

Panel A: Whole-exome giant-exon constraint across regimes (n = 3,000), plotting
         side-by-side median + IQR (with violin + jittered density backdrop) of
         gnomAD v4.1 point-estimate lof.oe, upper-bound LOEUF, and missense mis.oe
         across Class A (n=2,204), Class B (n=26), Class C All (n=462), and
         Class C Non-ZNF (n=131).
Panel B: Continuous repeat-unit scaling transition across L_c = 180 bp across all
         high-identity giant coding exons (I_seq_max >= 70% with LOEUF), plotting
         LOEUF vs. log10(L_unit) with empirical binned median +/- IQR trajectory,
         vertical Okazaki threshold at L_c = 180 bp, and non-overlapping callouts
         for flagship splice-site-free and boundary loci.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
from scipy import stats

WORKSPACE = Path(__file__).resolve().parent.parent
AUDIT_CSV = WORKSPACE / "data" / "mane_v14_giant_cds_audit.csv"
SENS_JSON = WORKSPACE / "results" / "sensitivity_and_robustness_audit.json"
FIG_DIR = WORKSPACE / "figures"
OUT_PDF = FIG_DIR / "fig5_giant_exon_regime_transition.pdf"
OUT_PNG = FIG_DIR / "fig5_giant_exon_regime_transition.png"

ZNF_346_PAT = r"^(ZNF|ZFP|ZSCAN|ZKSCAN|ZIK|ZIM|PRDM9|KLF18|MZF1|RBAK)"
OKAZAKI_LC_BP = 180.0
SEED = 2026


def q_stats(arr: np.ndarray) -> Tuple[float, float, float]:
    clean = arr[~np.isnan(arr)]
    return (
        float(np.percentile(clean, 25)),
        float(np.median(clean)),
        float(np.percentile(clean, 75)),
    )


def draw_sig_bracket(
    ax: plt.Axes,
    x1: float,
    x2: float,
    y: float,
    h: float,
    label: str,
    color: str = "#1E293B",
    fontsize: float = 7.7,
) -> plt.Text:
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], lw=1.05, color=color, clip_on=False)
    return ax.text(
        0.5 * (x1 + x2),
        y + h + 0.02,
        label,
        ha="center",
        va="bottom",
        fontsize=fontsize,
        fontweight="bold",
        color=color,
    )


def main() -> None:
    if not AUDIT_CSV.exists():
        raise FileNotFoundError(f"ABORT: Missing {AUDIT_CSV}")
    if not SENS_JSON.exists():
        raise FileNotFoundError(f"ABORT: Missing {SENS_JSON}")

    df = pd.read_csv(AUDIT_CSV)
    with SENS_JSON.open("r", encoding="utf-8") as fh:
        sens = json.load(fh)

    if len(df) != 3000:
        raise RuntimeError(f"ABORT: Expected 3,000 giant coding exons, got {len(df)}")

    df["cls"] = df["structural_regime"].str[:7]
    df["is_znf346"] = (df["cls"] == "Class C") & df["gene_symbol"].str.match(ZNF_346_PAT)

    # Cross-check exact sample sizes and Mann-Whitney p-values against sensitivity JSON
    c3_all = sens["check3_gnomad_point_and_mappability"]["all_3000"]["metrics"]
    c3_nznf = sens["check3_gnomad_point_and_mappability"]["excl_346_classC_znf"]["metrics"]

    sub_a = df[df["cls"] == "Class A"]
    sub_b = df[df["cls"] == "Class B"]
    sub_c_all = df[df["cls"] == "Class C"]
    sub_c_nznf = df[(df["cls"] == "Class C") & (~df["is_znf346"])]

    n_a = int(sub_a["loeuf"].notna().sum())
    n_b = int(sub_b["loeuf"].notna().sum())
    n_c_all = int(sub_c_all["loeuf"].notna().sum())
    n_c_nznf = int(sub_c_nznf["loeuf"].notna().sum())
    assert (n_a, n_b, n_c_all, n_c_nznf) == (2204, 26, 462, 131), (n_a, n_b, n_c_all, n_c_nznf)

    p_lof_oe = float(c3_all["lof.oe"]["mwu_AC_p"])
    p_loeuf = float(c3_all["lof.oe_ci.upper"]["mwu_AC_p"])
    p_nznf_loeuf = float(c3_nznf["lof.oe_ci.upper"]["mwu_AC_p"])
    p_mis_oe = float(c3_all["mis.oe"]["mwu_AC_p"])

    # Double-check live scipy Mann-Whitney U agreement
    assert np.isclose(stats.mannwhitneyu(sub_a["lof.oe"].dropna(), sub_c_all["lof.oe"].dropna()).pvalue, p_lof_oe)
    assert np.isclose(stats.mannwhitneyu(sub_a["loeuf"].dropna(), sub_c_all["loeuf"].dropna()).pvalue, p_loeuf)
    assert np.isclose(stats.mannwhitneyu(sub_a["loeuf"].dropna(), sub_c_nznf["loeuf"].dropna()).pvalue, p_nznf_loeuf)
    assert np.isclose(stats.mannwhitneyu(sub_a["mis.oe"].dropna(), sub_c_all["mis.oe"].dropna()).pvalue, p_mis_oe)

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 9.0,
            "axes.titlesize": 9.2,
            "axes.labelsize": 9.5,
            "xtick.labelsize": 8.4,
            "ytick.labelsize": 8.5,
            "legend.fontsize": 8.0,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.9,
        }
    )

    fig, (ax_a, ax_b) = plt.subplots(
        1,
        2,
        figsize=(12.5, 5.2),
        gridspec_kw={"width_ratios": [1.0, 1.16], "wspace": 0.30},
    )
    fig.patch.set_facecolor("white")
    rng = np.random.default_rng(SEED)

    # =========================================================================
    # PANEL A: Whole-Exome Giant-Exon Constraint Across Regimes (n = 3,000)
    # =========================================================================
    groups = [
        ("Class A\n(n=2,204)", sub_a),
        ("Class B\n(n=26)", sub_b),
        ("Class C All\n(n=462)", sub_c_all),
        ("Class C Non-ZNF\n(n=131)", sub_c_nznf),
    ]
    metric_specs = [
        ("lof.oe", "Point-estimate lof.oe", "#0B4F6C", "o", -0.25),
        ("loeuf", "Upper-bound LOEUF", "#C83E37", "s", 0.00),
        ("mis.oe", "Missense mis.oe (invariant)", "#566573", "D", +0.25),
    ]

    ax_a.axhline(1.0, color="#94A3B8", linestyle=":", linewidth=1.0, zorder=1)

    for gi, (_glabel, gdf) in enumerate(groups):
        for col, _mlabel, color, marker, dx in metric_specs:
            vals = gdf[col].dropna().to_numpy(dtype=float)
            vals_clip = np.clip(vals, 0.0, 1.98)
            xpos = gi + dx

            # Violin density backdrop
            vp = ax_a.violinplot(
                [vals_clip],
                positions=[xpos],
                widths=0.20,
                showmeans=False,
                showmedians=False,
                showextrema=False,
            )
            for body in vp["bodies"]:
                body.set_facecolor(color)
                body.set_edgecolor("none")
                body.set_alpha(0.18)
                body.set_zorder(2)

            # Light jittered point backdrop (subsampled cleanly for n>500 to avoid ink saturation)
            plot_vals = vals_clip if len(vals_clip) <= 500 else rng.choice(vals_clip, size=450, replace=False)
            jitter = rng.uniform(-0.055, 0.055, size=len(plot_vals))
            pt_alpha = 0.34 if len(vals_clip) <= 50 else 0.11
            ax_a.scatter(
                xpos + jitter,
                plot_vals,
                s=5.5,
                color=color,
                alpha=pt_alpha,
                edgecolors="none",
                zorder=3,
            )

            # Median + IQR errorbar
            q25, med, q75 = q_stats(vals)
            ax_a.errorbar(
                [xpos],
                [med],
                yerr=[[med - q25], [q75 - med]],
                fmt=marker,
                color=color,
                ecolor=color,
                elinewidth=2.0,
                capsize=3.2,
                capthick=1.3,
                markersize=5.8,
                markeredgecolor="white",
                markeredgewidth=0.7,
                zorder=5,
            )

    # Vertical subtle separators between regime groups
    for sep_x in (0.5, 1.5, 2.5):
        ax_a.axvline(sep_x, color="#E2E8F0", linestyle="-", linewidth=0.8, zorder=0)

    # Non-overlapping MWU significance brackets in dedicated top band
    def fmt_sci_short(val: float) -> str:
        s = f"{val:.2e}"
        return s.replace("e-0", "e-").replace("e+0", "e+")

    draw_sig_bracket(
        ax_a,
        x1=0.0,
        x2=2.0,
        y=2.03,
        h=0.05,
        label=f"lof.oe p = {fmt_sci_short(p_lof_oe)}  |  LOEUF p = {fmt_sci_short(p_loeuf)}",
        color="#991B1B",
        fontsize=7.55,
    )
    draw_sig_bracket(
        ax_a,
        x1=0.0,
        x2=3.0,
        y=2.27,
        h=0.05,
        label=f"Non-ZNF p = {fmt_sci_short(p_nznf_loeuf)}  |  mis.oe p = {p_mis_oe:.3f}",
        color="#1E3A8A",
        fontsize=7.55,
    )

    legend_handles_a = [
        Line2D([0], [0], marker=mk, color=col_c, lw=1.8, markersize=5.8, markeredgecolor="white", markeredgewidth=0.6, label=lbl)
        for _c, lbl, col_c, mk, _dx in metric_specs
    ]
    ax_a.legend(
        handles=legend_handles_a,
        loc="upper center",
        bbox_to_anchor=(0.5, 1.00),
        ncol=1,
        frameon=True,
        facecolor="#F8FAFC",
        edgecolor="#CBD5E1",
        framealpha=0.96,
        fontsize=7.6,
        borderpad=0.35,
        labelspacing=0.25,
    )
    # Place compact 3-item legend cleanly at top above brackets by expanding ylim
    ax_a.get_legend().remove()
    ax_a.legend(
        handles=legend_handles_a,
        loc="upper center",
        bbox_to_anchor=(0.5, 1.005),
        ncol=3,
        frameon=True,
        facecolor="#F8FAFC",
        edgecolor="#CBD5E1",
        framealpha=0.96,
        fontsize=7.35,
        columnspacing=0.85,
        handletextpad=0.35,
        borderpad=0.32,
    )

    ax_a.set_xticks(np.arange(len(groups)))
    ax_a.set_xticklabels([g[0] for g in groups], fontsize=8.3)
    ax_a.set_xlim(-0.52, 3.52)
    ax_a.set_ylim(-0.04, 2.76)
    ax_a.set_yticks([0.0, 0.5, 1.0, 1.5, 2.0])
    ax_a.set_xlabel("Giant Coding Exon Regime (Pure CDS > 1,000 bp)", labelpad=7)
    ax_a.set_ylabel("gnomAD v4.1 Constraint (Median ± IQR)", labelpad=7)
    ax_a.set_title(
        "A. Whole-Exome Giant-Exon Constraint Across Regimes (n = 3,000)",
        loc="left",
        fontweight="bold",
        pad=12,
    )
    ax_a.grid(axis="y", linestyle=":", alpha=0.38, zorder=0)

    # =========================================================================
    # PANEL B: Continuous Repeat-Unit Scaling Transition Across L_c = 180 bp
    # =========================================================================
    hi = df[(df["max_180bp_I_seq_pct"] >= 70.0) & (df["loeuf"].notna())].copy()
    hi["log10_Lu"] = np.log10(hi["L_unit_delta_min_bp"].astype(float))

    x_lc = float(np.log10(OKAZAKI_LC_BP))
    x_min, x_max = 0.76, 3.82

    # Regime background shading
    ax_b.axvspan(x_min, x_lc, color="#FDEDEC", alpha=0.45, zorder=0)
    ax_b.axvspan(x_lc, x_max, color="#EBF5FB", alpha=0.52, zorder=0)
    ax_b.axvline(x_lc, color="#1E293B", linestyle="--", linewidth=1.45, zorder=3)

    # Plot Class C (ZNFs vs Non-ZNFs) and Class B scatter points
    hi_c_znf = hi[(hi["cls"] == "Class C") & (hi["is_znf346"])]
    hi_c_nznf = hi[(hi["cls"] == "Class C") & (~hi["is_znf346"])]
    hi_b = hi[hi["cls"] == "Class B"]

    # Add tiny horizontal jitter ONLY to identical 84-bp ZNF stack for visual density clarity
    znf_jitter = rng.uniform(-0.018, 0.018, size=len(hi_c_znf))
    ax_b.scatter(
        hi_c_znf["log10_Lu"].to_numpy() + znf_jitter,
        hi_c_znf["loeuf"].to_numpy(),
        s=15,
        color="#E07A5F",
        alpha=0.34,
        edgecolors="none",
        label="Class C: $\\mathrm{C_2H_2}$ ZNF (n=331)",
        zorder=2,
    )
    ax_b.scatter(
        hi_c_nznf["log10_Lu"].to_numpy(),
        hi_c_nznf["loeuf"].to_numpy(),
        s=24,
        color="#C83E37",
        alpha=0.68,
        edgecolors="white",
        linewidth=0.35,
        label="Class C: Non-ZNF (n=131)",
        zorder=3,
    )
    ax_b.scatter(
        hi_b["log10_Lu"].to_numpy(),
        hi_b["loeuf"].to_numpy(),
        s=42,
        color="#0B4F6C",
        marker="^",
        alpha=0.90,
        edgecolors="white",
        linewidth=0.5,
        label="Class B: $L_{\\mathrm{unit}} > 180$ bp (n=26)",
        zorder=4,
    )

    # Empirical binned median +/- IQR trajectory from sensitivity_and_robustness_audit.json
    lu_bins = sens["check6_sensitivity_grid_and_inflection"]["L_unit_bins"]
    bin_x = np.array([np.log10(float(b["med_L_unit"])) for b in lu_bins])
    bin_med = np.array([float(b["med_LOEUF"]) for b in lu_bins])
    bin_q25 = np.array([float(b["iqr_LOEUF"].split("\u2013")[0]) for b in lu_bins])
    bin_q75 = np.array([float(b["iqr_LOEUF"].split("\u2013")[1]) for b in lu_bins])

    ax_b.fill_between(
        bin_x,
        bin_q25,
        bin_q75,
        color="#334155",
        alpha=0.14,
        zorder=2,
    )
    ax_b.errorbar(
        bin_x,
        bin_med,
        yerr=[bin_med - bin_q25, bin_q75 - bin_med],
        fmt="o-",
        color="#1E293B",
        ecolor="#334155",
        elinewidth=1.25,
        capsize=2.8,
        linewidth=2.0,
        markersize=5.0,
        markerfacecolor="#F8FAFC",
        markeredgecolor="#1E293B",
        markeredgewidth=1.3,
        label="Binned median ± IQR",
        zorder=5,
    )

    # Regime banners in upper header band
    b_txt_c = ax_b.text(
        0.80,
        2.80,
        "Class C: $L_{\\mathrm{unit}} \\leq 180$ bp\nShort-Unit VNTR (Med. 1.165)",
        fontsize=7.3,
        fontweight="bold",
        color="#991B1B",
        va="top",
        ha="left",
        bbox=dict(boxstyle="round,pad=0.24", facecolor="white", edgecolor="#F5B7B1", alpha=0.94),
        zorder=6,
    )
    b_txt_b = ax_b.text(
        3.78,
        2.80,
        "Class B: $L_{\\mathrm{unit}} > 180$ bp\nSuper-Okazaki (Med. 0.765)",
        fontsize=7.3,
        fontweight="bold",
        color="#0B4F6C",
        va="top",
        ha="right",
        bbox=dict(boxstyle="round,pad=0.24", facecolor="white", edgecolor="#AED6F1", alpha=0.94),
        zorder=6,
    )
    b_txt_lc = ax_b.text(
        x_lc,
        2.06,
        "$L_c = 180$ bp",
        fontsize=7.35,
        fontweight="bold",
        color="#1E293B",
        ha="center",
        va="bottom",
        bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="#94A3B8", alpha=0.95),
        zorder=6,
    )

    # Extract exact coordinates for flagship callouts directly from hi DataFrame
    def locus_xy(sym: str, rank: int | None = None) -> Tuple[float, float]:
        sub = hi[hi["gene_symbol"] == sym]
        if rank is not None:
            sub = sub[sub["cds_exon_rank"] == rank]
        row = sub.iloc[0]
        return float(row["log10_Lu"]), float(row["loeuf"])

    znf84_med = float(hi.loc[hi["L_unit_delta_min_bp"] == 84.0, "loeuf"].median())

    # Format: (label, (x, y), (tx, ty), ha, va, color, highlight_point)
    callouts: List[Tuple[str, Tuple[float, float], Tuple[float, float], str, str, str, bool]] = [
        ("DSPP\n9 bp", locus_xy("DSPP", 4), (0.81, 1.80), "left", "center", "#7F1D1D", True),
        ("84-bp C2H2\nZNF peak", (np.log10(84.0), znf84_med), (1.42, 1.84), "center", "center", "#9A3412", False),
        ("AHNAK\n180 bp", locus_xy("AHNAK", 3), (1.48, 0.56), "center", "center", "#7F1D1D", True),
        ("RANBP2\n177 bp", locus_xy("RANBP2", 20), (1.48, 0.11), "center", "center", "#7F1D1D", True),
        ("UBC\n228 bp", locus_xy("UBC", 1), (2.27, 0.05), "left", "center", "#0B4F6C", True),
        ("SGO2\n297 bp", locus_xy("SGO2", 6), (2.31, 1.54), "left", "center", "#0B4F6C", True),
        ("DSP\n468 bp", locus_xy("DSP", 23), (2.79, -0.03), "right", "center", "#0B4F6C", True),
        ("CENPF\n546 bp", locus_xy("CENPF", 12), (2.72, 1.22), "left", "center", "#0B4F6C", True),
        ("KNL1\n636 bp", locus_xy("KNL1", 9), (2.96, 0.06), "left", "center", "#0B4F6C", True),
        ("FLG\n972 bp", locus_xy("FLG", 2), (3.30, 1.92), "left", "center", "#0B4F6C", True),
        ("PLEC\n1,431 bp", locus_xy("PLEC", 31), (3.16, 1.48), "left", "center", "#0B4F6C", True),
        ("TTN Ex326\n3,246 bp", locus_xy("TTN", 325), (3.78, 0.14), "right", "center", "#0B4F6C", True),
    ]

    callout_texts: List[plt.Text] = []
    for label, (px, py), (tx, ty), ha, va, col_c, hi_pt in callouts:
        if hi_pt:
            ax_b.scatter(
                [px],
                [py],
                s=52,
                facecolors="none",
                edgecolors="#0F172A",
                linewidth=1.25,
                zorder=6,
            )
        t_obj = ax_b.annotate(
            label,
            xy=(px, py),
            xytext=(tx, ty),
            ha=ha,
            va=va,
            fontsize=6.9,
            fontweight="bold",
            color=col_c,
            bbox=dict(boxstyle="round,pad=0.15", facecolor="white", edgecolor="#E2E8F0", linewidth=0.5, alpha=0.90),
            arrowprops=dict(
                arrowstyle="-",
                color="#475569",
                lw=0.85,
                shrinkA=1,
                shrinkB=3,
            ),
            zorder=7,
        )
        callout_texts.append(t_obj)

    tick_bp = [10, 30, 84, 180, 500, 1000, 3246]
    tick_lbl = ["1.0\n(10)", "1.48\n(30)", "1.92\n(84)", "2.26\n(180)", "2.70\n(500)", "3.00\n(1k)", "3.51\n(3.2k)"]
    ax_b.set_xticks([np.log10(v) for v in tick_bp])
    ax_b.set_xticklabels(tick_lbl, fontsize=7.9)
    ax_b.set_xlim(x_min, x_max)
    ax_b.set_ylim(-0.14, 2.88)
    ax_b.set_yticks([0.0, 0.5, 1.0, 1.5, 2.0])
    ax_b.set_xlabel("Repeat-Unit Length $\\log_{10}(L_{\\mathrm{unit}})$ [with $L_{\\mathrm{unit}}$ in bp]", labelpad=7)
    ax_b.set_ylabel("gnomAD v4.1 LOEUF", labelpad=6)
    ax_b.set_title(
        "B. Continuous Repeat-Unit Scaling Transition Across $L_c = 180$ bp",
        loc="left",
        fontweight="bold",
        pad=12,
    )
    ax_b.grid(axis="y", linestyle=":", alpha=0.38, zorder=0)
    leg_b = ax_b.legend(
        loc="upper center",
        bbox_to_anchor=(0.50, 0.855),
        ncol=2,
        frameon=True,
        facecolor="white",
        edgecolor="#CBD5E1",
        framealpha=0.94,
        fontsize=7.05,
        columnspacing=0.8,
        handletextpad=0.3,
        borderpad=0.26,
    )

    # Programmatic pixel bounding-box overlap check across titles + callouts + banners + legend
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    if ax_a.title.get_window_extent(renderer=renderer).overlaps(ax_b.title.get_window_extent(renderer=renderer)):
        raise RuntimeError("ABORT: Panel A and Panel B titles overlap!")
    tracked_items = [(c[0].replace("\n", " "), t.get_window_extent(renderer=renderer)) for c, t in zip(callouts, callout_texts)]
    tracked_items.extend([
        ("Banner_C", b_txt_c.get_window_extent(renderer=renderer)),
        ("Banner_B", b_txt_b.get_window_extent(renderer=renderer)),
        ("Badge_Lc", b_txt_lc.get_window_extent(renderer=renderer)),
        ("Legend_B", leg_b.get_window_extent(renderer=renderer)),
    ])
    overlaps = []
    for i in range(len(tracked_items)):
        for j in range(i + 1, len(tracked_items)):
            if tracked_items[i][1].overlaps(tracked_items[j][1]):
                overlaps.append((tracked_items[i][0], tracked_items[j][0]))
    if overlaps:
        raise RuntimeError(f"ABORT: Overlapping labels in Figure 5 Panel B: {overlaps}")

    fig.savefig(OUT_PDF, dpi=350, bbox_inches="tight", pad_inches=0.20)
    fig.savefig(OUT_PNG, dpi=350, bbox_inches="tight", pad_inches=0.20)
    plt.close(fig)
    print(f"[OK] Saved Figure 5 with 0 callout overlaps -> {OUT_PDF} and {OUT_PNG}")


if __name__ == "__main__":
    main()
