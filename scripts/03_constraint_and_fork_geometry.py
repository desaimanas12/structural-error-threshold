#!/usr/bin/env python3
"""
Phase 3: Genome-Wide Exon Architecture, Initiation Zone Proximity, and gnomAD v4.1 Constraint Analysis.
Joins MANE Select v1.4 exons, WSL1 bedtools CpG initiation-zone distances, and gnomAD v4.1 constraint metrics
via DuckDB, executes Hypothesis 1 & Hypothesis 2 statistical tests (scipy.stats), and renders publication-ready
Figure 1 (PDF + PNG) and Phase 3 statistical report.
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import duckdb
import httpx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats

# Paths (strictly adhering to GEMINI.md boundaries)
WORKSPACE = Path(__file__).resolve().parent.parent
SHARED_GNOMAD_DIR = Path(r"C:\Research\99_SHARED_DATA\gnomad_and_variants")
DATA_DIR = WORKSPACE / "data"
RESULTS_DIR = WORKSPACE / "results"
FIGURES_DIR = WORKSPACE / "figures"

GNOMAD_URL = "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv"
GNOMAD_TSV_PATH = SHARED_GNOMAD_DIR / "gnomad.v4.1.constraint_metrics.tsv"

EXONS_PARQUET = DATA_DIR / "grch38_mane_exons.parquet"
CLOSEST_TSV = RESULTS_DIR / "grch38_exons_vs_initiation_zones.tsv"
JOINED_PARQUET = DATA_DIR / "grch38_exon_architecture_constraint.parquet"
REPORT_MD = RESULTS_DIR / "phase3_statistical_report.md"
FIG1_PDF = FIGURES_DIR / "fig1_structural_error_threshold.pdf"
FIG1_PNG = FIGURES_DIR / "fig1_structural_error_threshold.png"

REGIME_ORDER = [
    "0 bp Direct Overlap",
    "1–2.5 kb Origin-Proximal",
    "2.5–25 kb Intermediate",
    ">25 kb Origin-Distal",
]

REGIME_SHORT_LABELS = [
    "0 bp\nDirect Overlap",
    "1–2.5 kb\nOrigin-Proximal",
    "2.5–25 kb\nIntermediate",
    ">25 kb\nOrigin-Distal",
]

CLASS_ORDER = ["Internal_Exon", "First_5Prime", "Last_3Prime", "Single_Exon"]


def sha256_short(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:12]


def fmt_p(p: float) -> str:
    if np.isnan(p):
        return "NaN"
    if p == 0.0 or p < 1e-300:
        return "< 1e-300"
    if p < 1e-4:
        return f"{p:.3e}"
    return f"{p:.4g}"


def fmt_p_eq(p: float) -> str:
    s = fmt_p(p)
    return f"p {s}" if s.startswith("<") else f"p = {s}"


def download_if_missing(url: str, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        print(f"[CACHE] Verified existing file: {dest} ({dest.stat().st_size:,} bytes)")
        return

    print(f"[DOWNLOAD] Fetching {url} -> {dest}")
    tmp = dest.with_suffix(dest.suffix + ".tmp")
    with httpx.Client(timeout=300.0, follow_redirects=True, headers={"User-Agent": "UM790Pro-StructuralErrorThreshold/1.0"}) as client:
        with client.stream("GET", url) as resp:
            resp.raise_for_status()
            with tmp.open("wb") as out:
                for chunk in resp.iter_bytes(chunk_size=1 << 18):
                    out.write(chunk)
    if not tmp.exists() or tmp.stat().st_size == 0:
        raise RuntimeError(f"ABORT: Downloaded file is empty: {url}")
    tmp.replace(dest)
    print(f"[DOWNLOAD] Completed: {dest} ({dest.stat().st_size:,} bytes)")


def build_unified_parquet() -> pd.DataFrame:
    if not EXONS_PARQUET.exists() or not CLOSEST_TSV.exists():
        raise FileNotFoundError("ABORT: Phase 2 outputs missing. Run scripts/02_ingest_genome_wide.py first.")

    con = duckdb.connect()
    exons_sql = EXONS_PARQUET.as_posix()
    closest_sql = CLOSEST_TSV.as_posix()
    gnomad_sql = GNOMAD_TSV_PATH.as_posix()
    joined_sql = JOINED_PARQUET.as_posix()

    query = f"""
    COPY (
        WITH exons AS (
            SELECT * FROM read_parquet('{exons_sql}')
        ),
        closest AS (
            SELECT
                column03 AS exon_uid,
                column06 AS nearest_cpg_chrom,
                CAST(column07 AS BIGINT) AS nearest_cpg_start0,
                CAST(column08 AS BIGINT) AS nearest_cpg_end,
                column09 AS nearest_cpg_name,
                CAST(column10 AS BIGINT) AS nearest_cpg_length_bp,
                CAST(column12 AS BIGINT) AS dist_to_cpg_bp
            FROM read_csv(
                '{closest_sql}',
                delim = '\t',
                header = false,
                columns = {{
                    'column00': 'VARCHAR', 'column01': 'BIGINT', 'column02': 'BIGINT',
                    'column03': 'VARCHAR', 'column04': 'BIGINT', 'column05': 'VARCHAR',
                    'column06': 'VARCHAR', 'column07': 'BIGINT', 'column08': 'BIGINT',
                    'column09': 'VARCHAR', 'column10': 'BIGINT', 'column11': 'VARCHAR',
                    'column12': 'BIGINT'
                }}
            )
        ),
        gnomad_raw AS (
            SELECT
                transcript AS gnomad_transcript,
                CAST(canonical AS BOOLEAN) AS gnomad_canonical,
                CAST(mane_select AS BOOLEAN) AS gnomad_mane_select,
                TRY_CAST("lof.oe_ci.upper" AS DOUBLE) AS loeuf,
                TRY_CAST("lof.pLI" AS DOUBLE) AS lof_pli,
                TRY_CAST("mis.oe" AS DOUBLE) AS mis_oe,
                TRY_CAST("mis.z_score" AS DOUBLE) AS mis_z_score,
                constraint_flags
            FROM read_csv(
                '{gnomad_sql}',
                delim = '\t',
                header = true,
                nullstr = 'NA',
                all_varchar = true
            )
            WHERE transcript LIKE 'ENST%'
              AND (LOWER(canonical) = 'true' OR LOWER(mane_select) = 'true')
        )
        SELECT
            e.exon_uid,
            e.chrom,
            e.start,
            e.end,
            e.length_bp,
            LOG10(CAST(e.length_bp AS DOUBLE)) AS log10_length_bp,
            (e.length_bp >= 110 AND e.length_bp <= 185) AS in_110_185_band,
            e.strand,
            e.gene_id,
            e.gene_id_base,
            e.gene_name,
            e.transcript_id,
            e.transcript_id_base,
            e.exon_id,
            e.exon_number,
            e.total_exons,
            e.exon_class,
            c.nearest_cpg_chrom,
            c.nearest_cpg_start0,
            c.nearest_cpg_end,
            c.nearest_cpg_name,
            c.nearest_cpg_length_bp,
            c.dist_to_cpg_bp,
            CASE
                WHEN c.dist_to_cpg_bp = 0 THEN '0 bp Direct Overlap'
                WHEN c.dist_to_cpg_bp <= 2500 THEN '1–2.5 kb Origin-Proximal'
                WHEN c.dist_to_cpg_bp <= 25000 THEN '2.5–25 kb Intermediate'
                ELSE '>25 kb Origin-Distal'
            END AS iz_regime,
            g.gnomad_transcript,
            g.gnomad_canonical,
            g.gnomad_mane_select,
            g.loeuf,
            g.lof_pli,
            g.mis_oe,
            g.mis_z_score,
            g.constraint_flags
        FROM exons e
        INNER JOIN closest c ON e.exon_uid = c.exon_uid
        LEFT JOIN gnomad_raw g ON e.transcript_id_base = g.gnomad_transcript
    ) TO '{joined_sql}' (FORMAT PARQUET)
    """
    con.execute(query)

    # Verify exact row preservation
    n_exons = con.execute(f"SELECT COUNT(*) FROM read_parquet('{exons_sql}')").fetchone()[0]
    n_joined = con.execute(f"SELECT COUNT(*) FROM read_parquet('{joined_sql}')").fetchone()[0]
    if n_joined != n_exons:
        raise RuntimeError(f"ABORT: Join altered exon count ({n_exons} -> {n_joined})!")

    df = con.execute(f"SELECT * FROM read_parquet('{joined_sql}')").df()
    con.close()
    return df


def summarize_series(s: pd.Series) -> dict[str, float]:
    s_clean = s.dropna()
    q25 = float(s_clean.quantile(0.25))
    med = float(s_clean.median())
    q75 = float(s_clean.quantile(0.75))
    return {
        "n": int(len(s_clean)),
        "mean": float(s_clean.mean()),
        "sd": float(s_clean.std()),
        "median": med,
        "q25": q25,
        "q75": q75,
        "iqr": q75 - q25,
    }


def run_hypothesis_tests(df: pd.DataFrame) -> dict[str, object]:
    results: dict[str, object] = {}

    # ------------------------------------------------------------------
    # Join coverage summary
    # ------------------------------------------------------------------
    tx_df = df.drop_duplicates("transcript_id")
    results["coverage"] = {
        "total_exons": int(len(df)),
        "total_transcripts": int(len(tx_df)),
        "exons_matched_gnomad": int(df["gnomad_transcript"].notna().sum()),
        "tx_matched_gnomad": int(tx_df["gnomad_transcript"].notna().sum()),
        "exons_with_loeuf": int(df["loeuf"].notna().sum()),
        "tx_with_loeuf": int(tx_df["loeuf"].notna().sum()),
    }

    # ------------------------------------------------------------------
    # Hypothesis 1: Mononucleosome / Okazaki Unit Quantization (110–185 bp)
    # ------------------------------------------------------------------
    h1_rows = []
    for cls in CLASS_ORDER:
        sub = df[df["exon_class"] == cls]
        st = summarize_series(sub["length_bp"])
        n_band = int(sub["in_110_185_band"].sum())
        pct_band = 100.0 * n_band / len(sub)
        h1_rows.append(
            {
                "exon_class": cls,
                "n_exons": len(sub),
                "n_in_band": n_band,
                "pct_in_band": pct_band,
                **st,
            }
        )
    h1_summary = pd.DataFrame(h1_rows)

    int_len = df.loc[df["exon_class"] == "Internal_Exon", "length_bp"].to_numpy()
    f5_len = df.loc[df["exon_class"] == "First_5Prime", "length_bp"].to_numpy()
    l3_len = df.loc[df["exon_class"] == "Last_3Prime", "length_bp"].to_numpy()
    term_len = df.loc[df["exon_class"].isin(["First_5Prime", "Last_3Prime"]), "length_bp"].to_numpy()

    def pair_tests(a: np.ndarray, b: np.ndarray) -> dict[str, float]:
        mwu = stats.mannwhitneyu(a, b, alternative="two-sided")
        ks = stats.ks_2samp(a, b, alternative="two-sided")
        a_in = int(np.sum((a >= 110) & (a <= 185)))
        a_out = len(a) - a_in
        b_in = int(np.sum((b >= 110) & (b <= 185)))
        b_out = len(b) - b_in
        odds_ratio, fisher_p = stats.fisher_exact([[a_in, a_out], [b_in, b_out]])
        return {
            "mwu_u": float(mwu.statistic),
            "mwu_p": float(mwu.pvalue),
            "ks_d": float(ks.statistic),
            "ks_p": float(ks.pvalue),
            "band_or": float(odds_ratio),
            "band_fisher_p": float(fisher_p),
            "a_pct": 100.0 * a_in / len(a),
            "b_pct": 100.0 * b_in / len(b),
        }

    h1_tests = {
        "Internal_vs_First_5Prime": pair_tests(int_len, f5_len),
        "Internal_vs_Last_3Prime": pair_tests(int_len, l3_len),
        "Internal_vs_Terminal_Combined": pair_tests(int_len, term_len),
    }

    # Mode of Internal_Exon length
    int_counts = df.loc[df["exon_class"] == "Internal_Exon", "length_bp"].value_counts()
    results["h1"] = {
        "summary": h1_summary,
        "tests": h1_tests,
        "internal_mode_bp": int(int_counts.index[0]),
        "internal_mode_count": int(int_counts.iloc[0]),
    }

    # ------------------------------------------------------------------
    # Hypothesis 2: Initiation Zone Proximity vs. Exon Length & LOEUF (Internal Exons)
    # ------------------------------------------------------------------
    df_int = df[df["exon_class"] == "Internal_Exon"].copy()
    h2_rows = []
    len_groups = []
    loeuf_groups = []
    mis_oe_groups = []
    pli_groups = []

    for reg in REGIME_ORDER:
        sub = df_int[df_int["iz_regime"] == reg]
        st_len = summarize_series(sub["length_bp"])
        st_loeuf = summarize_series(sub["loeuf"])
        st_pli = summarize_series(sub["lof_pli"])
        st_mis_oe = summarize_series(sub["mis_oe"])
        st_mis_z = summarize_series(sub["mis_z_score"])
        n_band = int(sub["in_110_185_band"].sum())

        len_groups.append(sub["length_bp"].to_numpy())
        loeuf_groups.append(sub["loeuf"].dropna().to_numpy())
        mis_oe_groups.append(sub["mis_oe"].dropna().to_numpy())
        pli_groups.append(sub["lof_pli"].dropna().to_numpy())

        h2_rows.append(
            {
                "iz_regime": reg,
                "n_exons": len(sub),
                "pct_in_band": 100.0 * n_band / len(sub),
                "len_median": st_len["median"],
                "len_q25": st_len["q25"],
                "len_q75": st_len["q75"],
                "len_iqr": st_len["iqr"],
                "len_mean": st_len["mean"],
                "n_loeuf": st_loeuf["n"],
                "loeuf_median": st_loeuf["median"],
                "loeuf_q25": st_loeuf["q25"],
                "loeuf_q75": st_loeuf["q75"],
                "loeuf_iqr": st_loeuf["iqr"],
                "loeuf_mean": st_loeuf["mean"],
                "pli_median": st_pli["median"],
                "mis_oe_median": st_mis_oe["median"],
                "mis_z_median": st_mis_z["median"],
            }
        )

    h2_summary = pd.DataFrame(h2_rows)

    kw_len = stats.kruskal(*len_groups)
    kw_loeuf = stats.kruskal(*loeuf_groups)
    kw_mis_oe = stats.kruskal(*mis_oe_groups)
    kw_pli = stats.kruskal(*pli_groups)

    sp_dist_len = stats.spearmanr(df_int["dist_to_cpg_bp"], df_int["length_bp"])
    df_int_loeuf = df_int.dropna(subset=["loeuf"])
    sp_dist_loeuf = stats.spearmanr(df_int_loeuf["dist_to_cpg_bp"], df_int_loeuf["loeuf"])
    sp_len_loeuf = stats.spearmanr(df_int_loeuf["length_bp"], df_int_loeuf["loeuf"])

    # Pairwise extreme-regime comparison (0 bp Direct Overlap vs >25 kb Origin-Distal)
    mwu_len_ext = stats.mannwhitneyu(len_groups[0], len_groups[3], alternative="two-sided")
    mwu_loeuf_ext = stats.mannwhitneyu(loeuf_groups[0], loeuf_groups[3], alternative="two-sided")

    # Transcript-level sensitivity check (avoids pseudo-replication of transcript-level LOEUF across exons)
    tx_int = (
        df_int_loeuf.groupby("transcript_id", as_index=False)
        .agg(
            median_dist_cpg=("dist_to_cpg_bp", "median"),
            median_int_len=("length_bp", "median"),
            loeuf=("loeuf", "first"),
            n_int_exons=("exon_uid", "count"),
        )
    )
    sp_tx_dist_loeuf = stats.spearmanr(tx_int["median_dist_cpg"], tx_int["loeuf"])
    sp_tx_dist_len = stats.spearmanr(tx_int["median_dist_cpg"], tx_int["median_int_len"])

    results["h2"] = {
        "summary": h2_summary,
        "kw_len": (float(kw_len.statistic), float(kw_len.pvalue)),
        "kw_loeuf": (float(kw_loeuf.statistic), float(kw_loeuf.pvalue)),
        "kw_mis_oe": (float(kw_mis_oe.statistic), float(kw_mis_oe.pvalue)),
        "kw_pli": (float(kw_pli.statistic), float(kw_pli.pvalue)),
        "sp_dist_len": (float(sp_dist_len.statistic), float(sp_dist_len.pvalue), int(len(df_int))),
        "sp_dist_loeuf": (float(sp_dist_loeuf.statistic), float(sp_dist_loeuf.pvalue), int(len(df_int_loeuf))),
        "sp_len_loeuf": (float(sp_len_loeuf.statistic), float(sp_len_loeuf.pvalue), int(len(df_int_loeuf))),
        "mwu_len_ext": (float(mwu_len_ext.statistic), float(mwu_len_ext.pvalue)),
        "mwu_loeuf_ext": (float(mwu_loeuf_ext.statistic), float(mwu_loeuf_ext.pvalue)),
        "tx_sensitivity": {
            "n_tx": int(len(tx_int)),
            "sp_dist_loeuf": (float(sp_tx_dist_loeuf.statistic), float(sp_tx_dist_loeuf.pvalue)),
            "sp_dist_len": (float(sp_tx_dist_len.statistic), float(sp_tx_dist_len.pvalue)),
        },
    }
    return results


def render_figure1(df: pd.DataFrame, res: dict[str, object]) -> None:
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "axes.titlesize": 11.5,
            "axes.labelsize": 10.5,
            "xtick.labelsize": 9.5,
            "ytick.labelsize": 9.5,
            "legend.fontsize": 8.8,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "axes.spines.top": False,
            "axes.linewidth": 0.9,
        }
    )

    fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(15.0, 6.2), gridspec_kw={"width_ratios": [1.06, 1.0]})
    fig.patch.set_facecolor("white")

    # ==================================================================
    # PANEL A: Genome-Wide Exon Length Density (log10 bp) by Exon Class
    # ==================================================================
    palette = {
        "Internal_Exon": "#0B4F6C",
        "First_5Prime": "#E69F00",
        "Last_3Prime": "#CC3311",
        "Single_Exon": "#7A5195",
    }
    labels_pretty = {
        "Internal_Exon": "Internal Exon",
        "First_5Prime": "First (5') Exon",
        "Last_3Prime": "Last (3') Exon",
        "Single_Exon": "Single-Exon Gene",
    }

    h1_sum: pd.DataFrame = res["h1"]["summary"].set_index("exon_class")

    # Shade 110–185 bp mononucleosome / Okazaki structural band
    band_lo, band_hi = np.log10(110.0), np.log10(185.0)
    nuc_x = np.log10(147.0)
    ax_a.axvspan(band_lo, band_hi, color="#2A9D8F", alpha=0.17, zorder=0, label="110–185 bp Structural Band")
    ax_a.axvline(nuc_x, color="#1D6F63", linestyle="--", linewidth=1.25, zorder=1)

    for cls in CLASS_ORDER:
        sub_x = df.loc[df["exon_class"] == cls, "log10_length_bp"].to_numpy()
        row = h1_sum.loc[cls]
        lw = 2.5 if cls == "Internal_Exon" else 1.85
        ls = {"Internal_Exon": "-", "First_5Prime": "-", "Last_3Prime": "--", "Single_Exon": ":"}[cls]
        lbl = f"{labels_pretty[cls]} (n={int(row['n_exons']):,}; {row['pct_in_band']:.1f}% in band)"
        if cls == "Internal_Exon":
            sns.kdeplot(
                x=sub_x,
                ax=ax_a,
                color=palette[cls],
                linewidth=lw,
                linestyle=ls,
                fill=True,
                alpha=0.14,
                bw_adjust=0.9,
                clip=(1.0, 4.6),
                label=lbl,
                zorder=4,
            )
            # Re-draw crisp solid outline on top of translucent fill
            sns.kdeplot(
                x=sub_x,
                ax=ax_a,
                color=palette[cls],
                linewidth=lw,
                linestyle=ls,
                fill=False,
                bw_adjust=0.9,
                clip=(1.0, 4.6),
                legend=False,
                zorder=5,
            )
        else:
            sns.kdeplot(
                x=sub_x,
                ax=ax_a,
                color=palette[cls],
                linewidth=lw,
                linestyle=ls,
                fill=False,
                alpha=0.92,
                bw_adjust=0.9,
                clip=(1.0, 4.6),
                label=lbl,
                zorder=3,
            )

    ax_a.set_xlim(1.2, 4.45)
    tick_bp = [30, 100, 147, 300, 1000, 3000, 10000]
    tick_lbl = ["30", "100", "147", "300", "1 kb", "3 kb", "10 kb"]
    ax_a.set_xticks([np.log10(v) for v in tick_bp])
    ax_a.set_xticklabels(tick_lbl)
    ax_a.set_xlabel("Exon Length (bp, $\\log_{10}$ scale)")
    ax_a.set_ylabel("Probability Density")
    ax_a.set_title("A. Exon Length Quantization (GRCh38 MANE v1.4)", loc="left", fontweight="bold", pad=12)
    ax_a.spines["right"].set_visible(False)
    ax_a.grid(axis="y", linestyle=":", alpha=0.45)

    ylim_a = ax_a.get_ylim()
    ax_a.set_ylim(0, ylim_a[1] * 1.12)
    ax_a.text(
        nuc_x + 0.035,
        ax_a.get_ylim()[1] * 0.95,
        "147 bp core\n(110–185 bp)",
        color="#145249",
        fontsize=8.6,
        fontweight="bold",
        va="top",
        ha="left",
    )

    t_f5 = res["h1"]["tests"]["Internal_vs_First_5Prime"]
    t_l3 = res["h1"]["tests"]["Internal_vs_Last_3Prime"]
    stats_box_a = (
        f"Internal vs 5' First:\n"
        f"  KS D = {t_f5['ks_d']:.3f}, {fmt_p_eq(t_f5['ks_p'])}\n"
        f"  MWU {fmt_p_eq(t_f5['mwu_p'])}\n"
        f"Internal vs 3' Last:\n"
        f"  KS D = {t_l3['ks_d']:.3f}, {fmt_p_eq(t_l3['ks_p'])}\n"
        f"  MWU {fmt_p_eq(t_l3['mwu_p'])}"
    )
    ax_a.text(
        0.98,
        0.60,
        stats_box_a,
        transform=ax_a.transAxes,
        fontsize=8.1,
        va="top",
        ha="right",
        bbox=dict(boxstyle="round,pad=0.42", facecolor="#F8FAFC", edgecolor="#CBD5E1", alpha=0.96),
        zorder=6,
    )
    ax_a.legend(loc="upper right", frameon=True, facecolor="white", edgecolor="#CBD5E1", framealpha=0.96, fontsize=8.4)

    # ==================================================================
    # PANEL B: Internal Exon Length & LOEUF across Initiation Zone Regimes
    # ==================================================================
    h2_sum: pd.DataFrame = res["h2"]["summary"]
    x = np.arange(len(REGIME_ORDER), dtype=float)
    dx = 0.14

    c_len = "#0B4F6C"
    c_loeuf = "#C83E37"

    # Left axis: Internal Exon Length (median & IQR)
    len_med = h2_sum["len_median"].to_numpy()
    len_err_lo = len_med - h2_sum["len_q25"].to_numpy()
    len_err_hi = h2_sum["len_q75"].to_numpy() - len_med

    h_len = ax_b.errorbar(
        x - dx,
        len_med,
        yerr=[len_err_lo, len_err_hi],
        fmt="o-",
        color=c_len,
        ecolor=c_len,
        elinewidth=1.8,
        capsize=4.5,
        markersize=7.2,
        linewidth=2.0,
        label="Internal Exon Length (median ± IQR)",
        zorder=4,
    )
    len_label_offsets = [(-8, 6), (-8, -14), (-8, -14), (-8, -14)]
    for xi, med_v, (ox, oy) in zip(x - dx, len_med, len_label_offsets):
        ax_b.annotate(
            f"{med_v:.0f} bp",
            (xi, med_v),
            textcoords="offset points",
            xytext=(ox, oy),
            ha="right",
            fontsize=8.3,
            fontweight="bold",
            color=c_len,
        )

    ax_b.set_ylabel("Internal Exon Length (bp, median & IQR)", color=c_len, fontweight="bold")
    ax_b.tick_params(axis="y", colors=c_len)
    ax_b.set_ylim(60, 315)
    ax_b.axhspan(110, 185, color="#2A9D8F", alpha=0.11, zorder=0)
    ax_b.axhline(147, color="#1D6F63", linestyle=":", linewidth=1.1, alpha=0.85, zorder=1)
    ax_b.text(1.5, 149.5, "147 bp nucleosome core", color="#145249", fontsize=8.0, ha="center", va="bottom", alpha=0.92)

    # Right axis: gnomAD v4.1 LOEUF (median & IQR)
    ax_b2 = ax_b.twinx()
    ax_b2.spines["top"].set_visible(False)
    loeuf_med = h2_sum["loeuf_median"].to_numpy()
    loeuf_err_lo = loeuf_med - h2_sum["loeuf_q25"].to_numpy()
    loeuf_err_hi = h2_sum["loeuf_q75"].to_numpy() - loeuf_med

    h_loeuf = ax_b2.errorbar(
        x + dx,
        loeuf_med,
        yerr=[loeuf_err_lo, loeuf_err_hi],
        fmt="s--",
        color=c_loeuf,
        ecolor=c_loeuf,
        elinewidth=1.8,
        capsize=4.5,
        markersize=6.8,
        linewidth=2.0,
        label="gnomAD v4.1 LOEUF (median ± IQR)",
        zorder=5,
    )
    for xi, lv in zip(x + dx, loeuf_med):
        ax_b2.annotate(
            f"{lv:.3f}",
            (xi, lv),
            textcoords="offset points",
            xytext=(8, 4),
            ha="left",
            fontsize=8.3,
            fontweight="bold",
            color=c_loeuf,
        )

    ax_b2.set_ylabel("gnomAD v4.1 LOEUF (median & IQR; lower = more constrained)", color=c_loeuf, fontweight="bold", labelpad=8)
    ax_b2.tick_params(axis="y", colors=c_loeuf)
    ax_b2.set_ylim(0.25, 1.62)

    # X-axis labels with exact exon counts
    x_labels = [
        f"{short}\n(n={int(n):,})"
        for short, n in zip(REGIME_SHORT_LABELS, h2_sum["n_exons"].to_numpy())
    ]
    ax_b.set_xticks(x)
    ax_b.set_xticklabels(x_labels, fontsize=8.7)
    ax_b.set_xlim(-0.56, 3.56)
    ax_b.set_xlabel("Distance to Nearest Origin-Enriched CpG Initiation Zone")
    ax_b.set_title("B. Initiation Zone Proximity vs. Length & LOEUF", loc="left", fontweight="bold", pad=12)
    ax_b.grid(axis="y", linestyle=":", alpha=0.4)

    kw_len_h, kw_len_p = res["h2"]["kw_len"]
    kw_loeuf_h, kw_loeuf_p = res["h2"]["kw_loeuf"]
    sp_dl_r, sp_dl_p, _ = res["h2"]["sp_dist_len"]
    sp_dc_r, sp_dc_p, _ = res["h2"]["sp_dist_loeuf"]

    stats_box_b = (
        f"Exon Length: KW H = {kw_len_h:.1f} ({fmt_p_eq(kw_len_p)})\n"
        f"  Spearman $\\rho$ = {sp_dl_r:+.4f} ({fmt_p_eq(sp_dl_p)})\n"
        f"LOEUF: KW H = {kw_loeuf_h:.1f} ({fmt_p_eq(kw_loeuf_p)})\n"
        f"  Spearman $\\rho$ = {sp_dc_r:+.4f} ({fmt_p_eq(sp_dc_p)})"
    )
    ax_b2.text(
        0.02,
        0.975,
        stats_box_b,
        transform=ax_b2.transAxes,
        fontsize=8.0,
        va="top",
        ha="left",
        bbox=dict(boxstyle="round,pad=0.42", facecolor="#F8FAFC", edgecolor="#CBD5E1", alpha=0.96),
        zorder=10,
    )

    lines = [h_len, h_loeuf]
    labels = [l.get_label() for l in lines]
    ax_b2.legend(lines, labels, loc="upper right", frameon=True, facecolor="white", edgecolor="#CBD5E1", framealpha=0.96, fontsize=8.4)

    plt.tight_layout(w_pad=3.0)
    fig.savefig(FIG1_PDF, dpi=300, bbox_inches="tight")
    fig.savefig(FIG1_PNG, dpi=300, bbox_inches="tight")
    plt.close(fig)


def write_report(res: dict[str, object]) -> None:
    cov = res["coverage"]
    h1_sum: pd.DataFrame = res["h1"]["summary"]
    h1_tests = res["h1"]["tests"]
    h2_sum: pd.DataFrame = res["h2"]["summary"]
    h2 = res["h2"]

    lines: list[str] = []
    lines.append("# Phase 3 Statistical Report: Genome-Wide Exon Architecture, Initiation Zone Proximity, and gnomAD v4.1 Constraint\n")
    lines.append("## 1. Data Provenance & Join Integrity\n")
    lines.append("- **Canonical Transcripts & Exons**: NCBI/Ensembl MANE Select v1.4 (`MANE.GRCh38.v1.4.ensembl_genomic.gff.gz`), filtered to primary chromosomes `chr1..chr22`, `chrX`, `chrY` (`tag=MANE_Select`).")
    lines.append("- **Origin-Proximal CpG Initiation Zones**: UCSC hg38 `cpgIslandExt.txt.gz` (27,949 islands across all 24 primary chromosomes); exact nucleotide distances computed via WSL1 Ubuntu `bedtools v2.31.1` (`bedtools sort` + `bedtools closest -d -t first`).")
    lines.append("- **Purifying Selection / Constraint**: gnomAD v4.1 (`gnomad.v4.1.constraint_metrics.tsv`), Ensembl `ENST*` rows where `canonical = true` or `mane_select = true`.")
    lines.append(f"- **Unified Dataset (`data/grch38_exon_architecture_constraint.parquet`)**: SHA256 `{sha256_short(JOINED_PARQUET)}`")
    lines.append(f"  - Total MANE Select exons: **{cov['total_exons']:,}** across **{cov['total_transcripts']:,}** transcripts")
    lines.append(f"  - Exons joined to canonical/MANE gnomAD v4.1 transcript: **{cov['exons_matched_gnomad']:,}** ({100.0 * cov['exons_matched_gnomad'] / cov['total_exons']:.2f}%) across **{cov['tx_matched_gnomad']:,}** transcripts ({100.0 * cov['tx_matched_gnomad'] / cov['total_transcripts']:.2f}%)")
    lines.append(f"  - Exons with non-null gnomAD v4.1 LOEUF (`lof.oe_ci.upper`): **{cov['exons_with_loeuf']:,}** ({100.0 * cov['exons_with_loeuf'] / cov['total_exons']:.2f}%) across **{cov['tx_with_loeuf']:,}** transcripts ({100.0 * cov['tx_with_loeuf'] / cov['total_transcripts']:.2f}%)\n")

    lines.append("## 2. Hypothesis 1 — Mononucleosome / Okazaki Unit Quantization (110–185 bp Structural Band)\n")
    lines.append(f"Exact modal length of human `Internal_Exon` intervals: **{res['h1']['internal_mode_bp']} bp** (n = {res['h1']['internal_mode_count']:,} exons).\n")
    lines.append("| Exon Class | n Exons | In 110–185 bp Band (n) | In 110–185 bp Band (%) | Median (bp) | Q25 (bp) | Q75 (bp) | IQR (bp) | Mean (bp) |")
    lines.append("| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for _, r in h1_sum.iterrows():
        lines.append(
            f"| `{r['exon_class']}` | {int(r['n_exons']):,} | {int(r['n_in_band']):,} | {r['pct_in_band']:.2f}% | "
            f"{r['median']:.1f} | {r['q25']:.1f} | {r['q75']:.1f} | {r['iqr']:.1f} | {r['mean']:.1f} |"
        )
    lines.append("")
    lines.append("### Hypothesis 1 Non-Parametric & Band-Enrichment Comparisons\n")
    lines.append("| Comparison | Band % (A vs B) | Band Enrichment OR | Fisher Exact p | Mann-Whitney U | MWU p-value | KS D-statistic | KS p-value |")
    lines.append("| :--- | :---: | ---: | :---: | ---: | :---: | ---: | :---: |")
    for label, t in h1_tests.items():
        lines.append(
            f"| `{label}` | {t['a_pct']:.2f}% vs {t['b_pct']:.2f}% | {t['band_or']:.3f} | {fmt_p(t['band_fisher_p'])} | "
            f"{t['mwu_u']:.3e} | {fmt_p(t['mwu_p'])} | {t['ks_d']:.4f} | {fmt_p(t['ks_p'])} |"
        )
    lines.append("")

    lines.append("## 3. Hypothesis 2 — Initiation Zone Proximity vs. Internal Exon Length & gnomAD v4.1 LOEUF Constraint\n")
    lines.append("Restricted strictly to `Internal_Exon` intervals (`n = 164,803`), stratified across 4 exact nucleotide distance regimes to the nearest UCSC hg38 CpG initiation zone:\n")
    lines.append("| Initiation Zone Regime | n Internal Exons | In 110–185 bp (%) | Length Median (bp) | Length IQR (Q25–Q75) | n with LOEUF | LOEUF Median | LOEUF IQR (Q25–Q75) | pLI Median | mis.oe Median | mis.z Median |")
    lines.append("| :--- | ---: | ---: | ---: | :---: | ---: | ---: | :---: | ---: | ---: | ---: |")
    for _, r in h2_sum.iterrows():
        lines.append(
            f"| {r['iz_regime']} | {int(r['n_exons']):,} | {r['pct_in_band']:.2f}% | "
            f"{r['len_median']:.1f} | {r['len_q25']:.1f}–{r['len_q75']:.1f} ({r['len_iqr']:.1f}) | "
            f"{int(r['n_loeuf']):,} | {r['loeuf_median']:.4f} | {r['loeuf_q25']:.4f}–{r['loeuf_q75']:.4f} ({r['loeuf_iqr']:.4f}) | "
            f"{r['pli_median']:.4g} | {r['mis_oe_median']:.4f} | {r['mis_z_median']:.3f} |"
        )
    lines.append("")

    kw_len_h, kw_len_p = h2["kw_len"]
    kw_loeuf_h, kw_loeuf_p = h2["kw_loeuf"]
    kw_mis_h, kw_mis_p = h2["kw_mis_oe"]
    kw_pli_h, kw_pli_p = h2["kw_pli"]
    sp_dl_r, sp_dl_p, sp_dl_n = h2["sp_dist_len"]
    sp_dc_r, sp_dc_p, sp_dc_n = h2["sp_dist_loeuf"]
    sp_lc_r, sp_lc_p, sp_lc_n = h2["sp_len_loeuf"]
    mwu_len_u, mwu_len_p = h2["mwu_len_ext"]
    mwu_loeuf_u, mwu_loeuf_p = h2["mwu_loeuf_ext"]
    tx_s = h2["tx_sensitivity"]

    lines.append("### Hypothesis 2 Global Rank Tests & Correlations\n")
    lines.append("| Test | Metric / Variables | Sample Size (n) | Statistic | p-value |")
    lines.append("| :--- | :--- | ---: | ---: | :---: |")
    lines.append(f"| Kruskal-Wallis (4 regimes) | Internal Exon Length (`length_bp`) | {sp_dl_n:,} | H = {kw_len_h:.3f} | {fmt_p(kw_len_p)} |")
    lines.append(f"| Kruskal-Wallis (4 regimes) | gnomAD v4.1 LOEUF (`lof.oe_ci.upper`) | {sp_dc_n:,} | H = {kw_loeuf_h:.3f} | {fmt_p(kw_loeuf_p)} |")
    lines.append(f"| Kruskal-Wallis (4 regimes) | gnomAD v4.1 `mis.oe` | {sp_dc_n:,} | H = {kw_mis_h:.3f} | {fmt_p(kw_mis_p)} |")
    lines.append(f"| Kruskal-Wallis (4 regimes) | gnomAD v4.1 `lof.pLI` | {sp_dc_n:,} | H = {kw_pli_h:.3f} | {fmt_p(kw_pli_p)} |")
    lines.append(f"| Spearman Rank Correlation | `dist_to_cpg_bp` vs `length_bp` | {sp_dl_n:,} | rho = {sp_dl_r:+.5f} | {fmt_p(sp_dl_p)} |")
    lines.append(f"| Spearman Rank Correlation | `dist_to_cpg_bp` vs `loeuf` | {sp_dc_n:,} | rho = {sp_dc_r:+.5f} | {fmt_p(sp_dc_p)} |")
    lines.append(f"| Spearman Rank Correlation | `length_bp` vs `loeuf` | {sp_lc_n:,} | rho = {sp_lc_r:+.5f} | {fmt_p(sp_lc_p)} |")
    lines.append(f"| Mann-Whitney U (Extremes) | `0 bp Overlap` vs `>25 kb Distal` (`length_bp`) | {int(h2_sum.iloc[0]['n_exons'] + h2_sum.iloc[3]['n_exons']):,} | U = {mwu_len_u:.3e} | {fmt_p(mwu_len_p)} |")
    lines.append(f"| Mann-Whitney U (Extremes) | `0 bp Overlap` vs `>25 kb Distal` (`loeuf`) | {int(h2_sum.iloc[0]['n_loeuf'] + h2_sum.iloc[3]['n_loeuf']):,} | U = {mwu_loeuf_u:.3e} | {fmt_p(mwu_loeuf_p)} |")
    lines.append(f"| Transcript-Level Sensitivity (Spearman) | Transcript median `dist_to_cpg_bp` vs `loeuf` | {tx_s['n_tx']:,} | rho = {tx_s['sp_dist_loeuf'][0]:+.5f} | {fmt_p(tx_s['sp_dist_loeuf'][1])} |")
    lines.append(f"| Transcript-Level Sensitivity (Spearman) | Transcript median `dist_to_cpg_bp` vs median `length_bp` | {tx_s['n_tx']:,} | rho = {tx_s['sp_dist_len'][0]:+.5f} | {fmt_p(tx_s['sp_dist_len'][1])} |")
    lines.append("")

    lines.append("## 4. Output Artifacts\n")
    lines.append(f"- Unified Parquet: `data/grch38_exon_architecture_constraint.parquet` (`{sha256_short(JOINED_PARQUET)}`)")
    lines.append(f"- Figure 1 (Vector PDF, 300 DPI): `figures/fig1_structural_error_threshold.pdf` (`{sha256_short(FIG1_PDF)}`)")
    lines.append(f"- Figure 1 (Raster PNG, 300 DPI): `figures/fig1_structural_error_threshold.png` (`{sha256_short(FIG1_PNG)}`)")
    lines.append("")

    REPORT_MD.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    print("=" * 72)
    print("  PHASE 3: DUCKDB CONSTRAINT JOIN, STATISTICAL TESTS & FIGURE 1 RENDER ")
    print("=" * 72)

    download_if_missing(GNOMAD_URL, GNOMAD_TSV_PATH)
    df = build_unified_parquet()
    res = run_hypothesis_tests(df)
    render_figure1(df, res)
    write_report(res)

    cov = res["coverage"]
    print(f"\n[OK] Unified Parquet : {JOINED_PARQUET} ({cov['total_exons']:,} exons | SHA256: {sha256_short(JOINED_PARQUET)})")
    print(f"[OK] gnomAD Join     : {cov['exons_with_loeuf']:,} exons with LOEUF across {cov['tx_with_loeuf']:,} transcripts")
    print("\n--- HYPOTHESIS 1 SUMMARY (110–185 bp Structural Band) ---")
    print(res["h1"]["summary"][["exon_class", "n_exons", "pct_in_band", "median", "q25", "q75"]].to_string(index=False))
    print("\n--- HYPOTHESIS 2 SUMMARY (Internal Exons by Initiation Zone Proximity) ---")
    print(res["h2"]["summary"][["iz_regime", "n_exons", "pct_in_band", "len_median", "len_iqr", "n_loeuf", "loeuf_median", "loeuf_iqr"]].to_string(index=False))
    kw_len_h, kw_len_p = res["h2"]["kw_len"]
    kw_loeuf_h, kw_loeuf_p = res["h2"]["kw_loeuf"]
    sp_dl_r, sp_dl_p, _ = res["h2"]["sp_dist_len"]
    sp_dc_r, sp_dc_p, _ = res["h2"]["sp_dist_loeuf"]
    print(f"\n[STATS H2] Length KW H={kw_len_h:.2f} (p={fmt_p(kw_len_p)}) | Spearman rho={sp_dl_r:+.5f} (p={fmt_p(sp_dl_p)})")
    print(f"[STATS H2] LOEUF  KW H={kw_loeuf_h:.2f} (p={fmt_p(kw_loeuf_p)}) | Spearman rho={sp_dc_r:+.5f} (p={fmt_p(sp_dc_p)})")
    print(f"[OK] Rendered Figure 1: {FIG1_PDF} & {FIG1_PNG}")
    print(f"[OK] Statistical Report: {REPORT_MD}")


if __name__ == "__main__":
    main()
