#!/usr/bin/env python3
from __future__ import annotations

import argparse
import gzip
import os
import urllib.request
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from numpy.lib.stride_tricks import sliding_window_view
import pandas as pd

WORKSPACE = Path(__file__).resolve().parent.parent
MANE_BASE_URL = "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.4"
GNOMAD_URL = "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv"
GFF_FILENAME = "MANE.GRCh38.v1.4.ensembl_genomic.gff.gz"
RNA_FILENAME = "MANE.GRCh38.v1.4.ensembl_rna.fna.gz"
GNOMAD_FILENAME = "gnomad.v4.1.constraint_metrics.tsv"
OKAZAKI_LC_BP = 180
MEPS_THRESHOLD_PCT = 70.0
ALLOWED_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}


def resolve_shared_file(subdir: str, filename: str, extra_dir: Optional[Path] = None) -> Path:
    shared_root = Path(os.environ.get("STRUCTURAL_SHARED_DATA", r"C:\Research\99_SHARED_DATA"))
    raw_root = WORKSPACE / "data" / "raw"
    cands = [
        shared_root / subdir / filename,
        shared_root / filename,
        raw_root / subdir / filename,
        raw_root / filename,
    ]
    if extra_dir is not None:
        cands.append(extra_dir / filename)
    for cand in cands:
        if cand.exists() and cand.stat().st_size > 10_000:
            return cand
    if "STRUCTURAL_SHARED_DATA" in os.environ or shared_root.exists():
        return shared_root / subdir / filename
    return raw_root / subdir / filename


def ensure_mane_files(cache_dir: Path) -> Tuple[Path, Path]:
    gff_path = resolve_shared_file("genomes_GRCh38", GFF_FILENAME, extra_dir=cache_dir)
    rna_path = resolve_shared_file("genomes_GRCh38", RNA_FILENAME, extra_dir=cache_dir)
    for fname, fpath in [(GFF_FILENAME, gff_path), (RNA_FILENAME, rna_path)]:
        if not fpath.exists() or fpath.stat().st_size < 10_000:
            fpath.parent.mkdir(parents=True, exist_ok=True)
            url = f"{MANE_BASE_URL}/{fname}"
            print(f"[Download] Fetching {url} ...")
            urllib.request.urlretrieve(url, fpath)
        else:
            print(f"[Cache] Verified existing {fpath} ({fpath.stat().st_size:,} bytes)")
    return gff_path, rna_path


def ensure_gnomad_file(cache_dir: Path) -> Path:
    gnomad_path = resolve_shared_file("gnomad_and_variants", GNOMAD_FILENAME, extra_dir=cache_dir)
    if not gnomad_path.exists() or gnomad_path.stat().st_size < 10_000:
        gnomad_path.parent.mkdir(parents=True, exist_ok=True)
        print(f"[Download] Fetching {GNOMAD_URL} ...")
        urllib.request.urlretrieve(GNOMAD_URL, gnomad_path)
    else:
        print(f"[Cache] Verified existing {gnomad_path} ({gnomad_path.stat().st_size:,} bytes)")
    return gnomad_path


def load_gnomad_constraint_table(gnomad_tsv: Path) -> pd.DataFrame:
    use_cols = [
        "transcript",
        "canonical",
        "mane_select",
        "lof.oe_ci.upper",
        "lof.oe",
        "lof.exp",
        "lof.pLI",
        "mis.oe",
        "mis.oe_ci.upper",
        "syn.oe",
        "constraint_flags",
    ]
    g_df = pd.read_csv(gnomad_tsv, sep="\t", usecols=use_cols, dtype=str, na_values=["NA", ""])
    mask = g_df["transcript"].str.startswith("ENST", na=False) & (
        (g_df["canonical"].str.lower() == "true") | (g_df["mane_select"].str.lower() == "true")
    )
    g_sub = g_df[mask].drop_duplicates("transcript").copy()
    for col in ["lof.oe_ci.upper", "lof.oe", "lof.exp", "lof.pLI", "mis.oe", "mis.oe_ci.upper", "syn.oe"]:
        g_sub[col] = pd.to_numeric(g_sub[col], errors="coerce")
    g_sub = g_sub.rename(columns={"lof.oe_ci.upper": "loeuf"})
    return g_sub[
        ["transcript", "loeuf", "lof.oe", "lof.exp", "lof.pLI", "mis.oe", "mis.oe_ci.upper", "syn.oe", "constraint_flags"]
    ]


def load_fasta_gz(fasta_gz: Path) -> Dict[str, str]:
    seqs: Dict[str, str] = {}
    curr_id: Optional[str] = None
    chunks: List[str] = []
    with gzip.open(fasta_gz, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                if curr_id is not None:
                    seqs[curr_id] = "".join(chunks).upper()
                curr_id = line[1:].split()[0].replace("transcript:", "")
                chunks = []
            else:
                chunks.append(line.strip())
        if curr_id is not None:
            seqs[curr_id] = "".join(chunks).upper()
    return seqs


def parse_gff_attrs(attr_str: str) -> Dict[str, str]:
    out: Dict[str, str] = {}
    for item in attr_str.strip().split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k] = v
    return out


def extract_mane_select_cds_exons(gff_gz: Path, rna_seqs: Dict[str, str]) -> pd.DataFrame:
    tx_meta: Dict[str, Tuple[str, str]] = {}
    tx_exons: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    tx_cds: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    print("[Parse] Reading MANE v1.4 GFF3 annotations (primary chromosomes chr1..22, X, Y)...")
    with gzip.open(gff_gz, "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            chrom, ftype, start_s, end_s, strand, attr_s = parts[0], parts[2], parts[3], parts[4], parts[6], parts[8]
            if chrom not in ALLOWED_CHROMS:
                continue
            if ftype in ("mRNA", "transcript"):
                attrs = parse_gff_attrs(attr_s)
                tags = {t.strip() for t in attrs.get("tag", "").split(",") if t.strip()}
                if "MANE_Select" in tags:
                    tx_id = attrs.get("ID", "").replace("transcript:", "")
                    gene_sym = attrs.get("gene_name", attrs.get("Name", tx_id))
                    tx_meta[tx_id] = (gene_sym, strand)
            elif ftype == "exon":
                attrs = parse_gff_attrs(attr_s)
                parent = attrs.get("Parent", "").replace("transcript:", "")
                tx_exons[parent].append((int(start_s), int(end_s)))
            elif ftype == "CDS":
                attrs = parse_gff_attrs(attr_s)
                parent = attrs.get("Parent", "").replace("transcript:", "")
                tx_cds[parent].append((int(start_s), int(end_s)))

    rows: List[Dict[str, object]] = []
    skipped_missing_rna = 0
    skipped_len_mismatch = 0
    for tx_id, (gene_sym, strand) in tx_meta.items():
        if tx_id not in rna_seqs or tx_id not in tx_cds:
            skipped_missing_rna += 1
            continue
        rna = rna_seqs[tx_id]
        exons = sorted(tx_exons[tx_id], key=lambda x: x[0], reverse=(strand == "-"))
        cds_blocks = sorted(tx_cds[tx_id], key=lambda x: x[0], reverse=(strand == "-"))
        exon_rna_offsets: List[Tuple[int, int, int]] = []
        cum = 0
        for ex_s, ex_e in exons:
            exon_rna_offsets.append((ex_s, ex_e, cum))
            cum += (ex_e - ex_s + 1)
        if cum != len(rna):
            skipped_len_mismatch += 1
            continue
        n_cds_exons = len(cds_blocks)
        n_raw_exons = len(exons)
        for cds_idx, (c_s, c_e) in enumerate(cds_blocks):
            cds_len = c_e - c_s + 1
            if n_raw_exons == 1:
                exon_class = "Single_Exon_Gene"
            elif n_cds_exons == 1:
                exon_class = "Single_Coding_Exon_MultiUTR"
            elif cds_idx == 0:
                exon_class = "First_5prime_CDS"
            elif cds_idx == n_cds_exons - 1:
                exon_class = "Last_3prime_CDS"
            else:
                exon_class = "Internal_CDS"
            cds_seq = ""
            if cds_len > 1000:
                for ex_s, ex_e, rna_off in exon_rna_offsets:
                    if ex_s <= c_s and c_e <= ex_e:
                        if strand == "+":
                            rel_s = c_s - ex_s
                            rel_e = c_e - ex_s + 1
                        else:
                            rel_s = ex_e - c_e
                            rel_e = ex_e - c_s + 1
                        cds_seq = rna[rna_off + rel_s : rna_off + rel_e]
                        break
            rows.append({
                "transcript_id": tx_id,
                "gene_symbol": gene_sym,
                "cds_exon_rank": cds_idx + 1,
                "total_cds_exons": n_cds_exons,
                "total_raw_exons": n_raw_exons,
                "exon_class": exon_class,
                "cds_length_bp": cds_len,
                "cds_seq": cds_seq,
            })
    print(
        f"[Parse] Matched transcripts: {len(tx_meta) - skipped_missing_rna - skipped_len_mismatch:,} / {len(tx_meta):,} "
        f"(missing_rna={skipped_missing_rna}, len_mismatch={skipped_len_mismatch})"
    )
    return pd.DataFrame(rows)


def scan_giant_exon_periodicity(
    seq: str,
    window: int = OKAZAKI_LC_BP,
    meps_pct: float = MEPS_THRESHOLD_PCT,
) -> Tuple[float, Optional[int], Optional[float]]:
    """Exact 1-bp stride prefix-sum lag autocorrelation across all lags Delta in [9, n - window]."""
    n = len(seq)
    if n < window + 9:
        return 0.0, None, None
    arr = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    block = 32
    arr_pad = np.pad(arr, (0, block + 2), constant_values=255)
    thr_matches = int(np.ceil(meps_pct * window / 100.0 - 1e-9))
    max_matches = 0
    delta_min: Optional[int] = None
    max_lag = n - window
    for d0 in range(9, max_lag + 1, block):
        d1 = min(max_lag + 1, d0 + block)
        b_len = d1 - d0
        l_max = n - d0
        shifted = sliding_window_view(arr_pad[d0 : d0 + b_len + l_max - 1], l_max)
        eq = shifted == arr[:l_max]
        cs = np.empty((b_len, l_max + 1), dtype=np.int32)
        cs[:, 0] = 0
        np.cumsum(eq, axis=1, out=cs[:, 1:])
        wmax = np.max(cs[:, window:] - cs[:, :-window], axis=1)
        bm = int(np.max(wmax))
        if bm > max_matches:
            max_matches = bm
        if delta_min is None and bm >= thr_matches:
            hits = np.flatnonzero(wmax >= thr_matches)
            if len(hits) > 0:
                delta_min = int(d0 + hits[0])
    max_ident = round(max_matches * (100.0 / window), 2)
    lam = round(delta_min / float(window), 2) if delta_min is not None else None
    return max_ident, delta_min, lam


def main() -> None:
    parser = argparse.ArgumentParser(description="Audit all GRCh38 MANE v1.4 CDS exons > 1,000 bp.")
    parser.add_argument("--out-dir", type=Path, default=Path("data"), help="Directory for cached MANE files and CSVs.")
    args = parser.parse_args()
    gff_path, rna_path = ensure_mane_files(args.out_dir / "mane_v14")
    gnomad_path = ensure_gnomad_file(args.out_dir / "mane_v14")
    gnomad_df = load_gnomad_constraint_table(gnomad_path)
    rna_seqs = load_fasta_gz(rna_path)
    df_all = extract_mane_select_cds_exons(gff_path, rna_seqs)
    if df_all.empty:
        raise RuntimeError("ABORT: 0 MANE Select coding exons extracted!")
    print(f"[Summary] Total MANE Select coding exon blocks parsed: {len(df_all):,} across {df_all['transcript_id'].nunique():,} transcripts")

    print("\n=== UTR-STRIPPED CODING EXON CLASS SUMMARY ===")
    for cls in ["Internal_CDS", "First_5prime_CDS", "Last_3prime_CDS", "Single_Coding_Exon_MultiUTR", "Single_Exon_Gene"]:
        sub = df_all.loc[df_all["exon_class"] == cls, "cds_length_bp"]
        if len(sub) == 0:
            continue
        in_band = int(((sub >= 110) & (sub <= 185)).sum())
        pct_band = 100.0 * in_band / len(sub)
        print(
            f"  {cls:28s} | n={len(sub):7,d} | 110-185bp={pct_band:5.2f}% ({in_band:6,d}) | "
            f"median={sub.median():6.1f} bp | IQR={sub.quantile(0.25):5.1f}-{sub.quantile(0.75):6.1f}"
        )

    df_giant = df_all[df_all["cds_length_bp"] > 1000].copy().reset_index(drop=True)
    missing_seq = int((df_giant["cds_seq"].str.len() != df_giant["cds_length_bp"]).sum())
    if missing_seq > 0:
        raise RuntimeError(f"ABORT: {missing_seq} giant CDS exons failed exact cDNA coordinate extraction!")
    print(f"\n[Audit] Scanning {len(df_giant):,} human coding exons with pure CDS length > 1,000 bp...")
    max_ids, l_units, lambdas, regimes = [], [], [], []
    for seq in df_giant["cds_seq"]:
        m_id, d_min, lam = scan_giant_exon_periodicity(seq)
        max_ids.append(m_id)
        l_units.append(d_min)
        lambdas.append(lam)
        if m_id < MEPS_THRESHOLD_PCT:
            regimes.append("Class A: Regime II (I_seq < 70% Aperiodic/Desynchronized)")
        elif d_min is not None and d_min > OKAZAKI_LC_BP:
            regimes.append("Class B: Regime III (L_unit > 180 bp Super-Okazaki Unit)")
        else:
            regimes.append("Class C: Regime IV Candidate (Short-Unit High-Identity VNTR)")
    df_giant["b_over_Lc"] = (df_giant["cds_length_bp"] / float(OKAZAKI_LC_BP)).round(2)
    df_giant["max_180bp_I_seq_pct"] = max_ids
    df_giant["L_unit_delta_min_bp"] = l_units
    df_giant["lambda_unit"] = lambdas
    df_giant["structural_regime"] = regimes
    df_giant["_tx_base"] = df_giant["transcript_id"].str.split(".").str[0]
    df_giant = (
        df_giant.drop(columns=["cds_seq"])
        .merge(gnomad_df, left_on="_tx_base", right_on="transcript", how="left")
        .drop(columns=["_tx_base", "transcript"])
        .sort_values("max_180bp_I_seq_pct", ascending=False)
    )
    args.out_dir.mkdir(parents=True, exist_ok=True)
    out_all_csv = args.out_dir / "mane_v14_giant_cds_audit.csv"
    out_hi_csv = args.out_dir / "mane_v14_high_identity_hits.csv"
    df_giant.to_csv(out_all_csv, index=False, encoding="utf-8")
    df_hi = df_giant[df_giant["max_180bp_I_seq_pct"] >= MEPS_THRESHOLD_PCT]
    df_hi.to_csv(out_hi_csv, index=False, encoding="utf-8")
    assert not out_all_csv.read_bytes().startswith(b"\xef\xbb\xbf")
    assert not out_hi_csv.read_bytes().startswith(b"\xef\xbb\xbf")

    print("\n=== GENOME-WIDE HUMAN GIANT CODING EXON (>1,000 bp CDS) REGIME BREAKDOWN ===")
    vc = df_giant["structural_regime"].value_counts()
    for reg, cnt in vc.items():
        print(f"  {reg}: {cnt:,d} ({100.0 * cnt / len(df_giant):.2f}%)")

    print(f"\nHigh-identity hits (>=70% over 180 bp): {len(df_hi):,d} / {len(df_giant):,d} ({100.0 * len(df_hi) / len(df_giant):.2f}%)")
    print("\nTop 15 Class B (Regime III: L_unit > 180 bp):")
    cls_b = df_hi[df_hi["structural_regime"].str.startswith("Class B")].head(15)
    print(cls_b[["gene_symbol", "cds_exon_rank", "cds_length_bp", "b_over_Lc", "max_180bp_I_seq_pct", "L_unit_delta_min_bp", "lambda_unit"]].to_string(index=False))

    print("\nTop 25 Class C (Regime IV Candidates: L_unit <= 180 bp & I_seq >= 70%):")
    cls_c = df_hi[df_hi["structural_regime"].str.startswith("Class C")].head(25)
    print(cls_c[["gene_symbol", "cds_exon_rank", "cds_length_bp", "b_over_Lc", "max_180bp_I_seq_pct", "L_unit_delta_min_bp", "lambda_unit"]].to_string(index=False))

    plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42})
    fig, ax = plt.subplots(figsize=(9.8, 5.2))
    bins = np.logspace(1.3, 4.4, 95)
    for cls, label, color, ls in [
        ("Internal_CDS", "Internal Coding Exons (UTR-stripped)", "#0e4d64", "-"),
        ("First_5prime_CDS", "First (5') Coding Exons (UTR-stripped)", "#d4ac0d", "-"),
        ("Last_3prime_CDS", "Last (3') Coding Exons (UTR-stripped)", "#c0392b", "--"),
        ("Single_Exon_Gene", "Single-Exon Gene CDS (UTR-stripped)", "#5b2c6f", ":"),
    ]:
        sub = df_all.loc[df_all["exon_class"] == cls, "cds_length_bp"].to_numpy()
        sub = sub[sub >= 20]
        hist, edges = np.histogram(np.log10(sub), bins=np.log10(bins), density=True)
        centers = 10 ** (0.5 * (edges[:-1] + edges[1:]))
        ax.plot(centers, hist, label=f"{label} (n={len(sub):,})", color=color, linestyle=ls, linewidth=2.0)
    ax.axvspan(110, 185, color="#a3e4d7", alpha=0.35, label="110–185 bp Nucleosome / Okazaki Band")
    ax.axvline(54, color="#1f77b4", linestyle="-.", linewidth=1.3, label="54 bp Fibrillar Collagen Modal Exon")
    ax.axvline(180, color="#34495e", linestyle="--", linewidth=1.2, label="180 bp Lagging-Strand Okazaki Limit ($L_c$)")
    ax.set_xscale("log")
    ax.set_xlim(20, 22000)
    ax.set_xlabel("Pure Coding Sequence (CDS) Length per Exon (bp, UTRs stripped, $\\log_{10}$ scale)", fontsize=10, labelpad=9)
    ax.set_ylabel("Probability Density", fontsize=10, labelpad=8)
    ax.set_title("GRCh38 MANE Select v1.4 Pure Coding Exon Quantization (5'/3' UTRs Stripped)", fontsize=11, fontweight="bold", pad=14)
    ax.legend(loc="upper right", fontsize=8.1, frameon=True, facecolor="white", framealpha=0.95)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", linestyle=":", alpha=0.4)
    fig_dir = WORKSPACE / "figures"
    fig_dir.mkdir(exist_ok=True)
    plt.tight_layout(pad=1.2)
    extra_artists = [ax.title, ax.xaxis.label, ax.yaxis.label]
    plt.savefig(fig_dir / "fig_mane_cds_quantization_clean.pdf", dpi=300, bbox_inches="tight", pad_inches=0.16, bbox_extra_artists=extra_artists)
    plt.savefig(fig_dir / "fig_mane_cds_quantization_clean.png", dpi=300, bbox_inches="tight", pad_inches=0.16, bbox_extra_artists=extra_artists)
    plt.close(fig)
    print("\nSaved UTR-stripped quantization plots to figures/fig_mane_cds_quantization_clean.pdf and .png")


if __name__ == "__main__":
    main()
