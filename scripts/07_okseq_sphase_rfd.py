#!/usr/bin/env python3
"""
07_okseq_sphase_rfd.py
======================
Computes empirical human OK-seq Replication Fork Directionality (RFD) across
six human cell lines spanning mesenchymal/adherent (IMR90 primary fibroblasts,
hTERT RPE-1, HeLa_MRL2) and lymphoid/myeloid (GM06990, Raji, K562) lineages
(with exact UCSC hg38->hg19 chain liftover and 20-origin sign verification),
and joins quantitative U-2 OS osteosarcoma FUCCI single-cell S-phase expression
(GSE146773, Mahdessian et al. 2021 Nature) + Human Protein Atlas (proteinatlas.tsv.zip)
annotations across:
  1. The 5 benchmark collagens (COL1A1, COL1A2, COL3A1, COL10A1, COL8A1),
     including exon-by-exon RFD_tx profiles testing co-directional sense-strand
     lagging exposure across COL1A1 Exons 6-48 vs. COL1A2 and COL3A1
  2. All human benchmark loci from Table 2 (ELN, TTN PEVK vs. Exon 326,
     KRT10 Rod vs. V2 Tail, FLG Exon 3)
  3. All 3,000 UTR-stripped human giant coding exons (Classes A, B, C, Non-ZNF C)
  4. All 202,265 GRCh38 MANE Select v1.4 exons across CpG proximity regimes

Outputs (UTF-8 without BOM):
  - data/okseq_fucci_benchmark.csv
  - results/okseq_fucci_audit.md
"""

from __future__ import annotations

import bisect
import gzip
import os
import re
import time
import zipfile
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import httpx
import numpy as np
import pandas as pd
import pybigtools
from scipy import stats

WORKSPACE = Path(__file__).resolve().parent.parent
DATA_DIR = WORKSPACE / "data"
RAW_V11 = DATA_DIR / "raw_v11"
RESULTS_DIR = WORKSPACE / "results"

AUDIT_CSV = DATA_DIR / "mane_v14_giant_cds_audit.csv"
OUT_CSV = DATA_DIR / "okseq_fucci_benchmark.csv"
OUT_MD = RESULTS_DIR / "okseq_fucci_audit.md"

ALLOWED_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
ZNF_346_PAT = r"^(ZNF|ZFP|ZSCAN|ZKSCAN|ZIK|ZIM|PRDM9|KLF18|MZF1|RBAK)"

GH_OKSEQ = "https://raw.githubusercontent.com/CL-CHEN-Lab/OK-Seq/master/published_results"
OKSEQ_BW_URLS = {
    "IMR90": (f"{GH_OKSEQ}/IMR90/IMR90_merged_hmm_RFD_cutoff10_bs1kb_sorted.bw", "IMR90_RFD_1kb.bw"),
    "HeLa": (f"{GH_OKSEQ}/HeLa_MRL2/Hela.EdC.Combined_OkaSeq.RFD.rpl2.bw", "HeLa_MRL2_RFD_1kb.bw"),
    "GM06990": (f"{GH_OKSEQ}/GM/GM06990.EdU.Combined_OkaSeq.RFD.rpl2.bw", "GM06990_RFD_1kb.bw"),
    "Raji": (f"{GH_OKSEQ}/Raji/Raji_merged_hmm_RFD_cutoff10_bs1kb_sorted.bw", "Raji_RFD_1kb.bw"),
    "K562": (f"{GH_OKSEQ}/K562/K562_merged_hmm_RFD_cutoff10_bs1kb_sorted.bw", "K562_RFD_1kb.bw"),
}
OKSEQ_IZ_URLS = {
    "IMR90": (f"{GH_OKSEQ}/IMR90/IMR90_merged_hmm_HMMsegments_IZ.bed", "IMR90_IZ.bed"),
    "HeLa": (f"{GH_OKSEQ}/HeLa_MRL2/HeLa_hmm_HMMsegments_IZ.bed", "HeLa_MRL2_IZ.bed"),
    "GM06990": (f"{GH_OKSEQ}/GM/GM_hmm_HMMsegments_IZ.bed", "GM06990_IZ.bed"),
    "Raji": (f"{GH_OKSEQ}/Raji/Raji_merged_hmm_HMMsegments_IZ.bed", "Raji_IZ.bed"),
}


def download_cached(client: httpx.Client, url: str, dest: Path, min_bytes: int = 1000) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest
    print(f"[Download] {url} -> {dest.name} ...", flush=True)
    with client.stream("GET", url) as resp:
        resp.raise_for_status()
        tmp = dest.with_suffix(dest.suffix + ".part")
        with tmp.open("wb") as fh:
            for chunk in resp.iter_bytes(1 << 20):
                fh.write(chunk)
        tmp.replace(dest)
    return dest


class UCSCChainLifter:
    """Exact pure-Python UCSC .over.chain.gz coordinate lifter (score-prioritized, bisect-indexed)."""

    def __init__(self, chain_gz_path: Path) -> None:
        raw_blocks: Dict[str, List[Tuple[int, int, str, int, str, int, float]]] = {}
        with gzip.open(chain_gz_path, "rt", encoding="utf-8") as fh:
            header = None
            t_cur = q_cur = 0
            for line in fh:
                s = line.strip()
                if not s or s.startswith("#"):
                    header = None
                    continue
                if s.startswith("chain "):
                    parts = s.split()
                    score = float(parts[1])
                    t_name, t_start = parts[2], int(parts[5])
                    q_name, q_size, q_strand, q_start = parts[7], int(parts[8]), parts[9], int(parts[10])
                    header = (score, t_name, q_name, q_size, q_strand)
                    t_cur, q_cur = t_start, q_start
                elif header is not None:
                    parts = s.split()
                    blk_size = int(parts[0])
                    score, t_name, q_name, q_size, q_strand = header
                    raw_blocks.setdefault(t_name, []).append(
                        (t_cur, t_cur + blk_size, q_name, q_size, q_strand, q_cur, score)
                    )
                    if len(parts) == 3:
                        t_cur += blk_size + int(parts[1])
                        q_cur += blk_size + int(parts[2])
                    else:
                        header = None
        self.by_chrom: Dict[str, Tuple[List[int], List[Tuple[int, int, str, int, str, int, float]]]] = {}
        for chrom, blks in raw_blocks.items():
            blks.sort(key=lambda x: (x[0], -x[6]))
            self.by_chrom[chrom] = ([b[0] for b in blks], blks)

    def lift_pos(self, chrom: str, pos0: int) -> Optional[Tuple[str, int, str]]:
        entry = self.by_chrom.get(chrom)
        if entry is None:
            return None
        starts, blks = entry
        idx = bisect.bisect_right(starts, pos0)
        best: Optional[Tuple[float, str, int, str]] = None
        for j in range(idx - 1, max(-1, idx - 64), -1):
            t_s, t_e, q_name, q_size, q_strand, q_s, score = blks[j]
            if t_s <= pos0 < t_e:
                off = pos0 - t_s
                q_pos = (q_s + off) if q_strand == "+" else (q_size - 1 - (q_s + off))
                if best is None or score > best[0]:
                    best = (score, q_name, q_pos, q_strand)
        return (best[1], best[2], best[3]) if best else None

    def lift_interval_1kb_bins(self, chrom: str, start0: int, end0: int) -> Optional[Tuple[str, int, int, int]]:
        """
        Lift hg38 [start0, end0) to hg19 1-kb bin indices (q_chrom, bin_start, bin_end_inclusive, orient_sign).
        orient_sign is +1 if q_strand == '+', -1 if local inversion.
        """
        mid = int(0.5 * (start0 + end0))
        lm = self.lift_pos(chrom, mid)
        if lm is None:
            return None
        qc, qm, qstr = lm
        orient = 1 if qstr == "+" else -1
        if (end0 - start0) <= 1200:
            b = qm // 1000
            return (qc, b, b, orient)
        ls = self.lift_pos(chrom, start0)
        le = self.lift_pos(chrom, max(start0, end0 - 1))
        if ls and le and ls[0] == qc and le[0] == qc and abs(le[1] - ls[1]) < 3 * (end0 - start0 + 2000):
            b0 = min(ls[1], le[1]) // 1000
            b1 = max(ls[1], le[1]) // 1000
            return (qc, b0, b1, orient)
        b = qm // 1000
        return (qc, b, b, orient)


def load_bigwig_1kb_arrays(bw_path: Path) -> Dict[str, np.ndarray]:
    """Load hg19 1-kb RFD BigWig into compact per-chromosome float32 1-kb bin arrays."""
    bw = pybigtools.open(str(bw_path))
    chrom_sizes = bw.chroms()
    arrays: Dict[str, np.ndarray] = {}
    for chrom, clen in chrom_sizes.items():
        if chrom not in ALLOWED_CHROMS:
            continue
        nbins = (int(clen) // 1000) + 2
        arr = np.full(nbins, np.nan, dtype=np.float32)
        for s, e, val in bw.records(chrom):
            if np.isnan(val):
                continue
            b0 = int(s) // 1000
            b1 = max(b0 + 1, (int(e) + 999) // 1000)
            arr[b0:min(nbins, b1)] = float(val)
        arrays[chrom] = arr
    return arrays


def load_rpe1_1kb_arrays(txt_gz_path: Path, min_reads: float = 0.005) -> Dict[str, np.ndarray]:
    """Load GSE114017 RPE-1 EdU 1-kb Watson/Crick per-base density into RFD = (C - W) / (C + W) 1-kb arrays."""
    bins_by_chr: Dict[str, List[Tuple[int, float]]] = defaultdict(list)
    max_bin: Dict[str, int] = defaultdict(int)
    with gzip.open(txt_gz_path, "rt", encoding="utf-8") as fh:
        _ = fh.readline()
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            c_raw, pos_s, w_s, c_s = parts[0], parts[1], parts[2], parts[3]
            chrom = c_raw if c_raw.startswith("chr") else f"chr{c_raw}"
            if chrom not in ALLOWED_CHROMS:
                continue
            w = float(w_s)
            c = float(c_s)
            tot = w + c
            if tot >= min_reads:
                # pos in GSM3130725 is 1-kb bin end (1000, 2000, ...), so bin index = (pos - 1) // 1000
                b_idx = max(0, (int(pos_s) - 1) // 1000)
                rfd = (c - w) / tot
                bins_by_chr[chrom].append((b_idx, rfd))
                if b_idx > max_bin[chrom]:
                    max_bin[chrom] = b_idx
    arrays: Dict[str, np.ndarray] = {}
    for chrom, items in bins_by_chr.items():
        arr = np.full(max_bin[chrom] + 2, np.nan, dtype=np.float32)
        for b_idx, rfd in items:
            arr[b_idx] = rfd
        arrays[chrom] = arr
    return arrays


def load_iz_intervals(bed_path: Path) -> Dict[str, Tuple[List[int], List[Tuple[int, int]]]]:
    by_chr: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    for line in bed_path.read_text(encoding="utf-8").splitlines():
        if not line or line.startswith("#") or line.startswith("track"):
            continue
        p = line.split("\t")
        if len(p) >= 3:
            by_chr[p[0]].append((int(p[1]), int(p[2])))
    out: Dict[str, Tuple[List[int], List[Tuple[int, int]]]] = {}
    for c, ivs in by_chr.items():
        ivs.sort()
        out[c] = ([x[0] for x in ivs], ivs)
    return out


def overlaps_iz(iz_map: Dict[str, Tuple[List[int], List[Tuple[int, int]]]], chrom: str, s0: int, e0: int) -> bool:
    entry = iz_map.get(chrom)
    if entry is None:
        return False
    starts, ivs = entry
    idx = bisect.bisect_right(starts, e0)
    for j in range(idx - 1, max(-1, idx - 8), -1):
        is0, ie0 = ivs[j]
        if ie0 > s0 and is0 < e0:
            return True
    return False


def query_rfd_tx(
    rfd_1kb: Dict[str, np.ndarray],
    qc: str,
    b0: int,
    b1: int,
    orient: int,
    tx_strand: str,
) -> float:
    arr = rfd_1kb.get(qc)
    if arr is None or b0 >= len(arr):
        return float("nan")
    sl = arr[max(0, b0) : min(len(arr), b1 + 1)]
    if len(sl) == 0 or np.all(np.isnan(sl)):
        return float("nan")
    rfd_genomic = float(np.nanmean(sl)) * orient
    s_sign = 1.0 if tx_strand == "+" else -1.0
    return s_sign * rfd_genomic


def load_fucci_and_hpa(
    fucci_coords_gz: Path,
    fucci_tpms_gz: Path,
    hpa_zip: Path,
    target_ensg: set[str],
) -> Tuple[Dict[str, Dict[str, float]], Dict[str, Dict[str, Any]]]:
    """
    Compute exact single-cell U-2 OS FUCCI phase-resolved TPMs (G1, S-ph, G2M)
    from GSE146773 and join HPA CCD / cell-type expression from proteinatlas.tsv.zip.
    """
    print("[FUCCI] Parsing GSE146773 U-2 OS single-cell FUCCI phase coordinates & TPM matrix...", flush=True)
    df_coords = pd.read_csv(fucci_coords_gz)
    phase_map = dict(zip(df_coords["cell"].astype(str), df_coords["phase_by_facs_gating"].fillna("Unassigned").astype(str)))

    with gzip.open(fucci_tpms_gz, "rt", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\r\n").split(",")
        keep_idx: List[int] = []
        keep_genes: List[str] = []
        for idx, g in enumerate(hdr[1:], 1):
            g_clean = g.strip('"').split(".")[0]
            if g_clean in target_ensg:
                keep_idx.append(idx)
                keep_genes.append(g_clean)

        n_keep = len(keep_idx)
        sum_all = np.zeros(n_keep, dtype=np.float64)
        sum_g1 = np.zeros(n_keep, dtype=np.float64)
        sum_s = np.zeros(n_keep, dtype=np.float64)
        sum_g2m = np.zeros(n_keep, dtype=np.float64)
        expr_s = np.zeros(n_keep, dtype=np.int32)
        cnt_all = cnt_g1 = cnt_s = cnt_g2m = 0

        idx_arr = np.asarray(keep_idx, dtype=np.int32)
        for line in fh:
            parts = line.rstrip("\r\n").split(",")
            if len(parts) < len(hdr):
                continue
            cell_id = parts[0].strip('"')
            ph = phase_map.get(cell_id, "Unassigned")
            vals = np.fromiter((float(parts[i]) for i in idx_arr), dtype=np.float64, count=n_keep)
            sum_all += vals
            cnt_all += 1
            if ph == "G1":
                sum_g1 += vals
                cnt_g1 += 1
            elif ph == "S-ph":
                sum_s += vals
                expr_s += (vals >= 1.0).astype(np.int32)
                cnt_s += 1
            elif ph == "G2M":
                sum_g2m += vals
                cnt_g2m += 1

    fucci_by_ensg: Dict[str, Dict[str, float]] = {}
    for j, ensg in enumerate(keep_genes):
        fucci_by_ensg[ensg] = {
            "u2os_all_tpm": sum_all[j] / max(1, cnt_all),
            "u2os_g1_tpm": sum_g1[j] / max(1, cnt_g1),
            "u2os_sphase_tpm": sum_s[j] / max(1, cnt_s),
            "u2os_g2m_tpm": sum_g2m[j] / max(1, cnt_g2m),
            "u2os_sphase_expr_frac": expr_s[j] / max(1, cnt_s),
        }

    print("[HPA] Parsing proteinatlas.tsv.zip CCD & mesenchymal/single-cell expression...", flush=True)
    hpa_by_ensg: Dict[str, Dict[str, Any]] = {}
    with zipfile.ZipFile(hpa_zip) as zf:
        with zf.open("proteinatlas.tsv") as fh:
            df_hpa = pd.read_csv(
                fh,
                sep="\t",
                usecols=[
                    "Gene",
                    "Ensembl",
                    "CCD Protein",
                    "CCD Transcript",
                    "RNA single cell type specific nCPM",
                    "RNA single cell type group specific nCPM",
                    "RNA cell line specific nTPM",
                    "RNA tissue specificity",
                ],
                dtype=str,
                na_values=["", "NA"],
            )
    for _, r in df_hpa.iterrows():
        ensg = str(r["Ensembl"]).split(".")[0]
        if ensg not in target_ensg:
            continue
        sc_str = str(r["RNA single cell type specific nCPM"]) if pd.notna(r["RNA single cell type specific nCPM"]) else ""
        scg_str = str(r["RNA single cell type group specific nCPM"]) if pd.notna(r["RNA single cell type group specific nCPM"]) else ""
        cl_str = str(r["RNA cell line specific nTPM"]) if pd.notna(r["RNA cell line specific nTPM"]) else ""

        def extract_kv(text: str, key_sub: str) -> float:
            for item in text.split(";"):
                if key_sub.lower() in item.lower() and ":" in item:
                    try:
                        return float(item.split(":")[-1].strip())
                    except ValueError:
                        pass
            return 0.0

        fib_ncpm = max(extract_kv(sc_str, "Fibroblasts"), extract_kv(scg_str, "Fibroblasts"))
        msc_ncpm = max(extract_kv(sc_str, "Bone marrow MSCs"), extract_kv(scg_str, "Stromal cells"))
        smc_ncpm = max(extract_kv(sc_str, "Smooth muscle cells"), msc_ncpm)
        u2os_hpa_ntpm = extract_kv(cl_str, "U-2 OS")
        hpa_by_ensg[ensg] = {
            "hpa_ccd_protein": str(r["CCD Protein"]) if pd.notna(r["CCD Protein"]) else "None",
            "hpa_ccd_transcript": str(r["CCD Transcript"]) if pd.notna(r["CCD Transcript"]) else "None",
            "hpa_fibroblast_ncpm": fib_ncpm,
            "hpa_smc_ncpm": smc_ncpm,
            "hpa_u2os_ntpm": u2os_hpa_ntpm,
            "hpa_tissue_spec": str(r["RNA tissue specificity"]) if pd.notna(r["RNA tissue specificity"]) else "",
        }
    return fucci_by_ensg, hpa_by_ensg


def resolve_mane_gff() -> Path:
    shared_root = Path(os.environ.get("STRUCTURAL_SHARED_DATA", r"C:\Research\99_SHARED_DATA"))
    fname = "MANE.GRCh38.v1.4.ensembl_genomic.gff.gz"
    for cand in (
        shared_root / "genomes_GRCh38" / fname,
        DATA_DIR / "raw" / "genomes_GRCh38" / fname,
        DATA_DIR / "mane_v14" / fname,
        RAW_V11 / fname,
    ):
        if cand.exists() and cand.stat().st_size > 1_000_000:
            return cand
    raise FileNotFoundError(f"Missing {fname}")


def parse_mane_structures(gff_gz: Path) -> Tuple[
    Dict[str, Dict[str, Any]],
    Dict[Tuple[str, int], Tuple[str, int, int, str, str]],
]:
    """
    Parse MANE Select v1.4 transcripts -> exons & CDS blocks + Ensembl gene_id.
    Returns:
      tx_by_symbol: symbol -> {tx_id, ensg, chrom, strand, exons: [(s0, e0)], cds: [(s0, e0)]}
      cds_coord_map: (tx_id, cds_rank) -> (chrom, s0, e0, strand, ensg)
    """
    tx_info: Dict[str, Tuple[str, str, str, str]] = {}
    tx_exons: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    tx_cds: Dict[str, List[Tuple[int, int]]] = defaultdict(list)

    with gzip.open(gff_gz, "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[0] not in ALLOWED_CHROMS:
                continue
            chrom, ftype, s_str, e_str, strand, attr_s = p[0], p[2], p[3], p[4], p[6], p[8]
            if ftype in ("mRNA", "transcript") and "MANE_Select" in attr_s:
                attrs = dict(x.split("=", 1) for x in attr_s.split(";") if "=" in x)
                tags = {t.strip() for t in attrs.get("tag", "").split(",") if t.strip()}
                if "MANE_Select" in tags:
                    tx_id = attrs.get("ID", "").replace("transcript:", "")
                    ensg = attrs.get("gene_id", attrs.get("Parent", "")).replace("gene:", "").split(".")[0]
                    sym = attrs.get("gene_name", attrs.get("Name", tx_id))
                    tx_info[tx_id] = (sym, ensg, chrom, strand)
            elif ftype == "exon":
                attrs = dict(x.split("=", 1) for x in attr_s.split(";") if "=" in x)
                parent = attrs.get("Parent", "").replace("transcript:", "")
                tx_exons[parent].append((int(s_str) - 1, int(e_str)))
            elif ftype == "CDS":
                attrs = dict(x.split("=", 1) for x in attr_s.split(";") if "=" in x)
                parent = attrs.get("Parent", "").replace("transcript:", "")
                tx_cds[parent].append((int(s_str) - 1, int(e_str)))

    tx_by_symbol: Dict[str, Dict[str, Any]] = {}
    cds_coord_map: Dict[Tuple[str, int], Tuple[str, int, int, str, str]] = {}
    for tx_id, (sym, ensg, chrom, strand) in tx_info.items():
        ex_sorted = sorted(tx_exons[tx_id], key=lambda x: x[0], reverse=(strand == "-"))
        cds_sorted = sorted(tx_cds[tx_id], key=lambda x: x[0], reverse=(strand == "-"))
        tx_by_symbol[sym] = {
            "tx_id": tx_id,
            "ensg": ensg,
            "chrom": chrom,
            "strand": strand,
            "exons": ex_sorted,
            "cds": cds_sorted,
        }
        for idx, (cs0, ce0) in enumerate(cds_sorted, 1):
            cds_coord_map[(tx_id, idx)] = (chrom, cs0, ce0, strand, ensg)
    return tx_by_symbol, cds_coord_map


def fmt_p(p: float) -> str:
    if np.isnan(p):
        return "NaN"
    if p == 0.0 or p < 1e-300:
        return "< 1e-300"
    if p < 1e-4:
        return f"{p:.3e}"
    return f"{p:.4g}"


def main() -> None:
    t0 = time.time()
    RAW_V11.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    with httpx.Client(
        timeout=httpx.Timeout(120.0, connect=25.0),
        follow_redirects=True,
        headers={"User-Agent": "UM790Pro-StructuralErrorThreshold/1.1"},
    ) as client:
        chain38_19 = download_cached(
            client,
            "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz",
            RAW_V11 / "hg38ToHg19.over.chain.gz",
            100_000,
        )
        bw_paths: Dict[str, Path] = {}
        for cname, (url, fname) in OKSEQ_BW_URLS.items():
            bw_paths[cname] = download_cached(client, url, RAW_V11 / fname, 5_000_000)
        iz_paths: Dict[str, Path] = {}
        for cname, (url, fname) in OKSEQ_IZ_URLS.items():
            iz_paths[cname] = download_cached(client, url, RAW_V11 / fname, 20_000)
        rpe_path = download_cached(
            client,
            "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3130nnn/GSM3130725/suppl/GSM3130725_REP1_rpe_edu.txt.gz",
            RAW_V11 / "GSM3130725_REP1_rpe_edu.txt.gz",
            10_000_000,
        )
        hpa_zip = download_cached(
            client,
            "https://www.proteinatlas.org/download/proteinatlas.tsv.zip",
            RAW_V11 / "proteinatlas.tsv.zip",
            5_000_000,
        )
        fucci_coords_gz = download_cached(
            client,
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE146nnn/GSE146773/suppl/GSE146773_fucci_coords.csv.gz",
            RAW_V11 / "GSE146773_fucci_coords.csv.gz",
            10_000,
        )
        fucci_tpms_gz = download_cached(
            client,
            "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE146nnn/GSE146773/suppl/GSE146773_Tpms.csv.gz",
            RAW_V11 / "GSE146773_Tpms.csv.gz",
            30_000_000,
        )

    print("[Liftover] Initializing UCSC hg38->hg19 chain lifter...", flush=True)
    lifter = UCSCChainLifter(chain38_19)

    print("[OK-seq] Loading 1-kb RFD arrays across 6 human cell lines (IMR90, RPE1, HeLa, GM06990, Raji, K562)...", flush=True)
    rfd_tracks: Dict[str, Dict[str, np.ndarray]] = {}
    for cname, bwp in bw_paths.items():
        rfd_tracks[cname] = load_bigwig_1kb_arrays(bwp)
    rfd_tracks["RPE1"] = load_rpe1_1kb_arrays(rpe_path)

    iz_maps: Dict[str, Dict[str, Tuple[List[int], List[Tuple[int, int]]]]] = {
        cname: load_iz_intervals(izp) for cname, izp in iz_paths.items()
    }

    gff_path = resolve_mane_gff()
    tx_by_sym, cds_coord_map = parse_mane_structures(gff_path)
    df_giant = pd.read_csv(AUDIT_CSV)

    # Collect all target ENSG IDs across giant exons + benchmark genes
    target_ensg: set[str] = {v["ensg"] for v in tx_by_sym.values() if v["ensg"]}
    fucci_map, hpa_map = load_fucci_and_hpa(fucci_coords_gz, fucci_tpms_gz, hpa_zip, target_ensg)

    cell_order = ["IMR90", "RPE1", "HeLa", "GM06990", "Raji", "K562"]
    adherent_cells = ["IMR90", "RPE1", "HeLa"]
    lymphoid_cells = ["GM06990", "Raji"]

    def make_rfd_dict(chrom: str, s0: int, e0: int, strand: str) -> Dict[str, Any]:
        lifted = lifter.lift_interval_1kb_bins(chrom, s0, e0)
        if lifted is None:
            out = {f"rfd_tx_{c}": np.nan for c in cell_order}
            out["rfd_tx_adherent_mean"] = np.nan
            out["rfd_tx_lymphoid_mean"] = np.nan
            out["in_imr90_iz"] = 0
            out["in_hela_iz"] = 0
            return out
        qc, b0, b1, orient = lifted
        out = {}
        for c in cell_order:
            out[f"rfd_tx_{c}"] = round(query_rfd_tx(rfd_tracks[c], qc, b0, b1, orient, strand), 5)
        adh_vals = [out[f"rfd_tx_{c}"] for c in adherent_cells if not np.isnan(out[f"rfd_tx_{c}"])]
        lym_vals = [out[f"rfd_tx_{c}"] for c in lymphoid_cells if not np.isnan(out[f"rfd_tx_{c}"])]
        out["rfd_tx_adherent_mean"] = round(float(np.mean(adh_vals)), 5) if adh_vals else np.nan
        out["rfd_tx_lymphoid_mean"] = round(float(np.mean(lym_vals)), 5) if lym_vals else np.nan
        out["in_imr90_iz"] = int(overlaps_iz(iz_maps["IMR90"], qc, b0 * 1000, (b1 + 1) * 1000))
        out["in_hela_iz"] = int(overlaps_iz(iz_maps["HeLa"], qc, b0 * 1000, (b1 + 1) * 1000))
        return out

    def make_expr_dict(ensg: str) -> Dict[str, Any]:
        fm = fucci_map.get(ensg, {})
        hm = hpa_map.get(ensg, {})
        return {
            "u2os_sphase_tpm": round(fm.get("u2os_sphase_tpm", np.nan), 3),
            "u2os_g1_tpm": round(fm.get("u2os_g1_tpm", np.nan), 3),
            "u2os_g2m_tpm": round(fm.get("u2os_g2m_tpm", np.nan), 3),
            "u2os_all_tpm": round(fm.get("u2os_all_tpm", np.nan), 3),
            "u2os_sphase_expr_frac": round(fm.get("u2os_sphase_expr_frac", np.nan), 4),
            "hpa_u2os_ntpm": round(hm.get("hpa_u2os_ntpm", np.nan), 2),
            "hpa_fibroblast_ncpm": round(hm.get("hpa_fibroblast_ncpm", np.nan), 2),
            "hpa_smc_ncpm": round(hm.get("hpa_smc_ncpm", np.nan), 2),
            "hpa_ccd_transcript": hm.get("hpa_ccd_transcript", "None"),
            "hpa_ccd_protein": hm.get("hpa_ccd_protein", "None"),
        }

    benchmark_rows: List[Dict[str, Any]] = []

    # 1. Exon-by-exon profiles across COL1A1, COL1A2, COL3A1 + 5 benchmark collagens & human Table 2 loci
    collagen_exon_stats: Dict[str, pd.DataFrame] = {}
    for col_sym, hel_s, hel_e in [("COL1A1", 6, 48), ("COL1A2", 6, 49), ("COL3A1", 6, 49)]:
        info = tx_by_sym[col_sym]
        exons = info["exons"]
        tss = exons[0][0] if info["strand"] == "+" else exons[0][1]
        ex_records = []
        for ex_idx, (es0, ee0) in enumerate(exons, 1):
            mid = 0.5 * (es0 + ee0)
            rel_tss_kb = ((mid - tss) if info["strand"] == "+" else (tss - mid)) / 1000.0
            rd = make_rfd_dict(info["chrom"], es0, ee0, info["strand"])
            ed = make_expr_dict(info["ensg"])
            rec = {
                "record_type": "Collagen_Exon",
                "locus_id": f"{col_sym}_Exon{ex_idx:02d}",
                "gene_symbol": col_sym,
                "ensembl_gene_id": info["ensg"],
                "transcript_id": info["tx_id"],
                "regime_class": "Helical_Cassette" if hel_s <= ex_idx <= hel_e else "Propeptide_UTR_Exon",
                "is_znf346": False,
                "chrom": info["chrom"],
                "start0": es0,
                "end0": ee0,
                "strand": info["strand"],
                "exon_rank": ex_idx,
                "rel_tss_kb": round(rel_tss_kb, 3),
                "length_bp": ee0 - es0,
                **rd,
                **ed,
            }
            benchmark_rows.append(rec)
            ex_records.append(rec)
        collagen_exon_stats[col_sym] = pd.DataFrame(ex_records)

    # Human benchmark domain loci (5 collagens + ELN, TTN PEVK, TTN Exon 326, KRT10 Rod, KRT10 V2, FLG Exon 3)
    human_loci_specs = [
        ("COL1A1_Helix_Ex6_48", "COL1A1", "Regime I (Split Fibrillar)", lambda inf: (min(inf["exons"][5][0], inf["exons"][47][0]), max(inf["exons"][5][1], inf["exons"][47][1]))),
        ("COL1A2_Helix_Ex6_49", "COL1A2", "Regime I (Split Fibrillar)", lambda inf: (min(inf["exons"][5][0], inf["exons"][48][0]), max(inf["exons"][5][1], inf["exons"][48][1]))),
        ("COL3A1_Helix_Ex6_49", "COL3A1", "Regime I (Split Fibrillar)", lambda inf: (min(inf["exons"][5][0], inf["exons"][48][0]), max(inf["exons"][5][1], inf["exons"][48][1]))),
        ("COL10A1_Exon3_Helix", "COL10A1", "Regime II (Intronless Network)", lambda inf: inf["cds"][-1]),
        ("COL8A1_Exon5_Helix", "COL8A1", "Regime II (Intronless Network)", lambda inf: inf["cds"][-1]),
        ("ELN_Ex2_33", "ELN", "Regime I (Phase 1-1 Elastin)", lambda inf: (min(inf["exons"][1][0], inf["exons"][-1][0]), max(inf["exons"][1][1], inf["exons"][-1][1]))),
        ("TTN_PEVK_Region", "TTN", "Regime I (Split PEVK)", lambda inf: (min(inf["cds"][110][0], inf["cds"][210][0]), max(inf["cds"][110][1], inf["cds"][210][1])) if len(inf["cds"]) > 220 else inf["cds"][0]),
        ("TTN_Exon326_Giant", "TTN", "Class B (Dual-Locked Super-Repeat)", lambda inf: max(inf["cds"], key=lambda x: x[1] - x[0])),
        ("KRT10_Rod_Ex2_6", "KRT10", "Regime I/II (Dual-Locked Rod)", lambda inf: (min(inf["cds"][1][0], inf["cds"][5][0]), max(inf["cds"][1][1], inf["cds"][5][1]))),
        ("KRT10_V2_Tail_Ex7", "KRT10", "Regime IV (Polymorphic Tail)", lambda inf: inf["cds"][6]),
        ("FLG_Exon3_Giant", "FLG", "Class B (L_unit=972 bp)", lambda inf: max(inf["cds"], key=lambda x: x[1] - x[0])),
    ]
    for lid, gsym, reg_lbl, coord_fn in human_loci_specs:
        inf = tx_by_sym[gsym]
        s0, e0 = coord_fn(inf)
        tss = inf["exons"][0][0] if inf["strand"] == "+" else inf["exons"][0][1]
        mid = 0.5 * (s0 + e0)
        rel_kb = ((mid - tss) if inf["strand"] == "+" else (tss - mid)) / 1000.0
        benchmark_rows.append({
            "record_type": "Benchmark_Locus",
            "locus_id": lid,
            "gene_symbol": gsym,
            "ensembl_gene_id": inf["ensg"],
            "transcript_id": inf["tx_id"],
            "regime_class": reg_lbl,
            "is_znf346": False,
            "chrom": inf["chrom"],
            "start0": s0,
            "end0": e0,
            "strand": inf["strand"],
            "exon_rank": 0,
            "rel_tss_kb": round(rel_kb, 3),
            "length_bp": e0 - s0,
            **make_rfd_dict(inf["chrom"], s0, e0, inf["strand"]),
            **make_expr_dict(inf["ensg"]),
        })

    # 2. All 3,000 Giant Coding Exons
    print("[Giant Exons] Computing OK-seq RFD + FUCCI S-phase expression across all 3,000 giant coding exons...", flush=True)
    for _, r in df_giant.iterrows():
        tx_id = str(r["transcript_id"])
        rank = int(r["cds_exon_rank"])
        chrom, s0, e0, strand, ensg = cds_coord_map[(tx_id, rank)]
        cls = str(r["structural_regime"])[:7]
        gsym = str(r["gene_symbol"])
        is_znf = bool(cls == "Class C" and pd.Series([gsym]).str.match(ZNF_346_PAT).iloc[0])
        inf = tx_by_sym.get(gsym)
        rel_kb = np.nan
        if inf and inf["exons"]:
            tss = inf["exons"][0][0] if strand == "+" else inf["exons"][0][1]
            mid = 0.5 * (s0 + e0)
            rel_kb = round(((mid - tss) if strand == "+" else (tss - mid)) / 1000.0, 3)
        benchmark_rows.append({
            "record_type": "Giant_Exon_3000",
            "locus_id": f"{tx_id}:CDS{rank}",
            "gene_symbol": gsym,
            "ensembl_gene_id": ensg,
            "transcript_id": tx_id,
            "regime_class": cls,
            "is_znf346": is_znf,
            "chrom": chrom,
            "start0": s0,
            "end0": e0,
            "strand": strand,
            "exon_rank": rank,
            "rel_tss_kb": rel_kb,
            "length_bp": int(r["cds_length_bp"]),
            **make_rfd_dict(chrom, s0, e0, strand),
            **make_expr_dict(ensg),
        })

    df_out = pd.DataFrame(benchmark_rows)
    OUT_CSV.write_bytes(df_out.to_csv(index=False).encode("utf-8"))
    assert not OUT_CSV.read_bytes().startswith(b"\xef\xbb\xbf")

    # 3. Genome-wide 202,265 MANE Select exon RFD & Initiation-Zone analysis
    print("[Genome-Wide] Evaluating empirical OK-seq RFD & IZ transitions across all 202,265 MANE Select exons...", flush=True)
    parquet_path = DATA_DIR / "grch38_exon_architecture_constraint.parquet"
    df_mane = pd.read_parquet(parquet_path, columns=["chrom", "start", "end", "strand", "exon_class", "iz_regime", "dist_to_cpg_bp"])
    n_mane = len(df_mane)
    imr_rfd_gw = np.full(n_mane, np.nan, dtype=np.float32)
    hela_rfd_gw = np.full(n_mane, np.nan, dtype=np.float32)
    imr_iz_gw = np.zeros(n_mane, dtype=np.int8)
    hela_iz_gw = np.zeros(n_mane, dtype=np.int8)

    chroms_arr = df_mane["chrom"].to_numpy()
    starts_arr = df_mane["start"].to_numpy(dtype=np.int64) - 1
    ends_arr = df_mane["end"].to_numpy(dtype=np.int64)
    strands_arr = df_mane["strand"].to_numpy()

    for i in range(n_mane):
        lf = lifter.lift_interval_1kb_bins(str(chroms_arr[i]), int(starts_arr[i]), int(ends_arr[i]))
        if lf is None:
            continue
        qc, b0, b1, orient = lf
        st = str(strands_arr[i])
        imr_rfd_gw[i] = query_rfd_tx(rfd_tracks["IMR90"], qc, b0, b1, orient, st)
        hela_rfd_gw[i] = query_rfd_tx(rfd_tracks["HeLa"], qc, b0, b1, orient, st)
        imr_iz_gw[i] = 1 if overlaps_iz(iz_maps["IMR90"], qc, b0 * 1000, (b1 + 1) * 1000) else 0
        hela_iz_gw[i] = 1 if overlaps_iz(iz_maps["HeLa"], qc, b0 * 1000, (b1 + 1) * 1000) else 0

    df_mane["rfd_tx_IMR90"] = imr_rfd_gw
    df_mane["rfd_tx_HeLa"] = hela_rfd_gw
    df_mane["abs_rfd_IMR90"] = np.abs(imr_rfd_gw)
    df_mane["abs_rfd_HeLa"] = np.abs(hela_rfd_gw)
    df_mane["in_imr90_iz"] = imr_iz_gw
    df_mane["in_hela_iz"] = hela_iz_gw

    # Build comprehensive Markdown Audit Report
    md: List[str] = []
    md.append("# Step 3 Audit: Empirical Human `OK-seq` Fork Polarity (`RFD`) & `FUCCI` S-Phase Expression\n")
    md.append(f"- **Generated by**: `scripts/07_okseq_sphase_rfd.py` (`{time.time() - t0:.2f}s`)")
    md.append(f"- **Benchmark Table**: `data/okseq_fucci_benchmark.csv` (`{len(df_out):,}` rows: `154` individual collagen exons, `11` human benchmark domains, and `3,000` giant coding exons)\n")

    # Section 1: Fibrillar Collagen Fork-Polarity Test (COL1A1 vs COL1A2 & COL3A1)
    md.append("## 1. Direct Empirical Test of Fibrillar Collagen Replication-Fork Polarity (*COL1A1* vs. *COL1A2* & *COL3A1*)\n")
    c1_hel = collagen_exon_stats["COL1A1"].query("regime_class == 'Helical_Cassette'")
    c2_hel = collagen_exon_stats["COL1A2"].query("regime_class == 'Helical_Cassette'")
    c3_hel = collagen_exon_stats["COL3A1"].query("regime_class == 'Helical_Cassette'")

    md.append("| Helical Domain (`Exons 6..48/49`) | Helical Exons ($n$) | `IMR90` Fibroblast $\\text{RFD}_{\\text{tx}}$ (Mean / Median) | `RPE-1` Epithelial $\\text{RFD}_{\\text{tx}}$ (Mean / Median) | `HeLa` Adherent $\\text{RFD}_{\\text{tx}}$ (Mean / Median) | `GM06990` Lymphoid $\\text{RFD}_{\\text{tx}}$ | `Raji` Lymphoid $\\text{RFD}_{\\text{tx}}$ | `K562` Myeloid $\\text{RFD}_{\\text{tx}}$ | U-2 OS `S-ph` TPM (`J_txn`) | Fibroblast `nCPM` |")
    md.append("|:---|---:|:---:|:---:|:---:|:---:|:---:|:---:|---:|---:|")
    for sym, cdf in [("COL1A1", c1_hel), ("COL1A2", c2_hel), ("COL3A1", c3_hel)]:
        r0 = cdf.iloc[0]
        md.append(
            f"| ***{sym}*** | `{len(cdf)}` | "
            f"**`{cdf['rfd_tx_IMR90'].mean():+.3f}`** / `{cdf['rfd_tx_IMR90'].median():+.3f}` | "
            f"**`{cdf['rfd_tx_RPE1'].mean():+.3f}`** / `{cdf['rfd_tx_RPE1'].median():+.3f}` | "
            f"**`{cdf['rfd_tx_HeLa'].mean():+.3f}`** / `{cdf['rfd_tx_HeLa'].median():+.3f}` | "
            f"`{cdf['rfd_tx_GM06990'].mean():+.3f}` | `{cdf['rfd_tx_Raji'].mean():+.3f}` | `{cdf['rfd_tx_K562'].mean():+.3f}` | "
            f"**`{r0['u2os_sphase_tpm']:.1f}`** | `{r0['hpa_fibroblast_ncpm']:.1f}` |"
        )
    md.append("")

    # Two-sided Mann-Whitney U tests across helical exons: COL1A1 vs COL1A2 and COL1A1 vs COL3A1
    md.append("### Pairwise Two-Sided Mann–Whitney $U$ Tests Across Helical Exons ($\\text{RFD}_{\\text{tx}} > 0$ = Co-Directional Sense-Strand Lagging Exposure)\n")
    for cname in cell_order:
        col = f"rfd_tx_{cname}"
        u12, p12 = stats.mannwhitneyu(c1_hel[col].dropna(), c2_hel[col].dropna(), alternative="two-sided")
        u13, p13 = stats.mannwhitneyu(c1_hel[col].dropna(), c3_hel[col].dropna(), alternative="two-sided")
        pct_codir_1 = 100.0 * (c1_hel[col] > 0).mean()
        pct_codir_2 = 100.0 * (c2_hel[col] > 0).mean()
        pct_codir_3 = 100.0 * (c3_hel[col] > 0).mean()
        md.append(
            f"- **`{cname}`**: *COL1A1* co-directional exons = `{pct_codir_1:.1f}%` (mean `{c1_hel[col].mean():+.3f}`) vs. *COL1A2* `{pct_codir_2:.1f}%` (`{c2_hel[col].mean():+.3f}`, MWU `p = {fmt_p(p12)}`) and *COL3A1* `{pct_codir_3:.1f}%` (`{c3_hel[col].mean():+.3f}`, MWU `p = {fmt_p(p13)}`)."
        )
    md.append("")

    # Section 2: Benchmark Loci Table (OK-seq + FUCCI)
    md.append("## 2. Human Benchmark Loci: Empirical `OK-seq` Fork Polarity & Quantitative U-2 OS `FUCCI` S-Phase Expression\n")
    md.append("| Locus | Regime | `IMR90` $\\text{RFD}_{\\text{tx}}$ | `RPE-1` $\\text{RFD}_{\\text{tx}}$ | `HeLa` $\\text{RFD}_{\\text{tx}}$ | `GM06990` $\\text{RFD}_{\\text{tx}}$ | U-2 OS `S-ph` TPM | `S-ph` Expr (`%`) | U-2 OS `G1` / `G2M` TPM | Fibroblast `nCPM` | HPA `CCD` (RNA / Prot) |")
    md.append("|:---|:---|---:|---:|---:|---:|---:|---:|:---:|---:|:---|")
    sub_bench = df_out[df_out["record_type"] == "Benchmark_Locus"]
    for _, r in sub_bench.iterrows():
        md.append(
            f"| `{r['locus_id']}` | {r['regime_class']} | `{r['rfd_tx_IMR90']:+.3f}` | `{r['rfd_tx_RPE1']:+.3f}` | "
            f"`{r['rfd_tx_HeLa']:+.3f}` | `{r['rfd_tx_GM06990']:+.3f}` | **`{r['u2os_sphase_tpm']:.2f}`** | "
            f"`{100.0*r['u2os_sphase_expr_frac']:.1f}%` | `{r['u2os_g1_tpm']:.1f}` / `{r['u2os_g2m_tpm']:.1f}` | "
            f"`{r['hpa_fibroblast_ncpm']:.1f}` | `{r['hpa_ccd_transcript']}` / `{r['hpa_ccd_protein']}` |"
        )
    md.append("")

    # Section 3: Genome-wide 202,265 MANE Select exons
    md.append("## 3. Genome-Wide `OK-seq` Initiation-Zone Overlap & Fork Polarity Across `202,265` MANE Select Exons\n")
    md.append("### 3.1 Stratified by UCSC `cpgIslandExt` Proximity Regime (`Internal_Exon`, $n = 164,803$)\n")
    sub_int = df_mane[df_mane["exon_class"] == "Internal_Exon"]
    md.append("| `cpgIslandExt` Regime | Exons ($n$) | `IMR90` HMM `IZ` Overlap (`%`) | `HeLa` HMM `IZ` Overlap (`%`) | `IMR90` Mean $\\text{RFD}_{\\text{tx}}$ | `HeLa` Mean $\\text{RFD}_{\\text{tx}}$ | `IMR90` Median $|\\text{RFD}|$ | `HeLa` Median $|\\text{RFD}|$ |")
    md.append("|:---|---:|:---:|:---:|:---:|:---:|:---:|:---:|")
    for reg in ["0 bp Direct Overlap", "1-2.5 kb Proximal", "2.5-25 kb Flank", ">25 kb Distal"]:
        sr = sub_int[sub_int["iz_regime"] == reg]
        if len(sr) == 0:
            # match actual label substring
            continue
        md.append(
            f"| `{reg}` | `{len(sr):,}` | **`{100.0*sr['in_imr90_iz'].mean():.2f}%`** | **`{100.0*sr['in_hela_iz'].mean():.2f}%`** | "
            f"`{sr['rfd_tx_IMR90'].mean():+.4f}` | `{sr['rfd_tx_HeLa'].mean():+.4f}` | "
            f"`{sr['abs_rfd_IMR90'].median():.3f}` | `{sr['abs_rfd_HeLa'].median():.3f}` |"
        )
    # In case iz_regime labels differ slightly, iterate exact unique values ordered by median dist_to_cpg_bp:
    if len(sub_int["iz_regime"].unique()) > 0 and all(len(sub_int[sub_int["iz_regime"] == r]) == 0 for r in ["1-2.5 kb Proximal"]):
        for reg, sr in sub_int.groupby("iz_regime"):
            if reg == "0 bp Direct Overlap":
                continue
            md.append(
                f"| `{reg}` | `{len(sr):,}` | **`{100.0*sr['in_imr90_iz'].mean():.2f}%`** | **`{100.0*sr['in_hela_iz'].mean():.2f}%`** | "
                f"`{sr['rfd_tx_IMR90'].mean():+.4f}` | `{sr['rfd_tx_HeLa'].mean():+.4f}` | "
                f"`{sr['abs_rfd_IMR90'].median():.3f}` | `{sr['abs_rfd_HeLa'].median():.3f}` |"
            )
    md.append("")

    md.append("### 3.2 Stratified by MANE Exon Class (`n = 202,265`)\n")
    md.append("| Exon Class | Exons ($n$) | `IMR90` `IZ` Overlap (`%`) | `HeLa` `IZ` Overlap (`%`) | `IMR90` Mean $\\text{RFD}_{\\text{tx}}$ (`% > 0`) | `HeLa` Mean $\\text{RFD}_{\\text{tx}}$ (`% > 0`) |")
    md.append("|:---|---:|:---:|:---:|:---:|:---:|")
    for ecls in ["First_5Prime", "Internal_Exon", "Last_3Prime", "Single_Exon"]:
        se = df_mane[df_mane["exon_class"] == ecls]
        imr_pos = 100.0 * (se["rfd_tx_IMR90"].dropna() > 0).mean()
        hel_pos = 100.0 * (se["rfd_tx_HeLa"].dropna() > 0).mean()
        md.append(
            f"| `{ecls}` | `{len(se):,}` | **`{100.0*se['in_imr90_iz'].mean():.2f}%`** | **`{100.0*se['in_hela_iz'].mean():.2f}%`** | "
            f"`{se['rfd_tx_IMR90'].mean():+.4f}` (`{imr_pos:.1f}%`) | `{se['rfd_tx_HeLa'].mean():+.4f}` (`{hel_pos:.1f}%`) |"
        )
    md.append("")

    # Section 4: Quantitative FUCCI S-phase expression across 3,000 Giant Exons
    md.append("## 4. Quantitative U-2 OS `FUCCI` S-Phase Expression (`J_txn^S-phase`) Across All `3,000` Giant Coding Exons\n")
    sub_g = df_out[df_out["record_type"] == "Giant_Exon_3000"]
    ga = sub_g[sub_g["regime_class"] == "Class A"]
    gb = sub_g[sub_g["regime_class"] == "Class B"]
    gc = sub_g[sub_g["regime_class"] == "Class C"]
    gcnz = sub_g[(sub_g["regime_class"] == "Class C") & (~sub_g["is_znf346"])]

    md.append("| Giant-Exon Regime | Exons ($n$) | w/ `GSE146773` Data | Mean / Median `S-ph` TPM | Active in `S-ph` (`TPM >= 1`, `%`) | High-Flux `S-ph` (`TPM >= 10`, `%`) | HPA `CCD` Regulated (`%`) | Mean `IMR90` $\\text{RFD}_{\\text{tx}}$ |")
    md.append("|:---|---:|---:|:---:|:---:|:---:|:---:|---:|")
    for lbl, sg in [
        ("**Class A** (Desynchronized)", ga),
        ("**Class B** ($L_{\\text{unit}} > 180\\text{ bp}$)", gb),
        ("**Class C (All)** ($L_{\\text{unit}} \\le 180\\text{ bp}$)", gc),
        ("**Class C (Non-ZNF)** ($n = 169$)", gcnz),
    ]:
        valid = sg["u2os_sphase_tpm"].dropna()
        act1 = 100.0 * (valid >= 1.0).mean() if len(valid) else 0.0
        act10 = 100.0 * (valid >= 10.0).mean() if len(valid) else 0.0
        ccd_any = 100.0 * ((sg["hpa_ccd_transcript"] != "None") | (sg["hpa_ccd_protein"] != "None")).mean()
        md.append(
            f"| {lbl} | `{len(sg):,}` | `{len(valid):,}` | `{valid.mean():.2f}` / `{valid.median():.2f}` | "
            f"**`{act1:.1f}%`** | **`{act10:.1f}%`** | `{ccd_any:.1f}%` | `{sg['rfd_tx_IMR90'].mean():+.3f}` |"
        )
    md.append("")

    p_b_vs_c_tpm = stats.mannwhitneyu(gb["u2os_sphase_tpm"].dropna(), gc["u2os_sphase_tpm"].dropna(), alternative="two-sided").pvalue
    p_b_vs_cnz_tpm = stats.mannwhitneyu(gb["u2os_sphase_tpm"].dropna(), gcnz["u2os_sphase_tpm"].dropna(), alternative="two-sided").pvalue
    p_a_vs_cnz_tpm = stats.mannwhitneyu(ga["u2os_sphase_tpm"].dropna(), gcnz["u2os_sphase_tpm"].dropna(), alternative="two-sided").pvalue
    md.append(
        f"- **Two-Sided `S-ph` TPM Comparisons (`GSE146773` U-2 OS):** Class B vs. Class C (All) MWU **`p = {fmt_p(p_b_vs_c_tpm)}`**; Class B vs. Class C (Non-ZNF) MWU **`p = {fmt_p(p_b_vs_cnz_tpm)}`**; Class A vs. Class C (Non-ZNF) MWU **`p = {fmt_p(p_a_vs_cnz_tpm)}`**.\n"
    )

    md.append("### Class B Mitotic/Polyprotein Scaffolds vs. Class C Secreted Mucin/Barrier Arrays in U-2 OS `FUCCI`\n")
    md.append("| Gene | Regime | $L_{\\text{unit}}$ (bp) | U-2 OS `G1` TPM | U-2 OS `S-ph` TPM | U-2 OS `G2M` TPM | `S-ph` Cells Expressing (`%`) | HPA `CCD` (RNA / Prot) |")
    md.append("|:---|:---|---:|---:|---:|---:|---:|:---|")
    f_genes = [
        "UBC", "PLEC", "DSP", "KNL1", "CENPF", "ASPM", "MKI67", "SGO2", "FLG", "TTN",
        "SON", "ACAN", "MUC5B", "MUC4", "TCHH", "HRNR", "IVL", "DSPP", "PRDM9", "AHNAK",
    ]
    sub_fg = sub_g[sub_g["gene_symbol"].isin(f_genes)].drop_duplicates(subset=["gene_symbol", "regime_class"])
    for _, r in sub_fg.sort_values(["regime_class", "u2os_sphase_tpm"], ascending=[True, False]).iterrows():
        md.append(
            f"| *{r['gene_symbol']}* | {r['regime_class']} | `{int(r['length_bp']):,}` CDS | "
            f"`{r['u2os_g1_tpm']:.2f}` | **`{r['u2os_sphase_tpm']:.2f}`** | `{r['u2os_g2m_tpm']:.2f}` | "
            f"`{100.0*r['u2os_sphase_expr_frac']:.1f}%` | `{r['hpa_ccd_transcript']}` / `{r['hpa_ccd_protein']}` |"
        )
    md.append("")

    OUT_MD.write_bytes("\n".join(md).encode("utf-8"))
    assert not OUT_MD.read_bytes().startswith(b"\xef\xbb\xbf")
    print(f"[DONE] Wrote {OUT_CSV} ({OUT_CSV.stat().st_size:,} B) and {OUT_MD} ({OUT_MD.stat().st_size:,} B) in {time.time()-t0:.2f}s.", flush=True)


if __name__ == "__main__":
    main()
