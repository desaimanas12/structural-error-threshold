#!/usr/bin/env python3
"""
10_uniprot_germline_and_continuous_audit.py
===========================================
Closes three referee critiques of the giant-exon regime analysis without manual curation:

  1. Threshold-free continuous regression across all 3,000 UTR-stripped giant coding exons:
     Spearman correlations plus multivariable logistic (IRLS, Wald) and OLS (HC3-robust)
     models predicting (a) pure PacBio HiFi coding-VNTR polymorphism and long-read
     catalog VNTR polymorphism, and (b) gnomAD v4.1 lof.oe / LOEUF, from continuous
     I_seq_max, log10(cds_length), and (among periodic exons) log10(L_unit).
  2. Blind automated UniProt feature cross-check (all 28 Class B + all 515 Class C exons,
     including the 169 non-ZNF Class C exons): each giant exon's exact CDS peptide is
     located inside the reviewed UniProt canonical sequence, and the fraction of exon
     residues overlapping annotated Coiled coil / axial-rod features vs. Disordered
     (MobiDB-lite) regions is computed. A blind rule (>=25% rod overlap, <50% disordered,
     multimeric SUBUNIT comment) is reported side by side with naive whole-protein
     subunit stoichiometry.
  3. Human mitotic germline expression: Spermatogonia / Spermatocyte / Spermatid nCPM from
     the Human Protein Atlas single-cell RNA matrix, compared against U-2 OS FUCCI S-phase.

Inputs (read-only): data/mane_v14_giant_cds_audit.csv, data/table4_trexplorer_giant_exon_vntrs.csv,
data/okseq_fucci_benchmark.csv, MANE v1.4 GFF3 + RNA FASTA (STRUCTURAL_SHARED_DATA),
data/raw_v11/proteinatlas.tsv.zip, data/raw_v11/rna_single_cell_type.tsv.zip.

Outputs (UTF-8 without BOM):
  - data/uniprot_germline_sensitivity.csv
  - results/uniprot_germline_and_continuous_audit.md
  - data/raw_v11/uniprot_cache.json (gitignored cache)
"""

from __future__ import annotations

import gzip
import json
import math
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
from Bio import Align
from Bio.Align import substitution_matrices
from Bio.Seq import Seq
from scipy import stats

WORKSPACE = Path(__file__).resolve().parent.parent
DATA_DIR = WORKSPACE / "data"
RAW_V11 = DATA_DIR / "raw_v11"
RESULTS_DIR = WORKSPACE / "results"

AUDIT_CSV = DATA_DIR / "mane_v14_giant_cds_audit.csv"
VNTR_CSV = DATA_DIR / "table4_trexplorer_giant_exon_vntrs.csv"
OKSEQ_CSV = DATA_DIR / "okseq_fucci_benchmark.csv"
HPA_ZIP = RAW_V11 / "proteinatlas.tsv.zip"
HPA_SC_ZIP = RAW_V11 / "rna_single_cell_type.tsv.zip"
HPA_SC_URL = "https://www.proteinatlas.org/download/tsv/rna_single_cell_type.tsv.zip"
UNIPROT_CACHE = RAW_V11 / "uniprot_cache.json"
OUT_CSV = DATA_DIR / "uniprot_germline_sensitivity.csv"
OUT_MD = RESULTS_DIR / "uniprot_germline_and_continuous_audit.md"

ALLOWED_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
ZNF_346_PAT = r"^(ZNF|ZFP|ZSCAN|ZKSCAN|ZIK|ZIM|PRDM9|KLF18|MZF1|RBAK)"
USER_AGENT = "UM790Pro-StructuralErrorThreshold/1.1 (UniProt feature audit)"

ROD_DOMAIN_PAT = re.compile(r"IF rod|triple-helical|collagen-like|rod", re.I)
MULTIMER_PAT = re.compile(
    r"homo(?:di|tri|tetra|penta|hexa|oligo|multi)mer|hetero(?:di|tri|tetra|oligo|multi)mer|"
    r"\b(?:di|tri|tetra|oligo|multi)mer\b|coiled[- ]coil (?:di|tri)mer|forms (?:a |an )?(?:di|tri|tetra)mer",
    re.I,
)
GERMLINE_TYPES = [
    "undifferentiated spermatogonia",
    "differentiating spermatogonia",
    "early primary spermatocytes",
    "early spermatids",
]
BLIND_ROD_MIN = 0.25
BLIND_DIS_MAX = 0.50


# ---------------------------------------------------------------------------
# Shared-data resolution & MANE parsing
# ---------------------------------------------------------------------------

def resolve_shared(fname: str) -> Path:
    shared_root = Path(os.environ.get("STRUCTURAL_SHARED_DATA", r"C:\Research\99_SHARED_DATA"))
    for cand in (
        shared_root / "genomes_GRCh38" / fname,
        shared_root / fname,
        DATA_DIR / "raw" / "genomes_GRCh38" / fname,
        DATA_DIR / "mane_v14" / fname,
        RAW_V11 / fname,
    ):
        if cand.exists() and cand.stat().st_size > 1_000_000:
            return cand
    raise FileNotFoundError(f"ABORT: missing {fname}; set STRUCTURAL_SHARED_DATA")


def load_fasta_gz(path: Path) -> Dict[str, str]:
    seqs: Dict[str, str] = {}
    cur: Optional[str] = None
    chunks: List[str] = []
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(chunks).upper()
                cur = line[1:].split()[0].replace("transcript:", "")
                chunks = []
            else:
                chunks.append(line.strip())
    if cur is not None:
        seqs[cur] = "".join(chunks).upper()
    return seqs


def build_exon_peptides(df_giant: pd.DataFrame) -> Dict[Tuple[str, int], Dict[str, Any]]:
    """Exact CDS-offset -> amino-acid interval and translated peptide for every giant exon."""
    gff = resolve_shared("MANE.GRCh38.v1.4.ensembl_genomic.gff.gz")
    rna = load_fasta_gz(resolve_shared("MANE.GRCh38.v1.4.ensembl_rna.fna.gz"))
    wanted = set(df_giant["transcript_id"].astype(str))
    tx_strand: Dict[str, str] = {}
    tx_exons: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    tx_cds: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    with gzip.open(gff, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[0] not in ALLOWED_CHROMS or p[2] not in ("mRNA", "transcript", "exon", "CDS"):
                continue
            attrs = dict(x.split("=", 1) for x in p[8].split(";") if "=" in x)
            if p[2] in ("mRNA", "transcript"):
                tid = attrs.get("ID", "").replace("transcript:", "")
                if tid in wanted:
                    tx_strand[tid] = p[6]
            else:
                parent = attrs.get("Parent", "").replace("transcript:", "")
                if parent in wanted:
                    (tx_exons if p[2] == "exon" else tx_cds)[parent].append((int(p[3]), int(p[4])))

    out: Dict[Tuple[str, int], Dict[str, Any]] = {}
    for tid in wanted:
        strand = tx_strand[tid]
        seq = rna[tid]
        exons = sorted(tx_exons[tid], key=lambda x: x[0], reverse=(strand == "-"))
        cds = sorted(tx_cds[tid], key=lambda x: x[0], reverse=(strand == "-"))
        offs = []
        cum = 0
        for es, ee in exons:
            offs.append((es, ee, cum))
            cum += ee - es + 1
        if cum != len(seq):
            raise RuntimeError(f"ABORT: exon/RNA length mismatch for {tid}")
        parts: List[str] = []
        block_off: List[int] = []
        run = 0
        for cs, ce in cds:
            hit = next(o for o in offs if o[0] <= cs and ce <= o[1])
            es, ee, roff = hit
            rel_s = (cs - es) if strand == "+" else (ee - ce)
            sub = seq[roff + rel_s : roff + rel_s + (ce - cs + 1)]
            parts.append(sub)
            block_off.append(run)
            run += len(sub)
        full_cds = "".join(parts)
        prot = str(Seq(full_cds[: (len(full_cds) // 3) * 3]).translate())
        for rank, (cs, ce) in enumerate(cds, 1):
            c0 = block_off[rank - 1]
            c1 = c0 + (ce - cs + 1)
            aa0 = c0 // 3
            aa1 = min(len(prot), int(math.ceil(c1 / 3.0)))
            out[(tid, rank)] = {
                "aa_start1": aa0 + 1,
                "aa_end1": aa1,
                "peptide": prot[aa0:aa1].rstrip("*"),
                "mane_protein": prot.rstrip("*"),
            }
    return out


# ---------------------------------------------------------------------------
# UniProt REST
# ---------------------------------------------------------------------------

def fetch_uniprot(symbols: List[str]) -> Dict[str, List[Dict[str, Any]]]:
    cache: Dict[str, List[Dict[str, Any]]] = {}
    if UNIPROT_CACHE.exists():
        cache = json.loads(UNIPROT_CACHE.read_text(encoding="utf-8"))
    missing = [s for s in symbols if s not in cache]
    if missing:
        print(f"[UniProt] Querying {len(missing)} gene symbols (reviewed human entries)...", flush=True)
    fields = "accession,gene_primary,gene_synonym,length,sequence,ft_coiled,ft_region,ft_repeat,ft_domain,cc_subunit"
    with httpx.Client(timeout=httpx.Timeout(60.0, connect=20.0), headers={"User-Agent": USER_AGENT}) as client:
        for i in range(0, len(missing), 40):
            batch = missing[i : i + 40]
            q = "(" + " OR ".join(f"gene_exact:{s}" for s in batch) + ") AND organism_id:9606 AND reviewed:true"
            data = None
            for attempt in range(5):
                try:
                    r = client.get(
                        "https://rest.uniprot.org/uniprotkb/search",
                        params={"query": q, "fields": fields, "format": "json", "size": 500},
                    )
                    if r.status_code == 429:
                        time.sleep(3.0 * (attempt + 1))
                        continue
                    r.raise_for_status()
                    data = r.json()
                    break
                except Exception as exc:  # pragma: no cover - network retry path
                    print(f"  [Retry {attempt + 1}] {exc}", flush=True)
                    time.sleep(2.0 * (attempt + 1))
            if data is None:
                raise RuntimeError("ABORT: UniProt REST query failed after 5 retries")
            for s in batch:
                cache.setdefault(s, [])
            for e in data.get("results", []):
                names = set()
                for g in e.get("genes", []):
                    if "geneName" in g:
                        names.add(g["geneName"]["value"])
                    for syn in g.get("synonyms", []):
                        names.add(syn["value"])
                slim = {
                    "accession": e["primaryAccession"],
                    "gene_names": sorted(names),
                    "sequence": e["sequence"]["value"],
                    "features": [
                        {
                            "type": f["type"],
                            "start": f["location"]["start"].get("value"),
                            "end": f["location"]["end"].get("value"),
                            "description": f.get("description", ""),
                        }
                        for f in e.get("features", [])
                        if f["type"] in ("Coiled coil", "Region", "Repeat", "Domain")
                    ],
                    "subunit": " ".join(
                        t["value"]
                        for c in e.get("comments", [])
                        if c.get("commentType") == "SUBUNIT"
                        for t in c.get("texts", [])
                    ),
                }
                for s in batch:
                    if s in names and all(x["accession"] != slim["accession"] for x in cache[s]):
                        cache[s].append(slim)
            UNIPROT_CACHE.write_bytes(json.dumps(cache, indent=1).encode("utf-8"))
            time.sleep(0.3)
    return cache


def locate_peptide(peptide: str, target: str, aligner: Align.PairwiseAligner) -> Tuple[Optional[int], Optional[int], float, str]:
    """Return (start1, end1, identity, method) of the exon peptide inside a UniProt sequence."""
    if not peptide:
        return (None, None, 0.0, "empty")
    pos = target.find(peptide)
    if pos >= 0:
        return (pos + 1, pos + len(peptide), 100.0, "exact")
    k = min(25, max(8, len(peptide) // 4))
    s_hit = target.find(peptide[:k])
    e_hit = target.find(peptide[-k:])
    if s_hit >= 0 and e_hit >= 0 and e_hit + k > s_hit:
        start, end = s_hit + 1, e_hit + k
        seg = target[start - 1 : end]
        aln = aligner.align(peptide, seg)[0]
        ident = 100.0 * sum(a == b for a, b in zip(*_aligned_strings(aln))) / max(1, len(peptide))
        return (start, end, round(ident, 2), "anchored")
    if len(peptide) * len(target) > 60_000_000:
        return (None, None, 0.0, "too_large_unanchored")
    aln = aligner.align(peptide, target)[0]
    coords = aln.aligned[1]
    if len(coords) == 0:
        return (None, None, 0.0, "no_alignment")
    start = int(coords[0][0]) + 1
    end = int(coords[-1][1])
    ident = 100.0 * sum(a == b for a, b in zip(*_aligned_strings(aln))) / max(1, len(peptide))
    return (start, end, round(ident, 2), "local_alignment")


def _aligned_strings(aln: Align.Alignment) -> Tuple[str, str]:
    # Reconstruct gap-free aligned blocks from coordinate pairs
    a_seq, b_seq = aln.sequences[0], aln.sequences[1]
    xa: List[str] = []
    xb: List[str] = []
    for (a0, a1), (b0, b1) in zip(aln.aligned[0], aln.aligned[1]):
        xa.append(str(a_seq[a0:a1]))
        xb.append(str(b_seq[b0:b1]))
    return ("".join(xa), "".join(xb))


def interval_cover_fraction(lo: int, hi: int, ivs: List[Tuple[int, int]]) -> float:
    if hi < lo:
        return 0.0
    mask = np.zeros(hi - lo + 1, dtype=bool)
    for a, b in ivs:
        if a is None or b is None:
            continue
        s, e = max(lo, int(a)), min(hi, int(b))
        if s <= e:
            mask[s - lo : e - lo + 1] = True
    return float(mask.mean())


# ---------------------------------------------------------------------------
# Regression utilities (numpy-only, deterministic)
# ---------------------------------------------------------------------------

def zscore(x: np.ndarray) -> np.ndarray:
    return (x - x.mean()) / x.std(ddof=0)


def logit_irls(X: np.ndarray, y: np.ndarray, names: List[str], max_iter: int = 100) -> Dict[str, Any]:
    Xc = np.column_stack([np.ones(len(y)), X])
    b = np.zeros(Xc.shape[1])
    converged = False
    for _ in range(max_iter):
        eta = Xc @ b
        p = 1.0 / (1.0 + np.exp(-eta))
        w = np.clip(p * (1 - p), 1e-10, None)
        z = eta + (y - p) / w
        b_new = np.linalg.solve(Xc.T @ (Xc * w[:, None]), Xc.T @ (w * z))
        if np.max(np.abs(b_new - b)) < 1e-9:
            b = b_new
            converged = True
            break
        b = b_new
    p = 1.0 / (1.0 + np.exp(-(Xc @ b)))
    w = np.clip(p * (1 - p), 1e-10, None)
    cov = np.linalg.inv(Xc.T @ (Xc * w[:, None]))
    se = np.sqrt(np.diag(cov))
    zval = b / se
    pval = 2 * stats.norm.sf(np.abs(zval))
    eps = 1e-12
    ll = float(np.sum(y * np.log(p + eps) + (1 - y) * np.log(1 - p + eps)))
    p0 = y.mean()
    ll0 = float(len(y) * (p0 * math.log(p0) + (1 - p0) * math.log(1 - p0)))
    lr = 2 * (ll - ll0)
    return {
        "n": int(len(y)),
        "events": int(y.sum()),
        "converged": converged,
        "max_abs_beta": float(np.max(np.abs(b[1:]))),
        "coef": {nm: {"OR_per_SD": float(math.exp(b[i + 1])), "z": float(zval[i + 1]), "p": float(pval[i + 1])} for i, nm in enumerate(names)},
        "mcfadden_r2": float(1 - ll / ll0),
        "lr_p": float(stats.chi2.sf(lr, X.shape[1])),
    }


def ols_hc3(X: np.ndarray, y: np.ndarray, names: List[str]) -> Dict[str, Any]:
    Xc = np.column_stack([np.ones(len(y)), X])
    xtx_inv = np.linalg.inv(Xc.T @ Xc)
    b = xtx_inv @ Xc.T @ y
    e = y - Xc @ b
    h = np.einsum("ij,jk,ik->i", Xc, xtx_inv, Xc)
    meat = Xc.T @ (Xc * (e**2 / (1 - h) ** 2)[:, None])
    cov = xtx_inv @ meat @ xtx_inv
    se = np.sqrt(np.diag(cov))
    tval = b / se
    dfree = len(y) - Xc.shape[1]
    pval = 2 * stats.t.sf(np.abs(tval), dfree)
    r2 = 1 - float(e @ e) / float(((y - y.mean()) ** 2).sum())
    return {
        "n": int(len(y)),
        "r2": r2,
        "coef": {nm: {"beta_per_SD": float(b[i + 1]), "t": float(tval[i + 1]), "p": float(pval[i + 1])} for i, nm in enumerate(names)},
    }


def fmt_p(p: float) -> str:
    if p is None or (isinstance(p, float) and np.isnan(p)):
        return "NaN"
    if p < 1e-300:
        return "< 1e-300"
    if p < 1e-4:
        return f"{p:.3e}"
    return f"{p:.4g}"


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.time()
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    df_a = pd.read_csv(AUDIT_CSV)
    df_v = pd.read_csv(VNTR_CSV)
    df_o = pd.read_csv(OKSEQ_CSV)
    df_o = df_o[df_o["record_type"] == "Giant_Exon_3000"].copy()
    if not (len(df_a) == len(df_v) == len(df_o) == 3000):
        raise RuntimeError("ABORT: expected 3,000 giant exons in all inputs")

    key_cols = ["transcript_id", "cds_exon_rank"]
    df_o["cds_exon_rank"] = df_o["exon_rank"].astype(int)
    df = df_v.merge(
        df_o[key_cols + ["ensembl_gene_id", "u2os_sphase_tpm", "u2os_sphase_expr_frac", "hpa_ccd_transcript", "hpa_ccd_protein"]],
        on=key_cols,
        how="left",
        validate="one_to_one",
    )
    df = df.merge(df_a[key_cols + ["lof.oe", "loeuf"]].rename(columns={"loeuf": "loeuf_audit"}), on=key_cols, how="left", validate="one_to_one")
    assert np.allclose(df["loeuf"].fillna(-1), df["loeuf_audit"].fillna(-1))
    df["is_znf"] = df["gene_symbol"].str.match(ZNF_346_PAT)

    # ------------------------------------------------------------------
    # PART 1: Threshold-free continuous regression
    # ------------------------------------------------------------------
    print("[1/3] Continuous threshold-free regressions across 3,000 giant exons...", flush=True)
    df["log10_cds"] = np.log10(df["cds_length_bp"].astype(float))
    df["log10_Lunit"] = np.log10(df["L_unit_delta_min_bp"].astype(float))
    df["I_seq_max"] = df["max_180bp_I_seq_pct"].astype(float)

    cont: Dict[str, Any] = {"spearman": {}, "logit": {}, "ols": {}}
    for outcome in ["has_hprc_poly_vntr", "has_t2t_or_hifi_poly_vntr", "lof_oe", "loeuf"]:
        sub = df[["I_seq_max", outcome]].dropna()
        rho, p = stats.spearmanr(sub["I_seq_max"], sub[outcome])
        cont["spearman"][f"I_seq_max~{outcome}"] = {"n": len(sub), "rho": float(rho), "p": float(p)}
    per = df[df["L_unit_delta_min_bp"].notna()]
    for outcome in ["has_hprc_poly_vntr", "lof_oe", "loeuf"]:
        sub = per[["log10_Lunit", outcome]].dropna()
        rho, p = stats.spearmanr(sub["log10_Lunit"], sub[outcome])
        cont["spearman"][f"log10_Lunit~{outcome} (periodic n=543)"] = {"n": len(sub), "rho": float(rho), "p": float(p)}

    def run_logit(frame: pd.DataFrame, outcome: str, preds: List[str], label: str) -> None:
        sub = frame[[outcome] + preds].dropna()
        X = np.column_stack([zscore(sub[c].astype(float).to_numpy()) for c in preds])
        cont["logit"][label] = logit_irls(X, sub[outcome].astype(float).to_numpy(), preds)

    def run_ols(frame: pd.DataFrame, outcome: str, preds: List[str], label: str) -> None:
        sub = frame[[outcome] + preds].dropna()
        X = np.column_stack([zscore(sub[c].astype(float).to_numpy()) for c in preds])
        cont["ols"][label] = ols_hc3(X, sub[outcome].astype(float).to_numpy(), preds)

    df["is_znf_f"] = df["is_znf"].astype(float)
    run_logit(df, "has_hprc_poly_vntr", ["I_seq_max", "log10_cds"], "M1 HPRC256 poly VNTR ~ I_seq_max + log10(CDS) [all 3,000]")
    run_logit(df, "has_hprc_poly_vntr", ["I_seq_max", "log10_cds", "is_znf_f"], "M2 HPRC256 poly VNTR ~ I_seq_max + log10(CDS) + ZNF [all 3,000]")
    run_logit(df, "has_t2t_or_hifi_poly_vntr", ["I_seq_max", "log10_cds", "is_znf_f"], "M3 Long-read catalog poly VNTR ~ I_seq_max + log10(CDS) + ZNF [all 3,000]")
    run_logit(per, "has_hprc_poly_vntr", ["I_seq_max", "log10_Lunit", "log10_cds"], "M4 HPRC256 poly VNTR ~ I_seq_max + log10(L_unit) + log10(CDS) [periodic n=543]")
    cond = df[df["vntr_catalog_count"] > 0]
    run_logit(cond, "has_hprc_poly_vntr", ["I_seq_max", "log10_cds"], "M5 HPRC256 poly VNTR | >=1 cataloged VNTR (circularity control)")
    run_ols(df, "lof_oe", ["I_seq_max", "log10_cds"], "O1 lof.oe ~ I_seq_max + log10(CDS) [all]")
    run_ols(df, "lof_oe", ["I_seq_max", "log10_cds", "is_znf_f"], "O2 lof.oe ~ I_seq_max + log10(CDS) + ZNF [all]")
    run_ols(df, "loeuf", ["I_seq_max", "log10_cds", "is_znf_f"], "O3 LOEUF ~ I_seq_max + log10(CDS) + ZNF [all]")
    run_ols(df[~df["is_znf"]], "lof_oe", ["I_seq_max", "log10_cds"], "O4 lof.oe ~ I_seq_max + log10(CDS) [non-ZNF only]")
    run_ols(df[~df["is_znf"]], "loeuf", ["I_seq_max", "log10_cds"], "O5 LOEUF ~ I_seq_max + log10(CDS) [non-ZNF only]")
    run_ols(per, "loeuf", ["I_seq_max", "log10_Lunit", "log10_cds"], "O6 LOEUF ~ I_seq_max + log10(L_unit) + log10(CDS) [periodic n=543]")
    run_ols(per[~per["is_znf"]], "loeuf", ["I_seq_max", "log10_Lunit", "log10_cds"], "O7 LOEUF ~ I_seq_max + log10(L_unit) + log10(CDS) [periodic non-ZNF]")

    # Within-Class-A gradient (are desynchronized exons near 70% already more polymorphic/relaxed?)
    ca = df[df["regime_class"] == "Class A"]
    rho_a, p_a = stats.spearmanr(ca["I_seq_max"], ca["lof_oe"], nan_policy="omit")
    cont["spearman"]["Within Class A: I_seq_max~lof_oe"] = {"n": int(ca["lof_oe"].notna().sum()), "rho": float(rho_a), "p": float(p_a)}

    # ------------------------------------------------------------------
    # PART 2: Blind UniProt feature cross-check
    # ------------------------------------------------------------------
    print("[2/3] Blind UniProt feature mapping across Class B + Class C giant exons...", flush=True)
    bc = df[df["regime_class"].isin(["Class B", "Class C"])].copy()
    pep_map = build_exon_peptides(bc)
    symbols = sorted(bc["gene_symbol"].unique().tolist())
    uni = fetch_uniprot(symbols)

    aligner = Align.PairwiseAligner()
    aligner.mode = "local"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10
    aligner.extend_gap_score = -0.5

    u_rows: List[Dict[str, Any]] = []
    for _, r in bc.iterrows():
        key = (r["transcript_id"], int(r["cds_exon_rank"]))
        pinfo = pep_map[key]
        pep = pinfo["peptide"]
        entries = uni.get(r["gene_symbol"], [])
        best = None
        for ent in entries:
            s1, e1, ident, method = locate_peptide(pep, ent["sequence"], aligner)
            if s1 is None:
                continue
            score = (ident, ent["gene_names"][0] == r["gene_symbol"] if ent["gene_names"] else False)
            if best is None or score > best[0]:
                best = (score, ent, s1, e1, ident, method)
        rec: Dict[str, Any] = {
            "transcript_id": r["transcript_id"],
            "cds_exon_rank": int(r["cds_exon_rank"]),
            "mane_aa_start": pinfo["aa_start1"],
            "mane_aa_end": pinfo["aa_end1"],
            "uniprot_accession": None,
            "uniprot_aa_start": None,
            "uniprot_aa_end": None,
            "uniprot_map_identity_pct": np.nan,
            "uniprot_map_method": "no_reviewed_entry" if not entries else "unmapped",
            "frac_coiled_coil": np.nan,
            "frac_axial_rod": np.nan,
            "frac_disordered": np.nan,
            "frac_repeat_feature": np.nan,
            "subunit_text": "",
            "naive_subunit_multimer": np.nan,
            "blind_rule_M_ge_2": np.nan,
            "sens_selfassoc_M_ge_2": np.nan,
            "sens_no_disorder_filter_M_ge_2": np.nan,
        }
        if best is not None:
            _, ent, s1, e1, ident, method = best
            feats = ent["features"]
            cc = [(f["start"], f["end"]) for f in feats if f["type"] == "Coiled coil"]
            rod = cc + [
                (f["start"], f["end"])
                for f in feats
                if f["type"] in ("Region", "Domain") and ROD_DOMAIN_PAT.search(f.get("description", "") or "")
            ]
            dis = [(f["start"], f["end"]) for f in feats if f["type"] == "Region" and "disordered" in (f.get("description", "") or "").lower()]
            rep = [(f["start"], f["end"]) for f in feats if f["type"] == "Repeat"]
            f_cc = interval_cover_fraction(s1, e1, cc)
            f_rod = interval_cover_fraction(s1, e1, rod)
            f_dis = interval_cover_fraction(s1, e1, dis)
            f_rep = interval_cover_fraction(s1, e1, rep)
            naive = bool(MULTIMER_PAT.search(ent["subunit"] or ""))
            naive_selfassoc = bool(naive or re.search(r"self-associat", ent["subunit"] or "", re.I))
            blind = bool(naive and f_rod >= BLIND_ROD_MIN and f_dis < BLIND_DIS_MAX)
            rec.update({
                "uniprot_accession": ent["accession"],
                "uniprot_aa_start": s1,
                "uniprot_aa_end": e1,
                "uniprot_map_identity_pct": ident,
                "uniprot_map_method": method,
                "frac_coiled_coil": round(f_cc, 4),
                "frac_axial_rod": round(f_rod, 4),
                "frac_disordered": round(f_dis, 4),
                "frac_repeat_feature": round(f_rep, 4),
                "subunit_text": (ent["subunit"] or "")[:300],
                "naive_subunit_multimer": naive,
                "blind_rule_M_ge_2": blind,
                "sens_selfassoc_M_ge_2": bool(naive_selfassoc and f_rod >= BLIND_ROD_MIN and f_dis < BLIND_DIS_MAX),
                "sens_no_disorder_filter_M_ge_2": bool(naive and f_rod >= BLIND_ROD_MIN),
            })
        u_rows.append(rec)
    df_u = pd.DataFrame(u_rows)

    # ------------------------------------------------------------------
    # PART 3: Germline single-cell expression
    # ------------------------------------------------------------------
    print("[3/3] Human germline single-cell nCPM (HPA) vs. U-2 OS FUCCI S-phase...", flush=True)
    with zipfile.ZipFile(HPA_ZIP) as zf:
        with zf.open("proteinatlas.tsv") as fh:
            hpa = pd.read_csv(fh, sep="\t", usecols=["Gene", "Ensembl", "RNA single cell type specific nCPM"], dtype=str)
    n_summary_sg = int(hpa["RNA single cell type specific nCPM"].fillna("").str.contains("permatogon", case=False).sum())
    if not HPA_SC_ZIP.exists() or HPA_SC_ZIP.stat().st_size < 10_000_000:
        print(f"[Download] {HPA_SC_URL} -> {HPA_SC_ZIP.name}", flush=True)
        with httpx.Client(timeout=180.0, follow_redirects=True, headers={"User-Agent": USER_AGENT}) as client:
            resp = client.get(HPA_SC_URL)
            resp.raise_for_status()
            HPA_SC_ZIP.write_bytes(resp.content)
    with zipfile.ZipFile(HPA_SC_ZIP) as zf:
        sc = pd.read_csv(zf.open(zf.namelist()[0]), sep="\t")
    missing_types = [t for t in GERMLINE_TYPES if t not in set(sc["Cell type"])]
    if missing_types:
        raise RuntimeError(f"ABORT: HPA single-cell matrix lacks cell types {missing_types}")
    sc_g = sc[sc["Cell type"].isin(GERMLINE_TYPES + ["fibroblasts"])]
    wide = sc_g.pivot_table(index="Gene", columns="Cell type", values="nCPM", aggfunc="max")
    wide.columns = ["ncpm_" + c.replace(" ", "_").replace("-", "_") for c in wide.columns]
    df = df.merge(wide, left_on="ensembl_gene_id", right_index=True, how="left")
    df["ncpm_spermatogonia_max"] = df[["ncpm_undifferentiated_spermatogonia", "ncpm_differentiating_spermatogonia"]].max(axis=1)

    out = df.merge(df_u, on=key_cols, how="left")
    keep = [
        "transcript_id", "gene_symbol", "ensembl_gene_id", "cds_exon_rank", "chrom", "cds_start0", "cds_end0", "strand",
        "cds_length_bp", "regime_class", "is_znf", "I_seq_max", "L_unit_delta_min_bp", "log10_cds", "log10_Lunit",
        "has_hprc_poly_vntr", "has_t2t_or_hifi_poly_vntr", "vntr_catalog_count", "lof_oe", "loeuf",
        "u2os_sphase_tpm", "u2os_sphase_expr_frac", "hpa_ccd_transcript", "hpa_ccd_protein",
        "ncpm_undifferentiated_spermatogonia", "ncpm_differentiating_spermatogonia", "ncpm_spermatogonia_max",
        "ncpm_early_primary_spermatocytes", "ncpm_early_spermatids", "ncpm_fibroblasts",
        "mane_aa_start", "mane_aa_end", "uniprot_accession", "uniprot_aa_start", "uniprot_aa_end",
        "uniprot_map_identity_pct", "uniprot_map_method", "frac_coiled_coil", "frac_axial_rod", "frac_disordered",
        "frac_repeat_feature", "naive_subunit_multimer", "blind_rule_M_ge_2", "sens_selfassoc_M_ge_2",
        "sens_no_disorder_filter_M_ge_2", "subunit_text",
    ]
    out = out[keep]
    OUT_CSV.write_bytes(out.to_csv(index=False).encode("utf-8"))
    assert not OUT_CSV.read_bytes().startswith(b"\xef\xbb\xbf")

    # ------------------------------------------------------------------
    # Report
    # ------------------------------------------------------------------
    o_b = out[out["regime_class"] == "Class B"]
    o_c = out[out["regime_class"] == "Class C"]
    o_cnz = o_c[~o_c["is_znf"].astype(bool)]
    o_cz = o_c[o_c["is_znf"].astype(bool)]
    o_a = out[out["regime_class"] == "Class A"]

    md: List[str] = []
    md.append("# Pre-Release Audit: Continuous Threshold-Free Regression, Blind UniProt Domain Stoichiometry, and Human Germline Expression\n")
    md.append(f"- **Generated by**: `scripts/10_uniprot_germline_and_continuous_audit.py` (`{time.time() - t0:.1f}s`)")
    md.append(f"- **Per-exon table**: `data/uniprot_germline_sensitivity.csv` (`{len(out):,}` giant coding exons; UniProt columns populated for the `{len(o_b) + len(o_c)}` Class B + Class C exons)\n")

    md.append("## 1. Threshold-Free Continuous Analyses (No Heaviside Binning)\n")
    md.append("### 1.1 Spearman rank correlations\n")
    md.append("| Predictor ~ Outcome | n | Spearman rho | Two-sided p |")
    md.append("|:---|---:|---:|---:|")
    for k, v in cont["spearman"].items():
        md.append(f"| `{k}` | `{v['n']:,}` | `{v['rho']:+.4f}` | `{fmt_p(v['p'])}` |")
    md.append("")
    md.append("### 1.2 Multivariable logistic regression (IRLS; predictors z-scored; OR per 1 SD; Wald two-sided p)\n")
    md.append("| Model | n (events) | Converged | Predictor | OR / SD | z | p | McFadden R2 | LR-test p |")
    md.append("|:---|:---:|:---:|:---|---:|---:|---:|---:|---:|")
    for lbl, res in cont["logit"].items():
        first = True
        for nm, c in res["coef"].items():
            md.append(
                f"| {lbl if first else ''} | {f'`{res['n']:,}` (`{res['events']}`)' if first else ''} | {('yes' if res['converged'] else '**no**') if first else ''} | "
                f"`{nm}` | `{c['OR_per_SD']:.3f}` | `{c['z']:+.2f}` | `{fmt_p(c['p'])}` | {f'`{res['mcfadden_r2']:.3f}`' if first else ''} | {f'`{fmt_p(res['lr_p'])}`' if first else ''} |"
            )
            first = False
    md.append("")
    md.append("### 1.3 Multivariable OLS (HC3 heteroskedasticity-robust SE; predictors z-scored; beta per 1 SD)\n")
    md.append("| Model | n | R2 | Predictor | beta / SD | t | p (HC3) |")
    md.append("|:---|---:|---:|:---|---:|---:|---:|")
    for lbl, res in cont["ols"].items():
        first = True
        for nm, c in res["coef"].items():
            md.append(
                f"| {lbl if first else ''} | {f'`{res['n']:,}`' if first else ''} | {f'`{res['r2']:.4f}`' if first else ''} | `{nm}` | `{c['beta_per_SD']:+.4f}` | `{c['t']:+.2f}` | `{fmt_p(c['p'])}` |"
            )
            first = False
    md.append("")

    m1 = cont["logit"]["M1 HPRC256 poly VNTR ~ I_seq_max + log10(CDS) [all 3,000]"]["coef"]["I_seq_max"]
    m5 = cont["logit"]["M5 HPRC256 poly VNTR | >=1 cataloged VNTR (circularity control)"]
    o4 = cont["ols"]["O4 lof.oe ~ I_seq_max + log10(CDS) [non-ZNF only]"]["coef"]["I_seq_max"]
    o5 = cont["ols"]["O5 LOEUF ~ I_seq_max + log10(CDS) [non-ZNF only]"]["coef"]["I_seq_max"]
    o6 = cont["ols"]["O6 LOEUF ~ I_seq_max + log10(L_unit) + log10(CDS) [periodic n=543]"]["coef"]["log10_Lunit"]
    o7 = cont["ols"]["O7 LOEUF ~ I_seq_max + log10(L_unit) + log10(CDS) [periodic non-ZNF]"]["coef"]["log10_Lunit"]
    md.append("**Interpretation and candor notes.**\n")
    md.append(
        f"- Continuous `I_seq_max` predicts HPRC256 coding-VNTR polymorphism without binning (M1 OR/SD `{m1['OR_per_SD']:.2f}`, p `{fmt_p(m1['p'])}`) "
        f"and predicts relaxed constraint after excluding all ZNFs (O4 `lof.oe` beta/SD `{o4['beta_per_SD']:+.4f}`, p `{fmt_p(o4['p'])}`; O5 `LOEUF` `{o5['beta_per_SD']:+.4f}`, p `{fmt_p(o5['p'])}`)."
    )
    md.append(
        f"- Among periodic exons, `log10(L_unit)` is associated with LOEUF at beta/SD `{o6['beta_per_SD']:+.4f}` (p `{fmt_p(o6['p'])}`; non-ZNF `{o7['beta_per_SD']:+.4f}`, p `{fmt_p(o7['p'])}`); a negative sign means longer repeat units go with tighter constraint."
    )
    md.append(
        "- **Circularity caveat:** `I_seq_max` is a self-similarity statistic, and TRExplorer catalogs are built by detecting reference tandem repeats, so part of the VNTR association is definitional. "
        f"Conditioning on exons that already carry >= 1 cataloged VNTR (M5, n `{m5['n']}`, events `{m5['events']}`) gives `I_seq_max` OR/SD `{m5['coef']['I_seq_max']['OR_per_SD']:.2f}` (p `{fmt_p(m5['coef']['I_seq_max']['p'])}`), "
        "which is the cleaner test of whether higher identity predicts *population polymorphism* rather than mere *repeat presence*."
    )
    md.append("- Exons are not independent (multiple exons per gene, paralog families); p-values are nominal and not family-clustered.\n")

    md.append("## 2. Blind Automated UniProt Feature Cross-Check\n")
    md.append(
        f"Rule (fixed before inspection): an exon is called **blind M >= 2** if (i) the reviewed UniProt SUBUNIT comment matches a multimer pattern, (ii) `>= {int(BLIND_ROD_MIN*100)}%` of the exon's mapped residues overlap `Coiled coil` or rod/triple-helical `Region`/`Domain` features, and (iii) `< {int(BLIND_DIS_MAX*100)}%` overlap `Disordered` regions. "
        "Naive whole-protein stoichiometry uses criterion (i) alone.\n"
    )
    md.append("| Group | Exons | Mapped to reviewed UniProt | Median coiled-coil/rod overlap | Median disordered overlap | Naive whole-protein multimer | **Blind rule M >= 2** | Curated domain-level M >= 2 (v1.0.2) |")
    md.append("|:---|---:|---:|---:|---:|---:|---:|---:|")
    curated = {"Class B": "4 / 28", "Class C (All)": "0 / 515", "Class C (Non-ZNF)": "0 / 169", "Class C (ZNF)": "0 / 346"}
    stats_rows = {}
    for lbl, g in [("Class B", o_b), ("Class C (All)", o_c), ("Class C (Non-ZNF)", o_cnz), ("Class C (ZNF)", o_cz)]:
        mapped = g["uniprot_accession"].notna()
        gm = g[mapped]
        naive_n = int(gm["naive_subunit_multimer"].astype(bool).sum())
        blind_n = int(gm["blind_rule_M_ge_2"].astype(bool).sum())
        stats_rows[lbl] = (len(g), int(mapped.sum()), naive_n, blind_n)
        md.append(
            f"| **{lbl}** | `{len(g)}` | `{int(mapped.sum())}` | `{gm['frac_axial_rod'].median():.3f}` | `{gm['frac_disordered'].median():.3f}` | "
            f"`{naive_n} / {int(mapped.sum())}` (`{100*naive_n/max(1,int(mapped.sum())):.1f}%`) | **`{blind_n} / {int(mapped.sum())}`** (`{100*blind_n/max(1,int(mapped.sum())):.1f}%`) | `{curated[lbl]}` |"
        )
    md.append("")
    nb, mb, nab, bb = stats_rows["Class B"]
    nc, mc, nac, bcn = stats_rows["Class C (All)"]
    _, mcz, _, bcz_n = stats_rows["Class C (Non-ZNF)"]
    odds_blind, p_blind = stats.fisher_exact([[bb, mb - bb], [bcn, mc - bcn]])
    odds_naive, p_naive = stats.fisher_exact([[nab, mb - nab], [nac, mc - nac]])
    md.append(f"- Fisher's exact, Class B vs. Class C (All), **blind rule**: OR `{odds_blind:.2f}`, two-sided p `{fmt_p(p_blind)}`.")
    md.append(f"- Fisher's exact, Class B vs. Class C (All), **naive subunit**: OR `{odds_naive:.2f}`, two-sided p `{fmt_p(p_naive)}`.")
    s_rod = stats.mannwhitneyu(o_b["frac_axial_rod"].dropna(), o_cnz["frac_axial_rod"].dropna(), alternative="two-sided")
    s_dis = stats.mannwhitneyu(o_b["frac_disordered"].dropna(), o_cnz["frac_disordered"].dropna(), alternative="two-sided")
    md.append(f"- Mann–Whitney, Class B vs. non-ZNF Class C: coiled-coil/rod overlap p `{fmt_p(s_rod.pvalue)}`; disordered overlap p `{fmt_p(s_dis.pvalue)}`.\n")
    method_counts = out[out["regime_class"].isin(["Class B", "Class C"])]["uniprot_map_method"].value_counts().to_dict()
    md.append(f"- Peptide-to-UniProt mapping methods: `{method_counts}`.\n")
    md.append("**Pre-specified sensitivity variants of the blind rule (reported, not substituted):**\n")
    md.append("| Variant | Class B | Class C (All) | Class C (Non-ZNF) | Exons that change call |")
    md.append("|:---|---:|---:|---:|:---|")
    for col, lbl in [
        ("blind_rule_M_ge_2", "Primary blind rule"),
        ("sens_selfassoc_M_ge_2", "+ count SUBUNIT 'self-associates' as multimer"),
        ("sens_no_disorder_filter_M_ge_2", "Drop the < 50% disordered filter"),
    ]:
        bcount = int(o_b[col].fillna(False).astype(bool).sum())
        ccount = int(o_c[col].fillna(False).astype(bool).sum())
        cnz = int(o_cnz[col].fillna(False).astype(bool).sum())
        changed = out[(out[col].fillna(False).astype(bool)) != (out["blind_rule_M_ge_2"].fillna(False).astype(bool))]
        md.append(f"| {lbl} | `{bcount} / {mb}` | `{ccount} / {mc}` | `{cnz} / {mcz}` | {', '.join(f'*{g}* ({c})' for g, c in zip(changed['gene_symbol'], changed['regime_class'])) or '—'} |")
    md.append("")

    md.append("### 2.1 All exons called M >= 2 by the blind rule\n")
    md.append("| Gene | Class | CDS (bp) | UniProt | Mapped aa | Coiled/rod | Disordered | SUBUNIT (truncated) |")
    md.append("|:---|:---|---:|:---|:---|---:|---:|:---|")
    for _, r in out[out["blind_rule_M_ge_2"] == True].sort_values(["regime_class", "gene_symbol"]).iterrows():  # noqa: E712
        md.append(
            f"| *{r['gene_symbol']}* | {r['regime_class']}{' (ZNF)' if r['is_znf'] else ''} | `{int(r['cds_length_bp']):,}` | `{r['uniprot_accession']}` | "
            f"`{int(r['uniprot_aa_start'])}-{int(r['uniprot_aa_end'])}` | `{r['frac_axial_rod']:.2f}` | `{r['frac_disordered']:.2f}` | {str(r['subunit_text'])[:110].replace('|', '/')} |"
        )
    md.append("")
    md.append("### 2.2 Class B exons (all 28)\n")
    md.append("| Gene | CDS (bp) | L_unit (bp) | Coiled/rod | Disordered | Naive multimer | Blind M>=2 |")
    md.append("|:---|---:|---:|---:|---:|:---:|:---:|")
    for _, r in o_b.sort_values("gene_symbol").iterrows():
        md.append(
            f"| *{r['gene_symbol']}* | `{int(r['cds_length_bp']):,}` | `{int(r['L_unit_delta_min_bp'])}` | `{r['frac_axial_rod']:.2f}` | `{r['frac_disordered']:.2f}` | "
            f"`{r['naive_subunit_multimer']}` | `{r['blind_rule_M_ge_2']}` |"
        )
    md.append("")

    md.append("## 3. Human Mitotic Germline Expression (HPA single-cell RNA)\n")
    md.append(
        f"- **Cache limitation (transparent):** the cached `proteinatlas.tsv.zip` field `RNA single cell type specific nCPM` lists only cell types in which a gene is *enhanced*; `{n_summary_sg}` of `{len(hpa):,}` genes list any spermatogonia value there, so absence cannot be read as zero expression without imputation. "
        "We therefore used the complete HPA per-cell-type matrix `rna_single_cell_type.tsv.zip` (cached in `data/raw_v11/`), which reports nCPM for every gene x cell type.\n"
    )
    md.append("| Group | Exons | Median spermatogonia nCPM (max of undiff./diff.) | Median early spermatocyte nCPM | Median early spermatid nCPM | Spermatogonia nCPM >= 10 (%) | Median U-2 OS S-phase TPM |")
    md.append("|:---|---:|---:|---:|---:|---:|---:|")
    for lbl, g in [("Class A", o_a), ("Class B", o_b), ("Class C (All)", o_c), ("Class C (Non-ZNF)", o_cnz), ("Class C (ZNF)", o_cz)]:
        sg = g["ncpm_spermatogonia_max"].dropna()
        md.append(
            f"| **{lbl}** | `{len(g)}` | `{sg.median():.1f}` | `{g['ncpm_early_primary_spermatocytes'].median():.1f}` | `{g['ncpm_early_spermatids'].median():.1f}` | "
            f"`{100*(sg >= 10).mean():.1f}%` | `{g['u2os_sphase_tpm'].median():.2f}` |"
        )
    md.append("")
    p_bc = stats.mannwhitneyu(o_b["ncpm_spermatogonia_max"].dropna(), o_cnz["ncpm_spermatogonia_max"].dropna(), alternative="two-sided").pvalue
    p_bca = stats.mannwhitneyu(o_b["ncpm_spermatogonia_max"].dropna(), o_c["ncpm_spermatogonia_max"].dropna(), alternative="two-sided").pvalue
    rho_g, p_g = stats.spearmanr(out["ncpm_spermatogonia_max"], out["u2os_sphase_tpm"], nan_policy="omit")
    md.append(f"- Mann–Whitney spermatogonia nCPM, Class B vs. non-ZNF Class C: p `{fmt_p(p_bc)}`; Class B vs. Class C (All): p `{fmt_p(p_bca)}`.")
    md.append(f"- Spearman, spermatogonia nCPM vs. U-2 OS S-phase TPM across all 3,000 exons: rho `{rho_g:+.3f}`, p `{fmt_p(p_g)}`.\n")
    md.append("### 3.1 Named loci\n")
    md.append("| Gene | Class | Undiff. SPG | Diff. SPG | Early spermatocytes | Early spermatids | U-2 OS S-phase TPM |")
    md.append("|:---|:---|---:|---:|---:|---:|---:|")
    named = ["UBC", "MKI67", "CENPF", "KNL1", "SGO2", "ASPM", "PLEC", "MUC5B", "MUC5AC", "MUC4", "MUC12", "DSPP", "ACAN", "TCHH", "FLG2", "HRNR", "PRDM9", "SON"]
    for _, r in out[out["gene_symbol"].isin(named)].drop_duplicates(["gene_symbol", "regime_class"]).sort_values(["regime_class", "gene_symbol"]).iterrows():
        md.append(
            f"| *{r['gene_symbol']}* | {r['regime_class']} | `{r['ncpm_undifferentiated_spermatogonia']:.1f}` | `{r['ncpm_differentiating_spermatogonia']:.1f}` | "
            f"`{r['ncpm_early_primary_spermatocytes']:.1f}` | `{r['ncpm_early_spermatids']:.1f}` | `{r['u2os_sphase_tpm']:.2f}` |"
        )
    md.append("")

    summary = {
        "continuous": cont,
        "uniprot": {k: {"n": v[0], "mapped": v[1], "naive_multimer": v[2], "blind_M_ge_2": v[3]} for k, v in stats_rows.items()},
        "uniprot_fisher_blind": {"OR": odds_blind, "p": p_blind},
        "uniprot_fisher_naive": {"OR": odds_naive, "p": p_naive},
        "uniprot_mwu_rod_B_vs_CnonZNF_p": float(s_rod.pvalue),
        "uniprot_mwu_dis_B_vs_CnonZNF_p": float(s_dis.pvalue),
        "germline_mwu_B_vs_CnonZNF_p": float(p_bc),
        "germline_mwu_B_vs_Call_p": float(p_bca),
        "germline_vs_u2os_spearman": {"rho": float(rho_g), "p": float(p_g)},
        "hpa_summary_field_spermatogonia_genes": n_summary_sg,
    }
    md.append("<details><summary>Machine-readable summary (JSON)</summary>\n\n```json\n" + json.dumps(summary, indent=1, default=float) + "\n```\n</details>\n")

    OUT_MD.write_bytes("\n".join(md).encode("utf-8"))
    assert not OUT_MD.read_bytes().startswith(b"\xef\xbb\xbf")
    print(f"[DONE] {OUT_CSV.name} ({OUT_CSV.stat().st_size:,} B) and {OUT_MD.name} ({OUT_MD.stat().st_size:,} B) in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
