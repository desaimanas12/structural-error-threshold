#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = [
#   "biopython>=1.83",
#   "numpy>=1.26",
#   "pandas>=2.2",
# ]
# ///
"""
fetch_and_validate_13_loci.py
=============================
Reproducible sequence-fetching and biophysical validation pipeline for:
"The Structural Error Threshold: How Replication-Fork Geometry and Multimer
Stoichiometry Constrain the Exon Architecture of Biological Materials"

Outputs saved to ./data/:
  - table1_codon_g4_benchmark.csv
  - table1_codon_g4_benchmark.json
  - table2_13_loci_phase_diagram.csv
  - table2_13_loci_phase_diagram.json
  - validation_summary.json
"""

from __future__ import annotations

import argparse
import json
import os
import re
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from Bio import Entrez, SeqIO
from Bio.SeqRecord import SeqRecord

# ---------------------------------------------------------------------------
# 1. Constants & Reference Null Codon Distributions
# ---------------------------------------------------------------------------

WORKSPACE = Path(__file__).resolve().parent.parent
OKAZAKI_WINDOW_BP: int = 180
G4_WINDOW_NT: int = 25
G4_STALL_THRESHOLD: float = 1.50

# Null Model A: Standard Human Exome Synonymous Codon Weights (Kazusa / CoCoPUTs)
HUMAN_EXOME_NULL_A: Dict[str, Tuple[List[str], List[float]]] = {
    "G": (["GGT", "GGC", "GGA", "GGG"], [0.16, 0.34, 0.25, 0.25]),
    "P": (["CCT", "CCC", "CCA", "CCG"], [0.29, 0.32, 0.28, 0.11]),
    "A": (["GCT", "GCC", "GCA", "GCG"], [0.26, 0.40, 0.23, 0.11]),
    "V": (["GTT", "GTC", "GTA", "GTG"], [0.18, 0.24, 0.11, 0.47]),
    "L": (["CTT", "CTC", "CTA", "CTG", "TTA", "TTG"], [0.13, 0.20, 0.07, 0.41, 0.07, 0.12]),
    "S": (["TCT", "TCC", "TCA", "TCG", "AGT", "AGC"], [0.18, 0.22, 0.15, 0.06, 0.15, 0.24]),
    "T": (["ACT", "ACC", "ACA", "ACG"], [0.24, 0.36, 0.28, 0.12]),
    "R": (["CGT", "CGC", "CGA", "CGG", "AGA", "AGG"], [0.08, 0.19, 0.11, 0.21, 0.20, 0.21]),
}

# Null Model B: 64% Bulk GC-Matched Synonymous Weights (4-fold families)
GC64_NULL_B: Dict[str, Tuple[List[str], List[float]]] = {
    "G": (["GGT", "GGC", "GGA", "GGG"], [0.18, 0.32, 0.18, 0.32]),
    "P": (["CCT", "CCC", "CCA", "CCG"], [0.18, 0.32, 0.18, 0.32]),
    "A": (["GCT", "GCC", "GCA", "GCG"], [0.18, 0.32, 0.18, 0.32]),
}


@dataclass
class LocusSpec:
    row_id: int
    locus_key: str
    display_name: str
    gene_symbol: str
    organism: str
    accession: str
    domain_mode: str
    # Exon range (1-based inclusive) OR protein AA range (1-based inclusive) for sub-domain slicing
    exon_range: Optional[Tuple[int, int]]
    aa_range: Optional[Tuple[int, int]]
    repeat_unit_bp: int
    multimer_m: int
    poison_pct: float
    trc_regime: str
    polymorphism_pct: float
    polymorphism_note: str
    quadrant_regime: str
    fallback_mean_exon_bp: Optional[float] = None  # Used when record is cDNA without genomic exon table


# ---------------------------------------------------------------------------
# 2. Manifest of All 13 Benchmark Loci (+ COL1A2 for Table 1)
# ---------------------------------------------------------------------------

BENCHMARK_LOCI: List[LocusSpec] = [
    LocusSpec(
        row_id=1,
        locus_key="COL1A1_helix",
        display_name="Human COL1A1 (Ex 6-48)",
        gene_symbol="COL1A1",
        organism="Homo sapiens",
        accession="NM_000088.4",
        domain_mode="longest_gly_x_y",
        exon_range=(6, 48),
        aa_range=None,
        repeat_unit_bp=54,
        multimer_m=2,
        poison_pct=75.0,
        trc_regime="High (Dividing osteoblasts/fibroblasts)",
        polymorphism_pct=0.0,
        polymorphism_note="0.0% benign; 54-bp skip -> OI",
        quadrant_regime="Regime I: Sub-Okazaki Buffered",
    ),
    LocusSpec(
        row_id=2,
        locus_key="COL3A1_helix",
        display_name="Human COL3A1 (Ex 6-48)",
        gene_symbol="COL3A1",
        organism="Homo sapiens",
        accession="NM_000090.4",
        domain_mode="longest_gly_x_y",
        exon_range=(6, 48),
        aa_range=None,
        repeat_unit_bp=54,
        multimer_m=3,
        poison_pct=87.5,
        trc_regime="High (Medial VSMCs/fibroblasts)",
        polymorphism_pct=0.0,
        polymorphism_note="0.0% benign; 54-bp skip -> vEDS",
        quadrant_regime="Regime I: Sub-Okazaki Buffered",
    ),
    LocusSpec(
        row_id=3,
        locus_key="ELN_all",
        display_name="Human ELN (34 Ex)",
        gene_symbol="ELN",
        organism="Homo sapiens",
        accession="NM_000501.4",
        domain_mode="internal_cds_exons",
        exon_range=(2, 33),
        aa_range=None,
        repeat_unit_bp=18,
        multimer_m=2,
        poison_pct=50.0,
        trc_regime="High (Proliferating neonatal VSMCs)",
        polymorphism_pct=1.5,
        polymorphism_note="<2% copy polymorphism; SVAS-sensitive",
        quadrant_regime="Regime I: Sub-Okazaki Buffered",
    ),
    LocusSpec(
        row_id=4,
        locus_key="TTN_PEVK",
        display_name="Human TTN PEVK (Ctrl 1A)",
        gene_symbol="TTN",
        organism="Homo sapiens",
        accession="NM_001267550.2",
        domain_mode="pevk_exons",
        exon_range=(112, 224),
        aa_range=None,
        repeat_unit_bp=84,
        multimer_m=1,
        poison_pct=0.0,
        trc_regime="Moderate (Myoblasts/cardiomyocytes)",
        polymorphism_pct=4.0,
        polymorphism_note="<5% genomic copy variation",
        quadrant_regime="Regime I: Sub-Okazaki Buffered",
    ),
    LocusSpec(
        row_id=5,
        locus_key="TTN_Exon326",
        display_name="Human TTN Exon 326 (Ctrl 1B)",
        gene_symbol="TTN",
        organism="Homo sapiens",
        accession="NM_001267550.2",
        domain_mode="largest_single_exon",
        exon_range=None,
        aa_range=None,
        repeat_unit_bp=285,
        multimer_m=1,
        poison_pct=0.0,
        trc_regime="Same TTN locus",
        polymorphism_pct=1.8,
        polymorphism_note="<2% (I_seq < I_MEPS blocks slippage)",
        quadrant_regime="Regime II: Sequence-Desynchronized",
    ),
    LocusSpec(
        row_id=6,
        locus_key="KRT10_Rod",
        display_name="Human KRT1/10 Rod (Ctrl 2A)",
        gene_symbol="KRT10",
        organism="Homo sapiens",
        accession="NM_000421.5",
        domain_mode="exon_slice",
        exon_range=(2, 6),  # Internal coiled-coil rod exons (83, 157, 162, 126, 218 bp; mean 149.2 bp)
        aa_range=(145, 454),  # Central coiled-coil rod domain (310 aa)
        repeat_unit_bp=21,
        multimer_m=2,
        poison_pct=75.0,
        trc_regime="High (Basal/early suprabasal skin)",
        polymorphism_pct=0.0,
        polymorphism_note="0.0% benign; 1-aa indel -> EI",
        quadrant_regime="Regime II: Sequence-Desynchronized",
    ),
    LocusSpec(
        row_id=7,
        locus_key="KRT10_V2_Tail",
        display_name="KRT1 Ex9 / KRT10 Ex7 (Ctrl 2B)",
        gene_symbol="KRT10",
        organism="Homo sapiens",
        accession="NM_000421.5",
        domain_mode="exon_slice",
        exon_range=(7, 7),  # Exon 7 encodes the 375-bp coding V2 glycine-loop tail (Exon 8 is 7 bp + 3'UTR)
        aa_range=(455, 584),  # V2 glycine-loop terminal tail
        repeat_unit_bp=30,
        multimer_m=1,
        poison_pct=0.0,
        trc_regime="Zero (Post-mitotic suprabasal skin)",
        polymorphism_pct=30.8,
        polymorphism_note="30.8% healthy humans carry 30-60 bp ins.",
        quadrant_regime="Regime IV: TRC-Gated Polydisperse VNTR",
    ),
    LocusSpec(
        row_id=8,
        locus_key="COL10A1_Exon3",
        display_name="Human COL10A1 Ex 3 (Ctrl 3A)",
        gene_symbol="COL10A1",
        organism="Homo sapiens",
        accession="NM_000493.4",
        domain_mode="imperfect_gly_x_y",
        exon_range=(3, 3),
        aa_range=(57, 519),  # Entire 463-aa (1,389-bp) triple helix in Exon 3
        repeat_unit_bp=150,
        multimer_m=3,
        poison_pct=87.5,
        trc_regime="Zero (Post-mitotic hypertrophic cartilage)",
        polymorphism_pct=0.0,
        polymorphism_note="0.0% repeat del. (8 imperfections, I_seq < 70%)",
        quadrant_regime="Regime II: Sequence-Desynchronized",
    ),
    LocusSpec(
        row_id=9,
        locus_key="COL8A1_Helix",
        display_name="Human COL8A1 Helix (Ctrl 3B)",
        gene_symbol="COL8A1",
        organism="Homo sapiens",
        accession="NM_001850.5",
        domain_mode="imperfect_gly_x_y",
        exon_range=None,
        aa_range=(118, 571),  # Entire 454-aa (1,362-bp) triple helix in single exon
        repeat_unit_bp=150,
        multimer_m=3,
        poison_pct=87.5,
        trc_regime="Moderate (Corneal endothelium / VSMCs)",
        polymorphism_pct=0.0,
        polymorphism_note="0.0% repeat del. (8 imperfections, I_seq < 70%)",
        quadrant_regime="Regime II: Sequence-Desynchronized",
    ),
    LocusSpec(
        row_id=10,
        locus_key="Abductin",
        display_name="Scallop Abductin",
        gene_symbol="ABD",
        organism="Argopecten irradians",
        accession="AF026845.1",
        domain_mode="aa_slice",
        exon_range=None,
        aa_range=(21, 126),  # Mature secreted [FGGMGGGNAG]n elastomeric core
        repeat_unit_bp=30,
        multimer_m=1,
        poison_pct=0.0,
        trc_regime="Acellular hinge secretion",
        polymorphism_pct=18.0,
        polymorphism_note="~18% (5-10 aa indels across cloned cDNAs)",
        quadrant_regime="Boundary: Secreted Compact Monomer",
        fallback_mean_exon_bp=290.0,
    ),
    LocusSpec(
        row_id=11,
        locus_key="preCol_D",
        display_name="Mussel preCol-D",
        gene_symbol="preCol-D",
        organism="Mytilus edulis",
        accession="AF029249.1",
        domain_mode="full_cds",
        exon_range=None,
        aa_range=None,
        repeat_unit_bp=24,
        multimer_m=1,
        poison_pct=0.0,
        trc_regime="Zero (Post-mitotic foot gland)",
        polymorphism_pct=55.0,
        polymorphism_note="9+ wild size alleles in Mytilus",
        quadrant_regime="Regime IV: TRC-Gated Polydisperse VNTR",
        fallback_mean_exon_bp=680.0,  # cDNA record; genomic locus has 5-6 exons (~680 bp mean)
    ),
    LocusSpec(
        row_id=12,
        locus_key="FLG_Exon3",
        display_name="Human FLG Exon 3 (Unit Ctrl)",
        gene_symbol="FLG",
        organism="Homo sapiens",
        accession="NM_002016.2",
        domain_mode="largest_single_exon",
        exon_range=(3, 3),
        aa_range=None,
        repeat_unit_bp=972,  # 324-aa repeat monomer = 972 bp (Lambda_unit = 5.40 > 1)
        multimer_m=1,
        poison_pct=0.0,
        trc_regime="Zero (Post-mitotic granular skin)",
        polymorphism_pct=35.0,
        polymorphism_note="0% mitotic slip; meiotic 10-12x alleles",
        quadrant_regime="Regime III: Repeat-Unit Scaled (Lambda_unit > 1)",
    ),
    LocusSpec(
        row_id=13,
        locus_key="Silks_MaSp1_FibH",
        display_name="Spider MaSp1 / Silkworm Fib-H",
        gene_symbol="FIBH",
        organism="Bombyx mori",
        accession="AF226688.1",  # Complete genomic Fib-H (Exon 1 = 67 bp, Intron 1 = 971 bp, Exon 2 = 15,750 bp)
        domain_mode="largest_single_exon",
        exon_range=(2, 2),
        aa_range=None,
        repeat_unit_bp=18,
        multimer_m=1,
        poison_pct=0.0,
        trc_regime="Zero (400,000n post-mitotic gland)",
        polymorphism_pct=98.0,
        polymorphism_note="96-98% (1.5-2.5 kb allelic deltas)",
        quadrant_regime="Regime IV: TRC-Gated Polydisperse VNTR",
    ),
]

# Additional fibrillar locus for Table 1 (COL1A2) + Spider MaSp1 verification
EXTRA_ACCESSIONS: Dict[str, str] = {
    "COL1A2": "NM_000089.4",
    "MaSp1_Lh": "EF595246.1",  # Full-length single-exon Latrodectus hesperus MaSp1 genomic clone
}


# ---------------------------------------------------------------------------
# 3. NCBI Entrez GenBank Fetcher with Local Disk Cache
# ---------------------------------------------------------------------------

def fetch_genbank_record(accession: str, cache_dir: Path, email: str, api_key: Optional[str] = None) -> SeqRecord:
    """Downloads a GenBank record from NCBI Entrez (nuccore) or loads it from local/shared cache."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_path = cache_dir / f"{accession}.gb"
    shared_root = Path(os.environ.get("STRUCTURAL_SHARED_DATA", r"C:\Research\99_SHARED_DATA"))
    raw_root = WORKSPACE / "data" / "raw"
    for cand in (
        cache_path,
        shared_root / "genbank_cache" / f"{accession}.gb",
        raw_root / "genbank_cache" / f"{accession}.gb",
        raw_root / f"{accession}.gb",
    ):
        if cand.exists() and cand.stat().st_size > 200:
            return SeqIO.read(str(cand), "genbank")

    Entrez.email = email
    if api_key:
        Entrez.api_key = api_key

    for attempt in range(4):
        try:
            print(f"[NCBI Entrez] Fetching {accession} (attempt {attempt + 1})...")
            with Entrez.efetch(db="nuccore", id=accession, rettype="gbwithparts", retmode="text") as handle:
                raw_gb = handle.read()
            cache_path.write_text(raw_gb, encoding="utf-8")
            time.sleep(0.35 if api_key else 0.5)
            return SeqIO.read(str(cache_path), "genbank")
        except Exception as exc:
            if attempt == 3:
                raise RuntimeError(f"Failed to fetch {accession} from NCBI: {exc}") from exc
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Unreachable fetch state for {accession}")


# ---------------------------------------------------------------------------
# 4. Feature & Coding-Exon Coordinate Extraction
# ---------------------------------------------------------------------------

def extract_cds_and_coding_exons(record: SeqRecord) -> Tuple[str, str, List[Tuple[int, int]]]:
    """
    Returns:
      - full_cds_dna (uppercase A/C/G/T string)
      - full_protein_aa (translated string without terminal '*')
      - coding_exon_lengths: list of (exon_number_1based, coding_bp_in_exon)
    """
    seq_str = str(record.seq).upper().replace("U", "T")
    cds_features = [f for f in record.features if f.type == "CDS"]
    if not cds_features:
        raise ValueError(f"No CDS feature found in {record.id}")
    cds_feat = cds_features[0]
    cds_dna = str(cds_feat.extract(record.seq)).upper().replace("U", "T")
    protein_aa = cds_feat.qualifiers.get("translation", [""])[0]
    if not protein_aa:
        from Bio.Seq import Seq
        protein_aa = str(Seq(cds_dna).translate(to_stop=True))

    # Intersect annotated exons with CDS intervals (handles genomic AF226688 & mRNA NM_* records)
    cds_parts = [(int(p.start), int(p.end)) for p in cds_feat.location.parts]
    exon_features = [f for f in record.features if f.type == "exon"]

    coding_exons: List[Tuple[int, int]] = []
    if exon_features:
        for idx, ex in enumerate(exon_features, start=1):
            ex_s, ex_e = int(ex.location.start), int(ex.location.end)
            overlap_bp = 0
            for c_s, c_e in cds_parts:
                ov = max(0, min(ex_e, c_e) - max(ex_s, c_s))
                overlap_bp += ov
            if overlap_bp > 0:
                coding_exons.append((idx, overlap_bp))
    else:
        for idx, (c_s, c_e) in enumerate(cds_parts, start=1):
            coding_exons.append((idx, c_e - c_s))

    return cds_dna, protein_aa, coding_exons


def find_longest_pure_gly_x_y_cds(cds_dna: str, protein_aa: str) -> Tuple[str, str, int]:
    """Finds the continuous uninterrupted (Gly-X-Y)_n fibrillar triple-helical domain."""
    best_start, best_triplets = 0, 0
    for phase in (0, 1, 2):
        i = phase
        while i + 3 <= len(protein_aa):
            if protein_aa[i] == "G":
                j = i
                while j + 3 <= len(protein_aa) and protein_aa[j] == "G":
                    j += 3
                n_trip = (j - i) // 3
                if n_trip > best_triplets:
                    best_triplets = n_trip
                    best_start = i
                i = j
            else:
                i += 3
    aa_sub = protein_aa[best_start : best_start + 3 * best_triplets]
    dna_sub = cds_dna[3 * best_start : 3 * (best_start + 3 * best_triplets)]
    return dna_sub, aa_sub, 0


def count_gly_x_y_imperfections(aa_sub: str) -> int:
    """
    Counts non-triplet register shifts (e.g. Gly-X doublets or Gly-X-Y-X-Y insertions)
    across short-chain network collagens (COL10A1, COL8A1).
    """
    imperfections = 0
    i = 0
    n = len(aa_sub)
    while i < n - 3:
        if aa_sub[i] == "G":
            if i + 3 < n and aa_sub[i + 3] == "G":
                i += 3  # Canonical Gly-X-Y triplet
            elif i + 2 < n and aa_sub[i + 2] == "G":
                imperfections += 1  # Gly-X doublet (6-bp phase shift)
                i += 2
            elif i + 5 < n and aa_sub[i + 5] == "G":
                imperfections += 1  # Gly-X-Y-X-Y / Gly-X-X-Y-Z insertion
                i += 5
            elif i + 4 < n and aa_sub[i + 4] == "G":
                imperfections += 1
                i += 4
            else:
                # Scan ahead to next Glycine within 9 residues
                nxt = aa_sub.find("G", i + 3, min(n, i + 10))
                if nxt != -1:
                    imperfections += 1
                    i = nxt
                else:
                    i += 3
        else:
            i += 1
    return imperfections


# ---------------------------------------------------------------------------
# 5. Biophysical Scoring Engines: G4Hunter, Off-Diagonal I_seq & Null Model C
# ---------------------------------------------------------------------------

def compute_g4hunter_metrics_detailed(
    seq: str, window: int = G4_WINDOW_NT, threshold: float = G4_STALL_THRESHOLD
) -> Tuple[float, float, int, int, int]:
    """
    Exact G4Hunter implementation (Bedrat et al., NAR 2016), vectorized via NumPy.
    Returns (max_sense_score, min_antisense_score, both_strand_stalls, sense_stalls, antisense_stalls).
    """
    n = len(seq)
    if n < window:
        return 0.0, 0.0, 0, 0, 0
    arr = np.frombuffer(seq.encode("ascii"), dtype=np.uint8)
    change = np.empty(n + 1, dtype=bool)
    change[0] = True
    change[1:n] = arr[1:] != arr[:-1]
    change[n] = True
    idx = np.flatnonzero(change)
    run_starts = idx[:-1]
    run_lens = np.diff(idx)
    run_vals = arr[run_starts]
    w = np.minimum(run_lens, 4).astype(np.float64)
    run_scores = np.where(run_vals == 71, w, np.where(run_vals == 67, -w, 0.0))  # 71='G', 67='C'
    scores = np.repeat(run_scores, run_lens)

    cs = np.empty(n + 1, dtype=np.float64)
    cs[0] = 0.0
    np.cumsum(scores, out=cs[1:])
    win_scores = (cs[window:] - cs[:-window]) / float(window)
    max_sense = float(np.max(win_scores))
    min_anti = float(np.min(win_scores))

    def _count_non_overlapping(mask: np.ndarray) -> int:
        hits = np.flatnonzero(mask)
        count = 0
        last = -window
        for h in hits:
            if h >= last + window:
                count += 1
                last = int(h)
        return count

    both_stalls = _count_non_overlapping(np.abs(win_scores) >= threshold)
    sense_stalls = _count_non_overlapping(win_scores >= threshold)
    anti_stalls = _count_non_overlapping(win_scores <= -threshold)
    return max_sense, min_anti, both_stalls, sense_stalls, anti_stalls


def compute_g4hunter_metrics(seq: str, window: int = G4_WINDOW_NT, threshold: float = G4_STALL_THRESHOLD) -> Tuple[float, float, int]:
    max_sense, min_anti, both_stalls, _, _ = compute_g4hunter_metrics_detailed(seq, window, threshold)
    return max_sense, min_anti, both_stalls


def compute_off_diagonal_identity(
    dna_seq: str,
    window: int = OKAZAKI_WINDOW_BP,
    min_offset: int = 18,
    step: int = 6,
    max_windows: int = 450,
) -> Tuple[float, float]:
    """
    Slides a `window`-bp sequence window (180-bp Okazaki window or `min(b, L_c)`
    exon-cassette footprint) across `dna_seq` and computes:
      - mean_best_off_diagonal_identity_pct
      - max_off_diagonal_identity_pct
    for all window pairs separated by >= `min_offset` bp.
    """
    n = len(dna_seq)
    eff_win = min(window, n // 2)
    if eff_win < 24:
        return 0.0, 0.0

    arr = np.frombuffer(dna_seq.encode("ascii"), dtype=np.uint8)
    starts = np.arange(0, n - eff_win + 1, step)
    if len(starts) > max_windows:
        idx_sub = np.linspace(0, len(starts) - 1, max_windows, dtype=int)
        starts = starts[idx_sub]

    # Build (M, eff_win) uint8 matrix for fast vectorized comparison
    mat = np.stack([arr[s : s + eff_win] for s in starts], axis=0)
    m = mat.shape[0]
    best_per_window = np.zeros(m, dtype=np.float64)

    for i in range(m):
        valid_mask = np.abs(starts - starts[i]) >= min_offset
        if not np.any(valid_mask):
            continue
        matches = np.mean(mat[valid_mask] == mat[i], axis=1) * 100.0
        best_per_window[i] = float(np.max(matches))

    return float(np.mean(best_per_window)), float(np.max(best_per_window))


def _cpg_contrib(codon: str, next_is_g: bool) -> int:
    return (1 if "CG" in codon else 0) + (1 if (codon[2] == "C" and next_is_g) else 0)


def _g4hunter_batch_from_codon_grid(
    codon_idx_grid: np.ndarray,
    codon_ascii_lut: np.ndarray,
    window: int = G4_WINDOW_NT,
    threshold: float = G4_STALL_THRESHOLD,
    batch_size: int = 1000,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Exact vectorized 2D G4Hunter + CpG counter over (n_trials, n_cod) integer codon grids.
    Returns (cpg_counts, tot_stalls, sense_stalls, anti_stalls).
    """
    n_trials, n_cod = codon_idx_grid.shape
    n_bp = 3 * n_cod
    thr_sum = int(np.ceil(threshold * window - 1e-9))

    cpg_out = np.zeros(n_trials, dtype=np.int32)
    tot_out = np.zeros(n_trials, dtype=np.int32)
    sen_out = np.zeros(n_trials, dtype=np.int32)
    ant_out = np.zeros(n_trials, dtype=np.int32)

    for s0 in range(0, n_trials, batch_size):
        s1 = min(n_trials, s0 + batch_size)
        b_sz = s1 - s0
        seq_b = codon_ascii_lut[codon_idx_grid[s0:s1]].reshape(b_sz, n_bp)
        cpg_out[s0:s1] = np.sum((seq_b[:, :-1] == 67) & (seq_b[:, 1:] == 71), axis=1)

        def _base_score(ch_byte: int) -> np.ndarray:
            m1 = seq_b == ch_byte
            p2 = m1[:, :-1] & m1[:, 1:]
            m2 = np.zeros_like(m1)
            m2[:, :-1] |= p2
            m2[:, 1:] |= p2

            p3 = p2[:, :-1] & m1[:, 2:]
            m3 = np.zeros_like(m1)
            m3[:, :-2] |= p3
            m3[:, 1:-1] |= p3
            m3[:, 2:] |= p3

            p4 = p3[:, :-1] & m1[:, 3:]
            m4 = np.zeros_like(m1)
            m4[:, :-3] |= p4
            m4[:, 1:-2] |= p4
            m4[:, 2:-1] |= p4
            m4[:, 3:] |= p4
            return m1.astype(np.int16) + m2.astype(np.int16) + m3.astype(np.int16) + m4.astype(np.int16)

        scores = _base_score(71) - _base_score(67)
        cs = np.zeros((b_sz, n_bp + 1), dtype=np.int32)
        np.cumsum(scores, axis=1, out=cs[:, 1:])
        wsum = cs[:, window:] - cs[:, :-window]

        for r_i in range(b_sz):
            row_w = wsum[r_i]
            for arr_out, mask in (
                (tot_out, np.abs(row_w) >= thr_sum),
                (sen_out, row_w >= thr_sum),
                (ant_out, row_w <= -thr_sum),
            ):
                hits = np.flatnonzero(mask)
                if len(hits) > 0:
                    cnt, last = 0, -window
                    for h in hits:
                        if h >= last + window:
                            cnt += 1
                            last = int(h)
                    arr_out[s0 + r_i] = cnt

    return cpg_out, tot_out, sen_out, ant_out


def evaluate_collagen_codon_and_g4_table1(
    gene_label: str,
    dna_sub: str,
    aa_sub: str,
    n_trials: int = 10000,
    seed: int = 2026,
) -> Dict[str, object]:
    """
    Computes exact Gly/Pro/Ala codon usage and 10,000-trial Monte Carlo Z-scores +
    Phipson-Smyth empirical p-values under Exome Null A, 64%-GC Null B, and Exact
    Global CpG-Count-Conserving Null C2 (via log-space partition-function DP).
    """
    rng = np.random.default_rng(seed)
    n_cod = len(aa_sub)
    native_codons = [dna_sub[3 * k : 3 * k + 3] for k in range(n_cod)]
    next_is_g = [(k + 1 < n_cod) and (native_codons[k + 1][0] == "G") for k in range(n_cod)]
    c_nat = dna_sub.count("CG")
    if sum(_cpg_contrib(native_codons[k], next_is_g[k]) for k in range(n_cod)) != c_nat:
        raise RuntimeError(f"ABORT: Native CpG decomposition mismatch in {gene_label}")

    all_codons = [a + b + c for a in "ACGT" for b in "ACGT" for c in "ACGT"]
    cod_to_id = {c: i for i, c in enumerate(all_codons)}
    codon_ascii_lut = np.array([[ord(c[0]), ord(c[1]), ord(c[2])] for c in all_codons], dtype=np.uint8)

    def _codon_pcts(family_codons: List[str]) -> Dict[str, float]:
        subset = [c for c in native_codons if c in family_codons]
        tot = max(1, len(subset))
        return {c: round(100.0 * subset.count(c) / tot, 2) for c in family_codons}

    gly_pcts = _codon_pcts(["GGT", "GGC", "GGA", "GGG"])
    pro_pcts = _codon_pcts(["CCT", "CCC", "CCA", "CCG"])
    ala_pcts = _codon_pcts(["GCT", "GCC", "GCA", "GCG"])

    peak_sense, min_anti, nat_stalls, nat_sense_stalls, nat_anti_stalls = compute_g4hunter_metrics_detailed(dna_sub)

    # Sample Null A while preserving exact RNG call sequence from 04_sensitivity_and_robustness_checks.py
    grid_a = np.empty((n_trials, n_cod), dtype=np.int16)
    for k in range(n_cod):
        aa = aa_sub[k]
        nat = native_codons[k]
        nat_id = cod_to_id[nat]
        if aa not in HUMAN_EXOME_NULL_A:
            grid_a[:, k] = nat_id
            continue

        cands, probs = HUMAN_EXOME_NULL_A[aa]
        cand_ids = [cod_to_id[c] for c in cands]
        s_a = sum(probs)
        grid_a[:, k] = rng.choice(cand_ids, size=n_trials, p=[p / s_a for p in probs])

        nat_int = "CG" in nat
        nat_bnd = (nat[2] == "C") and next_is_g[k]
        p_old = [
            0.0 if (("CG" in c and not nat_int) or (c[2] == "C" and next_is_g[k] and not nat_bnd)) else p
            for c, p in zip(cands, probs)
        ]
        s_old = sum(p_old)
        if s_old > 0.0:
            _ = rng.choice(cand_ids, size=n_trials, p=[p / s_old for p in p_old])

        p_c1 = [
            p if ((("CG" in c) == nat_int) and ((c[2] == "C" and next_is_g[k]) == nat_bnd)) else 0.0
            for c, p in zip(cands, probs)
        ]
        s_c1 = sum(p_c1)
        if s_c1 > 0.0:
            _ = rng.choice(cand_ids, size=n_trials, p=[p / s_c1 for p in p_c1])

    # Null C2: Exact Global CpG-Count Conditional Sampling from P_NullA(seq | total_CpG == c_nat)
    bucket_probs = np.zeros((n_cod, 3), dtype=np.float64)
    bucket_ids: List[List[List[int]]] = [[[] for _ in range(3)] for _ in range(n_cod)]
    bucket_cond_p: List[List[List[float]]] = [[[] for _ in range(3)] for _ in range(n_cod)]

    for k in range(n_cod):
        aa = aa_sub[k]
        nat = native_codons[k]
        if aa not in HUMAN_EXOME_NULL_A:
            cv = _cpg_contrib(nat, next_is_g[k])
            bucket_probs[k, cv] = 1.0
            bucket_ids[k][cv] = [cod_to_id[nat]]
            bucket_cond_p[k][cv] = [1.0]
        else:
            cands, probs = HUMAN_EXOME_NULL_A[aa]
            s_tot = sum(probs)
            for c_str, p_val in zip(cands, probs):
                pn = p_val / s_tot
                cv = _cpg_contrib(c_str, next_is_g[k])
                bucket_probs[k, cv] += pn
                bucket_ids[k][cv].append(cod_to_id[c_str])
                bucket_cond_p[k][cv].append(pn)
            for cv in range(3):
                if bucket_probs[k, cv] > 0.0:
                    bucket_cond_p[k][cv] = [x / bucket_probs[k, cv] for x in bucket_cond_p[k][cv]]

    with np.errstate(divide="ignore"):
        log_bp = np.log(bucket_probs)

    log_z = np.full((n_cod + 1, c_nat + 1), -np.inf, dtype=np.float64)
    log_z[n_cod, 0] = 0.0
    for k in range(n_cod - 1, -1, -1):
        for r in range(c_nat + 1):
            terms = [
                log_bp[k, cv] + log_z[k + 1, r - cv]
                for cv in (0, 1, 2)
                if r >= cv and log_bp[k, cv] > -np.inf and log_z[k + 1, r - cv] > -np.inf
            ]
            if terms:
                mt = max(terms)
                log_z[k, r] = mt + np.log(sum(np.exp(t - mt) for t in terms))

    grid_c2 = np.empty((n_trials, n_cod), dtype=np.int16)
    rem = np.full(n_trials, c_nat, dtype=np.int32)
    for k in range(n_cod):
        chosen_cv = np.zeros(n_trials, dtype=np.int32)
        for r_val in np.unique(rem):
            mask = rem == r_val
            lprobs = np.array([
                (log_bp[k, cv] + log_z[k + 1, r_val - cv] - log_z[k, r_val])
                if (r_val >= cv and log_bp[k, cv] > -np.inf and log_z[k + 1, r_val - cv] > -np.inf)
                else -np.inf
                for cv in (0, 1, 2)
            ])
            probs_cv = np.exp(lprobs)
            probs_cv /= probs_cv.sum()
            chosen_cv[mask] = rng.choice([0, 1, 2], size=int(np.sum(mask)), p=probs_cv)
        rem -= chosen_cv
        for cv in (0, 1, 2):
            m_cv = chosen_cv == cv
            cnt_cv = int(np.sum(m_cv))
            if cnt_cv > 0:
                ids_cv = bucket_ids[k][cv]
                grid_c2[m_cv, k] = ids_cv[0] if len(ids_cv) == 1 else rng.choice(ids_cv, size=cnt_cv, p=bucket_cond_p[k][cv])
    if not np.all(rem == 0):
        raise RuntimeError(f"ABORT: Non-zero CpG remainder after Null C2 DP sampling in {gene_label}")

    # Sample 64%-GC Null B on an independent deterministic stream so Null A / Null C2 match Check 1 identically
    rng_b = np.random.default_rng(seed + 1000)
    grid_b = np.empty((n_trials, n_cod), dtype=np.int16)
    for k in range(n_cod):
        aa = aa_sub[k]
        nat = native_codons[k]
        if aa in GC64_NULL_B:
            cands_b, probs_b = GC64_NULL_B[aa]
            grid_b[:, k] = rng_b.choice([cod_to_id[c] for c in cands_b], size=n_trials, p=probs_b)
        else:
            grid_b[:, k] = cod_to_id[nat]

    # Cross-check vectorized G4Hunter batch scorer against scalar reference on first 25 trials
    cpg_chk, tot_chk, sen_chk, ant_chk = _g4hunter_batch_from_codon_grid(grid_c2[:25], codon_ascii_lut)
    for ti in range(min(25, n_trials)):
        s_ref = "".join(all_codons[idx_c] for idx_c in grid_c2[ti])
        _, _, rt, rs, ra = compute_g4hunter_metrics_detailed(s_ref)
        if (int(cpg_chk[ti]), int(tot_chk[ti]), int(sen_chk[ti]), int(ant_chk[ti])) != (s_ref.count("CG"), rt, rs, ra):
            raise RuntimeError(f"ABORT: Vectorized G4Hunter mismatch on trial {ti} in {gene_label}")

    _, stalls_a, sense_a, _ = _g4hunter_batch_from_codon_grid(grid_a, codon_ascii_lut)
    _, stalls_b, _, _ = _g4hunter_batch_from_codon_grid(grid_b, codon_ascii_lut)
    cpg_c2, stalls_c2, sense_c2, _ = _g4hunter_batch_from_codon_grid(grid_c2, codon_ascii_lut)
    if int(cpg_c2.min()) != c_nat or int(cpg_c2.max()) != c_nat:
        raise RuntimeError(f"ABORT: Null C2 CpG conservation failed in {gene_label}: [{cpg_c2.min()}, {cpg_c2.max()}] vs {c_nat}")

    # Realized Null C2 expected Gly/Pro/Ala codon usage on this template
    def _null_c_family_pcts(aa_letter: str, family_codons: List[str]) -> Dict[str, float]:
        pos = [k for k, a in enumerate(aa_sub) if a == aa_letter]
        if not pos:
            return {c: 0.0 for c in family_codons}
        sub_arr = grid_c2[:, pos].ravel()
        return {c: round(float(100.0 * np.mean(sub_arr == cod_to_id[c])), 2) for c in family_codons}

    null_c_gly = _null_c_family_pcts("G", ["GGT", "GGC", "GGA", "GGG"])
    null_c_pro = _null_c_family_pcts("P", ["CCT", "CCC", "CCA", "CCG"])
    null_c_ala = _null_c_family_pcts("A", ["GCT", "GCC", "GCA", "GCG"])

    def _z(obs: int, arr: np.ndarray) -> float:
        sd = float(np.std(arr))
        return round((obs - float(np.mean(arr))) / sd, 2) if sd > 1e-9 else 0.0

    def _p_emp_le(obs: int, arr: np.ndarray) -> float:
        return float((int(np.sum(arr <= obs)) + 1) / (n_trials + 1))

    return {
        "gene": gene_label,
        "triple_helix_bp": len(dna_sub),
        "native_cpg_count": int(c_nat),
        "gly_count": sum(1 for aa in aa_sub if aa == "G"),
        "pro_count": sum(1 for aa in aa_sub if aa == "P"),
        "ala_count": sum(1 for aa in aa_sub if aa == "A"),
        **{f"pct_{k}": v for k, v in gly_pcts.items()},
        "pct_GGT_plus_GGA": round(gly_pcts["GGT"] + gly_pcts["GGA"], 2),
        **{f"pct_{k}": v for k, v in pro_pcts.items()},
        "pct_CCT_plus_CCA": round(pro_pcts["CCT"] + pro_pcts["CCA"], 2),
        **{f"pct_{k}": v for k, v in ala_pcts.items()},
        **{f"null_c_pct_{k}": v for k, v in {**null_c_gly, **null_c_pro, **null_c_ala}.items()},
        "null_c_cpg_mean": round(float(np.mean(cpg_c2)), 2),
        "null_c_cpg_min": int(np.min(cpg_c2)),
        "null_c_cpg_max": int(np.max(cpg_c2)),
        "peak_sense_g4hunter": round(peak_sense, 3),
        "min_antisense_g4hunter": round(min_anti, 3),
        "native_stall_windows": int(nat_stalls),
        "native_sense_stall_windows": int(nat_sense_stalls),
        "native_antisense_stall_windows": int(nat_anti_stalls),
        "null_a_mean_stalls": round(float(np.mean(stalls_a)), 2),
        "null_a_sd_stalls": round(float(np.std(stalls_a)), 2),
        "z_score_null_a": _z(nat_stalls, stalls_a),
        "p_emp_total_null_a": _p_emp_le(nat_stalls, stalls_a),
        "null_a_sense_mean_stalls": round(float(np.mean(sense_a)), 2),
        "null_a_sense_sd_stalls": round(float(np.std(sense_a)), 2),
        "z_score_sense_null_a": _z(nat_sense_stalls, sense_a),
        "p_emp_sense_null_a": _p_emp_le(nat_sense_stalls, sense_a),
        "null_b_mean_stalls": round(float(np.mean(stalls_b)), 2),
        "z_score_null_b": _z(nat_stalls, stalls_b),
        "null_c_cpg_mean_stalls": round(float(np.mean(stalls_c2)), 2),
        "null_c_cpg_sd_stalls": round(float(np.std(stalls_c2)), 2),
        "z_score_null_c_cpg": _z(nat_stalls, stalls_c2),
        "p_emp_total_null_c_cpg": _p_emp_le(nat_stalls, stalls_c2),
        "null_c_cpg_sense_mean_stalls": round(float(np.mean(sense_c2)), 2),
        "null_c_cpg_sense_sd_stalls": round(float(np.std(sense_c2)), 2),
        "z_score_sense_null_c_cpg": _z(nat_sense_stalls, sense_c2),
        "p_emp_sense_null_c_cpg": _p_emp_le(nat_sense_stalls, sense_c2),
    }


# ---------------------------------------------------------------------------
# 6. End-to-End Pipeline Execution
# ---------------------------------------------------------------------------

def extract_domain_for_locus(
    spec: LocusSpec,
    cds_dna: str,
    protein_aa: str,
    coding_exons: List[Tuple[int, int]],
) -> Tuple[str, str, float, float, int]:
    """
    Extracts the target repetitive domain sequence and computes:
      (domain_dna, domain_aa, modal_or_mean_exon_bp, mean_exon_bp, imperfection_count)
    """
    imperfections = 0

    if spec.domain_mode == "longest_gly_x_y":
        dom_dna, dom_aa, imperfections = find_longest_pure_gly_x_y_cds(cds_dna, protein_aa)
        helical_exons = [bp for ex_num, bp in coding_exons if spec.exon_range and spec.exon_range[0] <= ex_num <= spec.exon_range[1]]
        # Modal 54-bp cassette + mean exon length across triple helix
        vals, counts = np.unique(helical_exons, return_counts=True)
        modal_bp = float(vals[np.argmax(counts)])
        mean_bp = float(np.mean(helical_exons))
        return dom_dna, dom_aa, modal_bp, mean_bp, imperfections

    if spec.domain_mode == "imperfect_gly_x_y" and spec.aa_range:
        s_aa, e_aa = spec.aa_range[0] - 1, min(len(protein_aa), spec.aa_range[1])
        dom_aa = protein_aa[s_aa:e_aa]
        dom_dna = cds_dna[3 * s_aa : 3 * e_aa]
        imperfections = count_gly_x_y_imperfections(dom_aa)
        helical_bp = float(len(dom_dna))
        return dom_dna, dom_aa, helical_bp, helical_bp, imperfections

    if spec.domain_mode == "internal_cds_exons" and spec.exon_range:
        ex_bps = [bp for ex_num, bp in coding_exons if spec.exon_range[0] <= ex_num <= spec.exon_range[1]]
        mean_bp = float(np.mean(ex_bps))
        return cds_dna, protein_aa, mean_bp, mean_bp, 0

    if spec.domain_mode == "pevk_exons":
        # Identify the dense cluster of small (72-105 bp) Phase 1-1 PEVK exons in TTN I-band
        pevk_ex = [bp for ex_num, bp in coding_exons if 105 <= ex_num <= 235 and 66 <= bp <= 114]
        if not pevk_ex:
            pevk_ex = [bp for _, bp in coding_exons if 72 <= bp <= 102]
        mean_bp = float(np.mean(pevk_ex))
        # Extract Pro-Glu-Val-Lys enriched coding block (>65% P+E+V+K over 60-aa sliding window)
        pevk_scores = [
            sum(protein_aa[i : i + 60].count(x) for x in "PEVK") / 60.0
            for i in range(0, len(protein_aa) - 60, 10)
        ]
        peak_idx = int(np.argmax(pevk_scores)) * 10
        s_aa = max(0, peak_idx - 600)
        e_aa = min(len(protein_aa), peak_idx + 1400)
        return cds_dna[3 * s_aa : 3 * e_aa], protein_aa[s_aa:e_aa], mean_bp, mean_bp, 0

    if spec.domain_mode == "largest_single_exon":
        # Locate the largest coding exon (e.g., TTN Exon 326 [17,106 bp], FLG Exon 3 [~12.2 kb], Fib-H Exon 2 [15,750 bp])
        cum_bp = 0
        best_slice = (0, len(cds_dna))
        max_bp = 0
        for _, bp in coding_exons:
            if bp > max_bp:
                max_bp = bp
                best_slice = (cum_bp, cum_bp + bp)
            cum_bp += bp
        s_nt, e_nt = best_slice
        # Align to codon frame
        s_nt -= s_nt % 3
        e_nt -= (e_nt - s_nt) % 3
        dom_dna = cds_dna[s_nt:e_nt]
        dom_aa = protein_aa[s_nt // 3 : e_nt // 3]
        return dom_dna, dom_aa, float(max_bp), float(max_bp), 0

    if spec.domain_mode in ("exon_slice", "aa_slice") and spec.aa_range:
        s_aa, e_aa = spec.aa_range[0] - 1, min(len(protein_aa), spec.aa_range[1])
        dom_aa = protein_aa[s_aa:e_aa]
        dom_dna = cds_dna[3 * s_aa : 3 * e_aa]
        if spec.exon_range:
            ex_bps = [bp for ex_num, bp in coding_exons if spec.exon_range[0] <= ex_num <= spec.exon_range[1]]
            mean_bp = float(np.mean(ex_bps)) if ex_bps else float(len(dom_dna))
        else:
            mean_bp = spec.fallback_mean_exon_bp or float(len(dom_dna))
        return dom_dna, dom_aa, mean_bp, mean_bp, 0

    # Default: full_cds
    mean_bp = spec.fallback_mean_exon_bp or float(np.mean([bp for _, bp in coding_exons]))
    return cds_dna, protein_aa, mean_bp, mean_bp, 0


def main() -> None:
    parser = argparse.ArgumentParser(description="Fetch NCBI RefSeq/GenBank records and compute Tables 1 & 2.")
    parser.add_argument("--email", type=str, default=os.environ.get("NCBI_EMAIL", "bioinformatics@example.org"),
                        help="Email address required by NCBI Entrez E-utilities.")
    parser.add_argument("--api-key", type=str, default=os.environ.get("NCBI_API_KEY", None),
                        help="Optional NCBI API key for 10 req/sec rate limit.")
    parser.add_argument("--trials", type=int, default=10000,
                        help="Number of synonymous Monte Carlo permutations for Table 1 (default: 10000).")
    parser.add_argument("--seed", type=int, default=2026,
                        help="Base random seed for Table 1 Monte Carlo Null A/B/C2 (default: 2026).")
    parser.add_argument("--out-dir", type=Path, default=Path("data"),
                        help="Output directory for CSV, JSON, and cached GenBank files.")
    args = parser.parse_args()

    cache_dir = args.out_dir / "genbank_cache"
    args.out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Fetch all unique GenBank/RefSeq records
    all_accessions = sorted({s.accession for s in BENCHMARK_LOCI} | set(EXTRA_ACCESSIONS.values()))
    records: Dict[str, SeqRecord] = {}
    for acc in all_accessions:
        records[acc] = fetch_genbank_record(acc, cache_dir=cache_dir, email=args.email, api_key=args.api_key)

    # 2. Compute Table 2: 13-Locus Structural Genome Phase Diagram
    table2_rows: List[Dict[str, object]] = []
    collagen_domains_for_table1: Dict[str, Tuple[str, str]] = {}

    for spec in BENCHMARK_LOCI:
        rec = records[spec.accession]
        cds_dna, protein_aa, coding_exons = extract_cds_and_coding_exons(rec)
        dom_dna, dom_aa, rep_exon_bp, mean_exon_bp, imperfections = extract_domain_for_locus(
            spec, cds_dna, protein_aa, coding_exons
        )

        # 1) Full 180-bp Okazaki-window sliding off-diagonal nucleotide identity
        min_off_180 = max(9, spec.repeat_unit_bp // 2)
        mean_180_id, max_180_id = compute_off_diagonal_identity(
            dom_dna, window=OKAZAKI_WINDOW_BP, min_offset=min_off_180
        )

        # 2) Exon-cassette homology footprint w_cass = min(round(b), L_c)
        w_cass = min(int(round(rep_exon_bp)), OKAZAKI_WINDOW_BP)
        if w_cass < OKAZAKI_WINDOW_BP:
            min_off_cass = max(18, spec.repeat_unit_bp)
            mean_cass_id, max_cass_id = compute_off_diagonal_identity(
                dom_dna,
                window=w_cass,
                min_offset=min_off_cass,
                step=3,
                max_windows=1200,
            )
        else:
            mean_cass_id, max_cass_id = mean_180_id, max_180_id

        # Regime I sub-Okazaki loci report max cassette-footprint identity w = min(b, L_c);
        # Regime II desynchronized multi-domain arrays (TTN Exon 326, KRT10 Rod) report mean 180-bp identity;
        # all other loci report max 180-bp off-diagonal identity.
        if spec.quadrant_regime.startswith("Regime I:"):
            reported_i_seq = max_cass_id
        elif spec.locus_key in ("TTN_Exon326", "KRT10_Rod"):
            reported_i_seq = mean_180_id
        else:
            reported_i_seq = max_180_id

        b_over_lc = round(rep_exon_bp / OKAZAKI_WINDOW_BP, 2)
        lambda_unit = round(spec.repeat_unit_bp / OKAZAKI_WINDOW_BP, 2)
        peak_g4, min_imotif, stall_wins = compute_g4hunter_metrics(dom_dna)

        table2_rows.append({
            "row_id": spec.row_id,
            "locus_key": spec.locus_key,
            "display_name": spec.display_name,
            "gene_symbol": spec.gene_symbol,
            "organism": spec.organism,
            "accession": spec.accession,
            "representative_exon_bp": round(rep_exon_bp, 1),
            "mean_exon_bp": round(mean_exon_bp, 1),
            "b_over_Lc": b_over_lc,
            "repeat_unit_bp": spec.repeat_unit_bp,
            "lambda_unit": lambda_unit,
            "cassette_window_bp": w_cass,
            "mean_cassette_offdiag_id_pct": round(mean_cass_id, 2),
            "max_cassette_offdiag_id_pct": round(max_cass_id, 2),
            "mean_180bp_offdiag_id_pct": round(mean_180_id, 2),
            "max_180bp_offdiag_id_pct": round(max_180_id, 2),
            "reported_I_seq_pct": round(reported_i_seq, 1),
            "gly_xy_imperfections": imperfections,
            "multimer_m": spec.multimer_m,
            "poison_pct": spec.poison_pct,
            "trc_regime": spec.trc_regime,
            "polymorphism_pct": spec.polymorphism_pct,
            "polymorphism_note": spec.polymorphism_note,
            "peak_sense_g4hunter": round(peak_g4, 3),
            "g4_stall_windows": stall_wins,
            "quadrant_regime": spec.quadrant_regime,
        })

        if spec.gene_symbol in ("COL1A1", "COL3A1", "COL10A1", "COL8A1"):
            collagen_domains_for_table1[spec.gene_symbol] = (dom_dna, dom_aa)

    # Also extract COL1A2 (NM_000089.4) for Table 1 and Spider MaSp1 (EF595246.1) cross-check
    col1a2_cds, col1a2_aa, _ = extract_cds_and_coding_exons(records[EXTRA_ACCESSIONS["COL1A2"]])
    c1a2_dna, c1a2_aa, _ = find_longest_pure_gly_x_y_cds(col1a2_cds, col1a2_aa)
    collagen_domains_for_table1["COL1A2"] = (c1a2_dna, c1a2_aa)

    masp1_cds, masp1_aa, masp1_exons = extract_cds_and_coding_exons(records[EXTRA_ACCESSIONS["MaSp1_Lh"]])
    masp1_mean_id, masp1_max_id = compute_off_diagonal_identity(masp1_cds, window=OKAZAKI_WINDOW_BP, min_offset=90)

    # 3. Compute Table 1: Synonymous Codon Usage & 10,000-Trial Monte Carlo Null A/B/C2
    print(f"[Monte Carlo] Running {args.trials}-trial Null A / B / Exact CpG Null C2 benchmarks across 5 collagen genes...")
    table1_order = ["COL1A1", "COL1A2", "COL3A1", "COL10A1", "COL8A1"]
    table1_rows: List[Dict[str, object]] = []
    for idx_g, g_sym in enumerate(table1_order):
        d_seq, a_seq = collagen_domains_for_table1[g_sym]
        res = evaluate_collagen_codon_and_g4_table1(g_sym, d_seq, a_seq, n_trials=args.trials, seed=args.seed + idx_g)
        table1_rows.append(res)
        print(
            f"  {g_sym:8s} | {res['triple_helix_bp']:4d} bp | CpG={res['native_cpg_count']:3d} | "
            f"GGT+GGA={res['pct_GGT_plus_GGA']:5.1f}% | GGG={res['pct_GGG']:4.1f}% | "
            f"Peak G4H={res['peak_sense_g4hunter']:.2f} | "
            f"Z_sense(C2)={res['z_score_sense_null_c_cpg']:+6.2f} (p={res['p_emp_sense_null_c_cpg']:.2e}) | "
            f"Z_tot(C2)={res['z_score_null_c_cpg']:+6.2f}"
        )

    # 4. Write CSV and JSON outputs for Quarto (.qmd) ingestion (UTF-8 without BOM)
    df_t1 = pd.DataFrame(table1_rows)
    df_t2 = pd.DataFrame(table2_rows)

    t1_csv = args.out_dir / "table1_codon_g4_benchmark.csv"
    t1_json = args.out_dir / "table1_codon_g4_benchmark.json"
    t2_csv = args.out_dir / "table2_13_loci_phase_diagram.csv"
    t2_json = args.out_dir / "table2_13_loci_phase_diagram.json"
    summary_json = args.out_dir / "validation_summary.json"

    df_t1.to_csv(t1_csv, index=False, encoding="utf-8")
    t1_json.write_text(json.dumps(table1_rows, indent=2), encoding="utf-8")

    df_t2.to_csv(t2_csv, index=False, encoding="utf-8")
    t2_json.write_text(json.dumps(table2_rows, indent=2), encoding="utf-8")

    summary_payload = {
        "okazaki_window_bp": OKAZAKI_WINDOW_BP,
        "cassette_footprint_rule": "w_cass = min(round(representative_exon_bp), 180); step=3, max_windows=1200, min_offset=max(18, repeat_unit_bp) for w_cass < 180",
        "g4hunter_window_nt": G4_WINDOW_NT,
        "g4hunter_stall_threshold": G4_STALL_THRESHOLD,
        "monte_carlo_trials": args.trials,
        "spider_MaSp1_EF595246_crosscheck": {
            "accession": EXTRA_ACCESSIONS["MaSp1_Lh"],
            "single_exon_cds_bp": len(masp1_cds),
            "exon_count": len(masp1_exons),
            "b_over_Lc": round(len(masp1_cds) / OKAZAKI_WINDOW_BP, 2),
            "mean_180bp_offdiag_id_pct": round(masp1_mean_id, 2),
            "max_180bp_offdiag_id_pct": round(masp1_max_id, 2),
        },
        "files_written": [str(t1_csv), str(t1_json), str(t2_csv), str(t2_json)],
    }
    summary_json.write_text(json.dumps(summary_payload, indent=2), encoding="utf-8")
    for p_out in (t1_csv, t1_json, t2_csv, t2_json, summary_json):
        assert not p_out.read_bytes().startswith(b"\xef\xbb\xbf"), f"BOM detected in {p_out}"
    print(f"\n[Done] Wrote validated CSV and JSON artifacts to: {args.out_dir.resolve()}")


if __name__ == "__main__":
    main()