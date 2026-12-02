#!/usr/bin/env python3
"""
Phase 2: Genome-Wide GRCh38 MANE Select v1.4 Exon & Origin-Proximal CpG Zone Ingestion
and Cross-OS WSL1 Ubuntu bedtools Distance Calculation.
"""

from __future__ import annotations

import gzip
import hashlib
import os
import shutil
import subprocess
import sys
from pathlib import Path

import httpx
import polars as pl

# Paths (portable across Windows UM790 Pro & Linux/macOS external environments)
WORKSPACE = Path(__file__).resolve().parent.parent
DATA_DIR = WORKSPACE / "data"
RESULTS_DIR = WORKSPACE / "results"


def resolve_shared_file(subdir: str, filename: str) -> Path:
    shared_root = Path(os.environ.get("STRUCTURAL_SHARED_DATA", r"C:\Research\99_SHARED_DATA"))
    raw_root = WORKSPACE / "data" / "raw"
    for cand in (
        shared_root / subdir / filename,
        shared_root / filename,
        raw_root / subdir / filename,
        raw_root / filename,
    ):
        if cand.exists() and cand.stat().st_size > 0:
            return cand
    if "STRUCTURAL_SHARED_DATA" in os.environ or shared_root.exists():
        return shared_root / subdir / filename
    return raw_root / subdir / filename


MANE_URL = "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.4/MANE.GRCh38.v1.4.ensembl_genomic.gff.gz"
CPG_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cpgIslandExt.txt.gz"

MANE_GFF_PATH = resolve_shared_file("genomes_GRCh38", "MANE.GRCh38.v1.4.ensembl_genomic.gff.gz")
CPG_TXT_PATH = resolve_shared_file("genomes_GRCh38", "hg38_cpgIslandExt.txt.gz")

EXONS_PARQUET = DATA_DIR / "grch38_mane_exons.parquet"
EXONS_BED = DATA_DIR / "grch38_mane_exons.bed"
EXONS_SORTED_BED = DATA_DIR / "grch38_mane_exons.sorted.bed"
CPG_BED = DATA_DIR / "grch38_origin_cpg_zones.bed"
CPG_SORTED_BED = DATA_DIR / "grch38_origin_cpg_zones.sorted.bed"
CLOSEST_TSV = RESULTS_DIR / "grch38_exons_vs_initiation_zones.tsv"

ALLOWED_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}


def sha256_short(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:12]


def download_if_missing(url: str, dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        print(f"[CACHE] Verified existing file: {dest} ({dest.stat().st_size:,} bytes)")
        return

    print(f"[DOWNLOAD] Fetching {url} -> {dest}")
    tmp = dest.with_suffix(dest.suffix + ".tmp")
    with httpx.Client(timeout=120.0, follow_redirects=True, headers={"User-Agent": "UM790Pro-StructuralErrorThreshold/1.0"}) as client:
        with client.stream("GET", url) as resp:
            resp.raise_for_status()
            with tmp.open("wb") as out:
                for chunk in resp.iter_bytes(chunk_size=1 << 18):
                    out.write(chunk)
    if not tmp.exists() or tmp.stat().st_size == 0:
        raise RuntimeError(f"ABORT: Downloaded file is empty: {url}")
    tmp.replace(dest)
    print(f"[DOWNLOAD] Completed: {dest} ({dest.stat().st_size:,} bytes)")


def parse_gff3_attributes(attr_str: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for item in attr_str.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            attrs[k] = v
    return attrs


def parse_mane_exons(gff_gz_path: Path) -> pl.DataFrame:
    rows: list[dict[str, object]] = []
    with gzip.open(gff_gz_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            chrom, _source, feature_type, start_s, end_s, _score, strand, _phase, attr_s = parts
            if feature_type != "exon":
                continue
            if chrom not in ALLOWED_CHROMS:
                continue

            attrs = parse_gff3_attributes(attr_s)
            tags = {t.strip() for t in attrs.get("tag", "").split(",") if t.strip()}
            if "MANE_Select" not in tags:
                continue

            start = int(start_s)
            end = int(end_s)
            if end < start:
                raise ValueError(f"Invalid exon coordinates: {chrom}:{start}-{end}")

            transcript_id = attrs.get("transcript_id") or attrs.get("Parent")
            gene_id = attrs.get("gene_id")
            gene_name = attrs.get("gene_name", "")
            exon_id = attrs.get("exon_id", "")
            exon_number_s = attrs.get("exon_number")
            if not transcript_id or not gene_id or not exon_number_s:
                raise ValueError(f"Missing required MANE GFF3 attribute in line: {attr_s[:120]}")

            exon_number = int(exon_number_s)
            rows.append(
                {
                    "exon_uid": f"{transcript_id}:{exon_number}",
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "length_bp": end - start + 1,
                    "strand": strand,
                    "gene_id": gene_id,
                    "gene_id_base": gene_id.split(".", 1)[0],
                    "gene_name": gene_name,
                    "transcript_id": transcript_id,
                    "transcript_id_base": transcript_id.split(".", 1)[0],
                    "exon_id": exon_id,
                    "exon_number": exon_number,
                }
            )

    if not rows:
        raise RuntimeError("ABORT: Parsed 0 MANE_Select exons from GFF3!")

    df = pl.DataFrame(rows)

    # Validate unique exon_uid and compute total_exons per parent transcript
    if df["exon_uid"].n_unique() != df.height:
        raise RuntimeError(
            f"ABORT: Duplicate exon_uid detected ({df.height} rows vs {df['exon_uid'].n_unique()} unique)"
        )

    tx_counts = df.group_by("transcript_id").agg(
        pl.len().alias("total_exons"),
        pl.col("exon_number").min().alias("_min_ex"),
        pl.col("exon_number").max().alias("_max_ex"),
    )
    bad_tx = tx_counts.filter((pl.col("_min_ex") != 1) | (pl.col("_max_ex") != pl.col("total_exons")))
    if bad_tx.height > 0:
        raise RuntimeError(f"ABORT: {bad_tx.height} transcripts have non-contiguous exon numbering!")

    df = (
        df.join(tx_counts.select(["transcript_id", "total_exons"]), on="transcript_id", how="left")
        .with_columns(
            pl.when(pl.col("total_exons") == 1)
            .then(pl.lit("Single_Exon"))
            .when(pl.col("exon_number") == 1)
            .then(pl.lit("First_5Prime"))
            .when(pl.col("exon_number") == pl.col("total_exons"))
            .then(pl.lit("Last_3Prime"))
            .otherwise(pl.lit("Internal_Exon"))
            .alias("exon_class")
        )
    )

    # Sanity-check strand orientation: on '-' strand, exon_number=1 must have higher start than Last_3Prime
    neg_check = (
        df.filter((pl.col("strand") == "-") & (pl.col("total_exons") > 1))
        .group_by("transcript_id")
        .agg(
            pl.col("start").filter(pl.col("exon_class") == "First_5Prime").first().alias("first_start"),
            pl.col("start").filter(pl.col("exon_class") == "Last_3Prime").first().alias("last_start"),
        )
        .filter(pl.col("first_start") <= pl.col("last_start"))
    )
    if neg_check.height > 0:
        raise RuntimeError(f"ABORT: {neg_check.height} minus-strand transcripts violate 5'->3' exon numbering!")

    return df


def write_exons_bed(df: pl.DataFrame, bed_path: Path) -> None:
    # 0-based half-open BED6: chrom, start-1, end, exon_uid, length_bp, strand
    bed_df = df.select(
        pl.col("chrom"),
        (pl.col("start") - 1).alias("start0"),
        pl.col("end"),
        pl.col("exon_uid"),
        pl.col("length_bp"),
        pl.col("strand"),
    )
    with bed_path.open("w", encoding="utf-8", newline="\n") as out:
        for row in bed_df.iter_rows():
            out.write(f"{row[0]}\t{row[1]}\t{row[2]}\t{row[3]}\t{row[4]}\t{row[5]}\n")


def parse_and_write_cpg_bed(cpg_gz_path: Path, bed_path: Path) -> int:
    count = 0
    chroms_seen: set[str] = set()
    with gzip.open(cpg_gz_path, "rt", encoding="utf-8") as fh, bed_path.open("w", encoding="utf-8", newline="\n") as out:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 6:
                raise ValueError(f"Unexpected cpgIslandExt schema (<6 cols): {line[:100]}")
            chrom = parts[1]
            if chrom not in ALLOWED_CHROMS:
                continue
            start0 = int(parts[2])
            end = int(parts[3])
            if end <= start0:
                raise ValueError(f"Invalid CpG interval: {chrom}:{start0}-{end}")
            name = parts[4].replace(" ", "_")
            length = int(parts[5])
            out.write(f"{chrom}\t{start0}\t{end}\t{name}\t{length}\t.\n")
            chroms_seen.add(chrom)
            count += 1

    if count == 0:
        raise RuntimeError("ABORT: Parsed 0 CpG islands from UCSC hg38 track!")
    missing_chroms = ALLOWED_CHROMS - chroms_seen
    if missing_chroms:
        raise RuntimeError(f"ABORT: CpG island track missing primary chromosomes: {sorted(missing_chroms)}")
    return count


def to_wsl_path(p: Path) -> str:
    resolved = p.resolve()
    drive = resolved.drive.rstrip(":").lower()
    rel = resolved.as_posix().split(":/", 1)[1]
    return f"/mnt/{drive}/{rel}"


def run_wsl_bedtools_closest() -> int:
    if sys.platform != "win32" and shutil.which("bedtools"):
        exons_bed_p = EXONS_BED.as_posix()
        exons_sorted_p = EXONS_SORTED_BED.as_posix()
        cpg_bed_p = CPG_BED.as_posix()
        cpg_sorted_p = CPG_SORTED_BED.as_posix()
        closest_tsv_p = CLOSEST_TSV.as_posix()
        bash_cmd = (
            "set -euo pipefail; export LC_ALL=C; "
            f"bedtools sort -i '{exons_bed_p}' > '{exons_sorted_p}'; "
            f"bedtools sort -i '{cpg_bed_p}' > '{cpg_sorted_p}'; "
            f"bedtools closest -a '{exons_sorted_p}' -b '{cpg_sorted_p}' -d -t first > '{closest_tsv_p}'"
        )
        print("[BEDTOOLS] Running native bedtools sort & bedtools closest -d -t first...")
        proc = subprocess.run(["bash", "-c", bash_cmd], capture_output=True, text=True)
    else:
        exons_bed_wsl = to_wsl_path(EXONS_BED)
        exons_sorted_wsl = to_wsl_path(EXONS_SORTED_BED)
        cpg_bed_wsl = to_wsl_path(CPG_BED)
        cpg_sorted_wsl = to_wsl_path(CPG_SORTED_BED)
        closest_tsv_wsl = to_wsl_path(CLOSEST_TSV)

        bash_cmd = (
            "set -euo pipefail; "
            "export LC_ALL=C; "
            f"~/miniforge3/envs/bio/bin/bedtools sort -i '{exons_bed_wsl}' > '{exons_sorted_wsl}'; "
            f"~/miniforge3/envs/bio/bin/bedtools sort -i '{cpg_bed_wsl}' > '{cpg_sorted_wsl}'; "
            f"~/miniforge3/envs/bio/bin/bedtools closest -a '{exons_sorted_wsl}' -b '{cpg_sorted_wsl}' -d -t first > '{closest_tsv_wsl}'"
        )
        print("[WSL1 BEDTOOLS] Running bedtools sort & bedtools closest -d -t first...")
        proc = subprocess.run(
            ["wsl.exe", "-d", "Ubuntu", "--", "bash", "-c", bash_cmd],
            capture_output=True,
            text=True,
        )
    if proc.returncode != 0:
        print(proc.stdout, file=sys.stderr)
        print(proc.stderr, file=sys.stderr)
        raise RuntimeError(f"ABORT: WSL1 bedtools failed with exit code {proc.returncode}")

    # Verify line count and zero unmatched (-1) distances
    n_lines = 0
    neg_dist = 0
    with CLOSEST_TSV.open("r", encoding="utf-8") as fh:
        for line in fh:
            n_lines += 1
            parts = line.rstrip("\n").split("\t")
            if len(parts) != 13:
                raise RuntimeError(f"ABORT: Expected 13 columns in bedtools closest output, got {len(parts)} on line {n_lines}")
            if int(parts[12]) < 0:
                neg_dist += 1
    if neg_dist > 0:
        raise RuntimeError(f"ABORT: {neg_dist} exons had negative/unmatched bedtools closest distance!")
    return n_lines


def main() -> None:
    print("=" * 72)
    print("  PHASE 2: GENOME-WIDE GRCh38 MANE v1.4 & CpG INITIATION ZONE INGEST  ")
    print("=" * 72)

    DATA_DIR.mkdir(parents=True, exist_ok=True)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Ensure official GRCh38 reference files are present
    download_if_missing(MANE_URL, MANE_GFF_PATH)
    download_if_missing(CPG_URL, CPG_TXT_PATH)

    # 2. Parse MANE_Select exons & write Parquet + 0-based BED
    df_exons = parse_mane_exons(MANE_GFF_PATH)
    df_exons.write_parquet(EXONS_PARQUET)
    write_exons_bed(df_exons, EXONS_BED)

    # Parse UCSC hg38 CpG islands & write 0-based BED
    n_cpg = parse_and_write_cpg_bed(CPG_TXT_PATH, CPG_BED)

    # 3. Cross-OS WSL1 Ubuntu bedtools sort + closest
    n_closest = run_wsl_bedtools_closest()
    if n_closest != df_exons.height:
        raise RuntimeError(
            f"ABORT: Row mismatch between MANE exons ({df_exons.height}) and bedtools closest ({n_closest})!"
        )

    # Concise verification summary
    class_summary = (
        df_exons.group_by("exon_class")
        .agg(
            pl.len().alias("n_exons"),
            pl.col("length_bp").median().alias("median_bp"),
            pl.col("length_bp").quantile(0.25).alias("q25_bp"),
            pl.col("length_bp").quantile(0.75).alias("q75_bp"),
        )
        .sort("n_exons", descending=True)
    )

    print(f"\n[OK] MANE Select Transcripts : {df_exons['transcript_id'].n_unique():,}")
    print(f"[OK] MANE Select Exons       : {df_exons.height:,}")
    print(f"[OK] Primary Chromosomes     : {df_exons['chrom'].n_unique()}")
    print(f"[OK] hg38 CpG Initiation Zones: {n_cpg:,}")
    print(f"[OK] bedtools closest rows   : {n_closest:,} (100% matched, 0 negative distances)")
    print(f"[HASH] {EXONS_PARQUET.name}: {sha256_short(EXONS_PARQUET)} | {CLOSEST_TSV.name}: {sha256_short(CLOSEST_TSV)}")
    print("\nExon Class Breakdown:")
    print(class_summary)


if __name__ == "__main__":
    main()
