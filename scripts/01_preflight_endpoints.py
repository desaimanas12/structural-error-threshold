import sys, json, httpx, duckdb, polars as pl
from pathlib import Path

print("\n======================================================================")
print("  PHASE 1 PRE-FLIGHT: THE STRUCTURAL ERROR THRESHOLD (LIVE API AUDIT) ")
print("======================================================================")

client = httpx.Client(timeout=30.0, headers={"User-Agent": "UM790Pro-StructuralErrorThreshold/1.0"})

# 1. Ensembl GRCh38 Live Canonical Transcript & Exon Architecture (TP53)
ens_url = "https://rest.ensembl.org/lookup/symbol/homo_sapiens/TP53?expand=1;content-type=application/json"
r_ens = client.get(ens_url)
r_ens.raise_for_status()
gene = r_ens.json()
canonical = next((t for t in gene.get("Transcript", []) if t.get("is_canonical") == 1), gene["Transcript"][0])
exons = canonical.get("Exon", [])
if not exons:
    raise RuntimeError("ABORT: Ensembl returned 0 exons for canonical transcript!")

exon_rows = []
for idx, ex in enumerate(exons, 1):
    start, end = int(ex["start"]), int(ex["end"])
    exon_rows.append({
        "exon_rank": idx,
        "exon_id": ex["id"],
        "chrom": f"chr{ex['seq_region_name']}",
        "start": start,
        "end": end,
        "strand": "+" if ex["strand"] == 1 else "-",
        "length_bp": end - start + 1
    })

df_exons = pl.DataFrame(exon_rows)
Path("data").mkdir(exist_ok=True)
Path("results").mkdir(exist_ok=True)
df_exons.write_parquet("data/tp53_canonical_exons.parquet")

# Write 0-based BED file for WSL1 Bioconda bedtools
bed_lines = [f"{r['chrom']}\t{r['start']-1}\t{r['end']}\t{r['exon_id']}\t{r['length_bp']}\t{r['strand']}" for r in exon_rows]
Path("data/tp53_exons.bed").write_text("\n".join(bed_lines) + "\n", encoding="utf-8")

print(f"[1/4] ENSEMBL GRCh38 LIVE: {gene['display_name']} ({gene['id']}) | Canonical: {canonical['id']} | Exons: {len(exon_rows)}")

# 2. Ensembl Sequence & G4Hunter / GC-Skew Sliding Window Scan on Longest Exon
longest_ex = max(exon_rows, key=lambda x: x["length_bp"])
seq_url = f"https://rest.ensembl.org/sequence/id/{longest_ex['exon_id']}?content-type=application/json"
r_seq = client.get(seq_url)
r_seq.raise_for_status()
seq = r_seq.json()["seq"].upper()
gc_pct = round(100.0 * (seq.count("G") + seq.count("C")) / len(seq), 2)

def g4hunter_max(s: str, win: int = 25) -> float:
    scores = []
    for i in range(max(1, len(s) - win + 1)):
        w = s[i:i+win]
        g_sc = sum(min(len(run), 4) * len(run) for run in [r for r in w.replace("A"," ").replace("T"," ").replace("C"," ").split() if r])
        c_sc = sum(min(len(run), 4) * len(run) for run in [r for r in w.replace("A"," ").replace("T"," ").replace("G"," ").split() if r])
        scores.append(abs(g_sc - c_sc) / float(win))
    return round(max(scores), 3) if scores else 0.0

max_g4 = g4hunter_max(seq, 25)
print(f"[2/4] SEQUENCE & G4HUNTER: Exon {longest_ex['exon_id']} ({len(seq)} bp) | GC: {gc_pct}% | Max 25bp G4Hunter Score: {max_g4}")

# 3. UCSC Genome Browser REST API (hg38 chr17 TP53 Locus)
chrom_ucsc = f"chr{gene['seq_region_name']}"
ucsc_url = f"https://api.genome.ucsc.edu/getData/track?genome=hg38;track=encodeCcreCombined;chrom={chrom_ucsc};start={gene['start']};end={gene['end']}"
r_ucsc = client.get(ucsc_url)
r_ucsc.raise_for_status()
ucsc_items = r_ucsc.json().get("encodeCcreCombined", [])
print(f"[3/4] UCSC hg38 REST API : {chrom_ucsc}:{gene['start']}-{gene['end']} | Verified {len(ucsc_items)} overlapping ENCODE cCRE elements")

# 4. gnomAD v4 GraphQL Live Constraint Schema Audit
gnomad_query = """
query GeneConstraint($geneSymbol: String!) {
  gene(gene_symbol: $geneSymbol, reference_genome: GRCh38) {
    gene_id
    symbol
    gnomad_constraint {
      pli
      oe_lof
      oe_lof_upper
      oe_mis
    }
  }
}
"""
r_gnomad = client.post("https://gnomad.broadinstitute.org/api", json={"query": gnomad_query, "variables": {"geneSymbol": "TP53"}})
r_gnomad.raise_for_status()
g_data = r_gnomad.json().get("data", {}).get("gene", {})
c_metrics = g_data.get("gnomad_constraint") or {}
print(f"[4/4] gnomAD v4 GraphQL  : {g_data.get('symbol')} ({g_data.get('gene_id')}) | pLI: {c_metrics.get('pli')} | LOEUF (oe_lof_upper): {c_metrics.get('oe_lof_upper')} | oe_mis: {c_metrics.get('oe_mis')}")

# DuckDB Summary Stats over Parquet
con = duckdb.connect()
stats = con.execute("""
    SELECT
        COUNT(*) AS total_exons,
        MIN(length_bp) AS min_exon_bp,
        CAST(ROUND(AVG(length_bp), 1) AS DOUBLE) AS mean_exon_bp,
        CAST(MEDIAN(length_bp) AS INTEGER) AS median_exon_bp,
        MAX(length_bp) AS max_exon_bp,
        SUM(length_bp) AS total_spliced_bp
    FROM read_parquet('data/tp53_canonical_exons.parquet')
""").df()
print("\n>>> DUCKDB EXON ARCHITECTURE SUMMARY (data/tp53_canonical_exons.parquet):")
print(stats.to_string(index=False))
