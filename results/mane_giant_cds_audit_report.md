# Whole-Exome UTR-Stripped Audit of Human Giant Coding Exons (MANE Select v1.4)

**Script:** `scripts/audit_mane_giant_cds_exons.py`  
**Inputs:** `MANE.GRCh38.v1.4.ensembl_genomic.gff.gz` + `MANE.GRCh38.v1.4.ensembl_rna.fna.gz` (primary chromosomes `chr1..chr22`, `chrX`, `chrY`; `19,226 / 19,276` matched transcripts, `0` length mismatches) joined with `gnomAD v4.1` (`gnomad.v4.1.constraint_metrics.tsv`: `loeuf` [`lof.oe_ci.upper`], `lof.oe`, `lof.exp`, `lof.pLI`, `mis.oe`, `mis.oe_ci.upper` [`MOEUF`], `syn.oe`, and `constraint_flags`).  
**Outputs:** `data/mane_v14_giant_cds_audit.csv` (`3,000 x 20`), `data/mane_v14_high_identity_hits.csv` (`543 x 20`), `figures/fig_mane_cds_quantization_clean.pdf` & `.png`.

---

## 1. UTR-Stripped Coding Exon Quantization (`n = 191,797` Coding Exons)

| Coding Exon Class (5'/3' UTRs Stripped) | n Exons | In 110–185 bp Band | Median (bp) | IQR (Q25–Q75 bp) |
| :--- | ---: | ---: | ---: | :---: |
| `Internal_CDS` | 155,487 | **43.34%** (67,392) | 123.0 | 89.0–164.0 |
| `First_5prime_CDS` | 17,084 | **21.24%** (3,628) | 108.0 | 58.0–202.0 |
| `Last_3prime_CDS` | 17,084 | **28.99%** (4,952) | 152.0 | 92.0–263.0 |
| `Single_Coding_Exon_MultiUTR` | 1,066 | **1.69%** (18) | 948.0 | 681.8–1,254.8 |
| `Single_Exon_Gene` | 1,076 | **1.67%** (18) | 939.0 | 555.0–1,146.0 |

---

## 2. Exhaustive Audit of All 3,000 Human Giant Coding Exons (`CDS > 1,000 bp`)

Scanned with exact `1-bp` stride prefix-sum `180-bp` sliding-window lag autocorrelation across all lags $\Delta \ge 9\text{ bp}$ ($\Delta \in [9, n - 180]$; `3,000 / 3,000` [`100.00%`] regime concordance with `3-bp` codon-frame scanning) at $I_{\text{MEPS}} = 70.0\%$:

| Structural Regime | Giant Exons (n) | Share (%) | n with LOEUF | Median LOEUF (IQR) | Median `lof.oe` (IQR) | Median `MOEUF` | Key Representative Loci |
| :--- | ---: | ---: | ---: | :---: | :---: | ---: | :--- |
| **Class A — Regime II** ($I_{\text{seq}}^{\max} < 70\%$, Aperiodic / Desynchronized) | 2,457 | **81.90%** | 2,204 | **0.7575** (0.4720–1.1160) | **0.5000** (0.2580–0.8165) | 0.9580 | **6/6 giant collagens** (*COL8A1* 65.0%, *COL8A2* 57.8%, *COL10A1* 57.2%, *COL27A1* 43.9%, *COL24A1* 41.1% [`41.11%`], *COLEC12* 45.6%) |
| **Class B — Regime III** ($I_{\text{seq}}^{\max} \ge 70\%$, $L_{\text{unit}} > 180\text{ bp}$) | 28 | **0.93%** | 26 | **0.7650** (0.5788–1.0175) | **0.6384** (0.4388–0.8023) | 0.9730 | *EPPK1* ($L_u=960$, $\Lambda=5.33$), *FLG* ($972$, $5.40$), *UBC* ($228$, $1.27$), *AHNAK2* ($474$, $2.63$), *PLEC* Ex 31 ($1,431$, $7.95$) & Ex 32 ($729$, $4.05$), *DSP* ($468$, $2.60$), *MKI67* ($354$, $1.97$), *TTN* Ex 326 ($3,246$, $18.03$) |
| **Class C — Regime IV Candidates** ($I_{\text{seq}}^{\max} \ge 70\%$, $L_{\text{unit}} \le 180\text{ bp}$) | 515 | **17.17%** | 462 | **1.1650** (0.8692–1.4903) | **0.7137** (0.5299–0.9206) | 0.9620 | **346 (67.2%)** canonical $\text{C}_2\text{H}_2$ ZNF arrays (+3 non-canonical ZNFs); **23** mucin/PTS brushes (*MUC4/5AC/5B/12/ACAN/PRG4*); **11** post-mitotic epidermal/hair barrier (*HRNR*, *FLG2*, *KRTAP*); **0 collagens**; **0/515** S-phase $M \ge 2$ multimers |

- **gnomAD v4.1 Loss-of-Function vs. Missense Constraint Separation**:
  - `LOEUF` (`lof.oe_ci.upper`): Class A vs. Class C Mann–Whitney $U = 2.978 \times 10^5$, **$p = 7.901 \times 10^{-45}$** (Cliff's $d = -0.415$; non-ZNF sensitivity $p = 9.75 \times 10^{-6}$); three-way Kruskal–Wallis across Classes A, B, C: **$H = 197.79$, $p = 1.121 \times 10^{-43}$**.
  - Point-estimate `lof.oe`: Class A (`0.5000`) vs. Class C (`0.7137`) Mann–Whitney **$p = 6.17 \times 10^{-28}$** (Cliff's $d = -0.323$; non-ZNF `0.5051` vs. `0.6525`, $p = 8.76 \times 10^{-4}$).
  - Symmetric missense constraint (`mis.oe` and `MOEUF` [`mis.oe_ci.upper`]): Invariant across Classes A–C (`mis.oe` Kruskal–Wallis $p = 0.230$; `MOEUF` medians `0.9580 / 0.9730 / 0.9620`, Class A vs. C Mann–Whitney $p = 0.246$, 3-way Kruskal–Wallis $p = 0.485$).
