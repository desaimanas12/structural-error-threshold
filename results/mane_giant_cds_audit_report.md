# Whole-Exome UTR-Stripped Audit of Human Giant Coding Exons (MANE Select v1.4)

**Script:** `scripts/audit_mane_giant_cds_exons.py`  
**Inputs:** `MANE.GRCh38.v1.4.ensembl_genomic.gff.gz` + `MANE.GRCh38.v1.4.ensembl_rna.fna.gz` (primary chromosomes `chr1..chr22`, `chrX`, `chrY`; `19,226 / 19,276` matched transcripts, `0` length mismatches) joined with `gnomAD v4.1` LOEUF (`data/grch38_exon_architecture_constraint.parquet`).  
**Outputs:** `data/mane_v14_giant_cds_audit.csv`, `data/mane_v14_high_identity_hits.csv`, `figures/fig_mane_cds_quantization_clean.pdf` & `.png`.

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

Scanned with exact prefix-sum 180-bp sliding-window lag autocorrelation ($\Delta \in [9, 300]$ step 1, $\Delta \ge 303$ step 3) at $I_{\text{MEPS}} = 70.0\%$:

| Structural Regime | Giant Exons (n) | Share (%) | n with LOEUF | Median LOEUF | LOEUF IQR (Q25–Q75) | Key Representative Loci |
| :--- | ---: | ---: | ---: | ---: | :---: | :--- |
| **Class A — Regime II** ($I_{\text{seq}}^{\max} < 70\%$, Aperiodic / Desynchronized) | 2,457 | **81.90%** | 2,204 | **0.7575** | 0.4720–1.1160 | **6/6 giant collagens** (*COL8A1* 65.0%, *COL8A2* 57.8%, *COL10A1* 57.2%, *COL27A1* 43.9%, *COL24A1* 40.0%, *COLEC12* 45.6%) |
| **Class B — Regime III** ($I_{\text{seq}}^{\max} \ge 70\%$, $L_{\text{unit}} > 180\text{ bp}$) | 28 | **0.93%** | 26 | **0.7650** | 0.5788–1.0175 | *EPPK1* ($L_u=960$, $\Lambda=5.33$), *FLG* ($972$, $5.40$), *UBC* ($228$, $1.27$), *AHNAK2* ($474$, $2.63$), *PLEC* ($729$, $4.05$), *MKI67* ($354$, $1.97$), *TTN* Ex326 ($3,246$, $18.03$) |
| **Class C — Regime IV Candidates** ($I_{\text{seq}}^{\max} \ge 70\%$, $L_{\text{unit}} \le 180\text{ bp}$) | 515 | **17.17%** | 462 | **1.1650** | 0.8692–1.4903 | **346 (67.2%)** $\text{C}_2\text{H}_2$ ZNF arrays; **14** secreted mucins/proteoglycans (*MUC4/5AC/5B/12/ACAN*); **9** post-mitotic epidermal barrier (*HRNR*, *FLG2*); **0 collagens** |

- **gnomAD v4.1 LOEUF Separation**:
  - Class A vs. Class C Mann–Whitney $U = 2.978 \times 10^5$, **$p = 7.901 \times 10^{-45}$**
  - Three-way Kruskal–Wallis across Classes A, B, C: **$H = 197.79$, $p = 1.121 \times 10^{-43}$**
