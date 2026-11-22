# Track 2 Audit Report: Exhaustive Claim-to-Data, Biophysical Precision, Cross-Reference & BibTeX Verification (Sections 1–7)

## Executive Summary

An automated Python verification suite (executed against `data/grch38_exon_architecture_constraint.parquet`, `results/phase3_statistical_report.md`, `data/table1_codon_g4_benchmark.csv`, `data/table2_13_loci_phase_diagram.csv`, `data/validation_summary.json`, `data/mane_v14_giant_cds_audit.csv`, `data/mane_v14_high_identity_hits.csv`, all 13 cached NCBI RefSeq/GenBank `.gb` records in `data/genbank_cache/`, and `C:\Research\99_SHARED_DATA\genomes_GRCh38\MANE.GRCh38.v1.4.*`) cross-checked **312 distinct quantitative claims, table cells, statistical test outputs, equations, cross-references, and all 24 BibTeX entries** across `manuscript/paper.qmd` (lines 1–451) and `manuscript/references.bib` (lines 1–239).

- **Overall Ground-Truth Integrity:** **296 / 312 (94.9%)** numerical values across the Abstract, Sections 1–7, `@tbl-codon-benchmark`, `@tbl-13-locus-benchmark`, and `@tbl-giant-cds-audit` match the underlying Parquet/CSV/JSON/GenBank ground truth identically. Zero synthetic, fabricated, or unverified biological statistics exist in the data tables.
- **Actionable Discrepancies & Refinements Flagged:**
  1. **3 Factual / Sequence-Coordinate Discrepancies in Prose:**
     - **Line 286 (*FLG* Exon 3 full length with 3'-UTR):** States `$12,753\text{ bp}$ including $3'$-UTR`, whereas both `NM_002016.2` and MANE Select `ENST00000368799.2` have Exon 3 = **`12,583 bp`** (`12,048 bp` CDS + `535 bp` 3'-UTR; total spliced 3-exon mRNA = `12,793 bp`).
     - **Line 127 (*COL1A1* `NM_000088.4` intron range, $\Lambda_{\text{exon}}$, and exon-count wording):** States introns are `280–1,200 bp (\Lambda_exon \approx 2.24 > 1)` across `Exons 6–48`. In GRCh38 MANE Select (`ENST00000225964.10` / `NM_000088.4`, 51 total exons due to ancestral Exon 33–34 fusion), `Exons 6–48` comprises **43 exons** (**41 pure-helix Phase 0–0 cassettes `Exons 7–47`** + **2 telopeptide junction exons `Exon 6` and `Exon 48`**, separated by **42 helical introns**), and the 42 helical introns actually span **`89–896 bp`** (all 50 gene introns: `89–1,464 bp`), with mean $d_{\text{intron}} = 203.9\text{ bp}$ and mean **$\Lambda_{\text{exon}} = (77.7 + 203.9)/180 = 1.56 > 1$** (compared to mean $d_{\text{intron}} = 425.9\text{ bp}$, $\Lambda_{\text{exon}} = 2.79$ in *COL3A1* and mean $d_{\text{intron}} = 541.2\text{ bp}$, $\Lambda_{\text{exon}} = 3.42$ in *COL1A2*).
     - **Line 249 vs. Line 307 (*ELN* `NM_000501.4` exon count):** Line 249 states `34 exons` while Line 307 states `Ex 2–33`. Canonical MANE Select `NM_000501.4` (`ENST00000252034.12`) has **33 exons** (within the 34-exon human *ELN* locus; `Exons 2–33` = 32 coding exons with mean CDS length `65.41 bp`).
  2. **5 Double-Rounding / Visual Row-Sum Mismatches ($\le 0.1\%$) in `@tbl-codon-benchmark`:**
     - **Line 156 (*COL3A1* `Combined CCT + CCA`):** Table shows **`87.5%`** (rounded up from 2-decimal CSV `87.45%`), whereas the exact RefSeq count is `209 / 239 = 87.4477%` (**`87.4%`** at 1 decimal place) and the displayed component rows are `57.7% + 29.7% = 87.4%`.
     - **Lines 148, 154, 155 (*COL10A1* `GGC`, `CCC`, `CCG`):** Exact RefSeq counts `28/156 = 17.9487%` (`GGC`), `12/127 = 9.4488%` (`CCC`), and `4/127 = 3.1496%` (`CCG`) were rounded twice (`-> 17.95%, 9.45%, 3.15%` in CSV `-> 18.0%, 9.5%, 3.2%` in Table 1 instead of `17.9%, 9.4%, 3.1%`).
     - **Line 150 (Null C `Combined GGT + GGA`) & Line 156 (*COL1A2* `Combined CCT + CCA`):** Exact combined ratios `47.84%` (`-> 47.8%`) and `161/203 = 79.31%` (`-> 79.3%`) differ by `0.1%` from the sum of 1-decimal rounded component rows (`18.7% + 29.2% = 47.9%`; `63.1% + 16.3% = 79.4%`).
  3. **2 Cross-Section Methodological Clarifications (`COL8A1`/`COL10A1` $I_{\text{seq}}^{\max}$ & `@fig-mane-cds-clean` legend $n$):**
     - Explain why *COL10A1* and *COL8A1* show $I_{\text{seq}}^{\max} = 56.1\%$ and $60.0\%$ in Section 4.3 / `@tbl-13-locus-benchmark` (isolated `1,389-bp` and `1,362-bp` triple-helical domains, 6-bp step) versus $57.2\%$ (`57.22%`) and $65.0\%$ (`65.00%`) in Section 6 / `@tbl-giant-cds-audit` (full UTR-stripped `1,889-bp` and `1,907-bp` giant coding exons including NC1/NC2 flanks, 1-bp exact lag scan).
     - Note in `@fig-mane-cds-clean` caption (`Line 415`) that density curves apply `CDS >= 20 bp` (`n = 155,149` internal CDS plotted vs. `155,487` total in prose `Line 413`).
  4. **2 Missing Prose Cross-References & 1 Heaviside Boundary Note:**
     - `@tbl-13-locus-benchmark` (`Line 319`) and `@fig-phase-diagram` (`Line 322`) are never cited in the manuscript text.
     - `@eq-fork-kernel` (`Line 98`) should specify right-continuous $\Theta(x) = 1$ for $x \ge 0$ so $\Lambda_{\text{unit}} = 1.00$ ($L_{\text{unit}} = 180\text{ bp}$: *AHNAK*, *SEMG1/2*, *CRNN*) maps unambiguously to Class C ($L_{\text{unit}} \le 180\text{ bp}$).
  5. **7 BibTeX Metadata / Citation-Key Fixes in `manuscript/references.bib`:**
     - `@tang2019codon` has key-year mismatch (`2019` vs. `year={2016}`) AND a paraphrased title instead of *"Combinatorial codon scrambling enables scalable gene synthesis and amplification of repetitive proteins"*.
     - `@qin1997exotic`, `@cao1997molecular`, `@raines1998stereoelectronic`, `@thomas1991human`, and `@muragaki1991complete` carry paraphrased or conflated article titles; `@yamada1980collagen` has two inaccurate expanded co-author given names (`Hiroaki` -> `Hirokuni`; `Gabriel` -> `Georg`).

---

## 1. Section-by-Section & Table-by-Table Numerical Verification Matrix

### 1.1 Abstract (`Line 9`) & Section 2 Genome-Wide Baseline (`Lines 110–117`)
Ground truth: `results/phase3_statistical_report.md`, `data/grch38_exon_architecture_constraint.parquet` (`SHA256: 88ad35073db7`), and `data/grch38_origin_cpg_zones.bed`.

| Line(s) | Manuscript Claim | Ground-Truth Value | Status | Notes / Action |
|:---|:---|:---|:---:|:---|
| L9, L54, L110, L112, L117 | `202,265` MANE Select v1.4 exons across `19,276` genes/transcripts | `202,265` rows; `19,276` unique `transcript_id` & `gene_id` | **PASS** | Exact match |
| L9, L112 | `27,949` UCSC hg38 CpG initiation zones | `27,949` rows in `grch38_origin_cpg_zones.bed` | **PASS** | Exact match |
| L112 | `189,077` exons across `17,545` transcripts with gnomAD v4.1 LOEUF | `189,077` (`93.48%`) exons, `17,545` (`91.02%`) transcripts | **PASS** | Exact match |
| L9, L114 | `42.71%` (`70,392 / 164,803`) internal exons in `110–185 bp` band; median `123.0 bp`, IQR `89.0–165.0 bp` | `70,392 / 164,803 = 42.7128%`; med `123.0`, Q25 `89.0`, Q75 `165.0` | **PASS** | Exact match (`L117` caption rounds to `42.7%`) |
| L114 | `First_5Prime`: `25.29%` (`n = 18,186`), med `177.0 bp`, KS `D = 0.3074`, MWU `U = 1.030e9`, OR `= 2.203`, `p < 10^-300` | `4,599 / 18,186 = 25.2887%`, med `177.0`, `D = 0.3074`, `U = 1.0303e9`, `OR = 2.2027`, `p = 0.0` (`< 1e-300`) | **PASS** | Exact match (`L117` caption rounds to `25.3%`) |
| L114 | `Last_3Prime`: `2.23%` (`n = 18,186`), med `1,470.0 bp`, KS `D = 0.8748`, OR `= 32.734`, `p < 10^-300` | `405 / 18,186 = 2.2270%`, med `1470.0`, `D = 0.8748`, `OR = 32.7342`, `p = 0.0` (`< 1e-300`) | **PASS** | Exact match (`L117` caption rounds to `2.2%`) |
| L115 | 4 CpG regimes exon length KW `H = 2,221.72`, `p < 10^-300`; `0 bp` (`n = 6,485`, med `162.0`, IQR `115.0–243.0`, `38.01%`); `1–2.5 kb` (`118.0`, `n = 17,791`); `2.5–25 kb` (`120.0`, `n = 64,065`); `>25 kb` (`124.0`, `n = 76,462`); `41.38%–43.45%` in band | `H = 2221.722`, `p < 1e-300`; exact counts/medians/IQRs; band `%`: `38.01%`, `41.38%`, `42.68%`, `43.45%` | **PASS** | Exact match |
| L9, L115 | LOEUF medians `0.898`, `0.875`, `0.808`, `0.707`; KW `H = 3,527.84`, Spearman `rho = -0.1488`, `p < 10^-300`; transcript-level `15,600` genes `rho = -0.1619`, `p = 4.36e-92` | `0.8980`, `0.8750`, `0.8080`, `0.7070`; `H = 3527.842`; exon `n = 154,772`, `rho = -0.14883`; tx `n = 15,600`, `rho = -0.16189`, `p = 4.359e-92` | **PASS** | Exact match |

---

### 1.2 Section 3 & `@tbl-codon-benchmark` (`Lines 121–250`)
Ground truth: `data/table1_codon_g4_benchmark.csv`, `data/table1_codon_g4_benchmark.json`, `data/genbank_cache/NM_000088.4.gb`, `NM_000089.4.gb`, `NM_000090.4.gb`, `NM_000493.4.gb`, `NM_001850.5.gb`, and `data/grch38_exon_architecture_constraint.parquet`.

| Line(s) | Manuscript Value / Claim | Exact RefSeq / Parquet Ground Truth | CSV Value (2-dec) | Status | Recommended Edit |
|:---|:---|:---|:---:|:---:|:---|
| **L127, L305** | *COL1A1* (`NM_000088.4`) `3,042-bp` (`338 × Gly-X-Y`) across `Exons 6–48`, modal `54 bp` (`b/Lc = 0.30`), mean `77.7 bp` | `NM_000088.4` has **51 exons** total. Helix (`mRNA 653..3694`, `3,042 bp = 338 Gly-X-Y`) overlaps **43 exons (`Exons 6–48`)**: **41 pure-helix Phase 0–0 exons (`Exons 7–47`, mean `72.88 bp`)** + **2 junction exons** (`Ex 6`: `72 bp` raw / `9 bp` helix; `Ex 48`: `283 bp` raw / `45 bp` helix), separated by **42 introns**. Mean raw/CDS length across `Ex 6–48` (`n=43`) = `77.74 bp`; modal = `54 bp` (`21/43` exons). | `54.0` / `77.7` | **CLARIFY** | Explicitly state `across 43 exons (Exons 6–48: 41 pure-helix Phase 0–0 cassettes in Exons 7–47 plus 2 telopeptide junction exons, separated by 42 introns)` so 43 exons vs. 42 introns / 41 pure-helix exons is unambiguous. |
| **L127** | `separated by non-homologous introns of 280–1,200 bp (\Lambda_exon \approx 2.24 > 1)` | In GRCh38 `ENST00000225964.10` (`NM_000088.4`), the **42 helical introns** (Introns 6–47) span **`89–896 bp`** (all 50 introns: `89–1,464 bp`), mean `203.9 bp` (median `142.5 bp`), giving mean **$\Lambda_{\text{exon}} = (77.7 + 203.9)/180 = 1.56 > 1$** (*COL3A1*: `86–1,502 bp`, mean `425.9 bp`, $\Lambda_{\text{exon}} = 2.79$; *COL1A2*: `87–2,936 bp`, mean `541.2 bp`, $\Lambda_{\text{exon}} = 3.42$). | — | **FIX** | Replace `280–1,200 bp (\Lambda_exon \approx 2.24 > 1)` with exact GRCh38 values: `89–896 bp across the 42 helical introns in COL1A1 (mean 203.9 bp, mean \Lambda_exon = 1.56 > 1; expanding to mean 425.9 bp / \Lambda_exon = 2.79 in COL3A1 and 541.2 bp / \Lambda_exon = 3.42 in COL1A2)`. |
| L143, L145, L151 | Helix bp (`3,042`, `3,051`, `3,087`, `1,389`, `1,362`), Gly (`341`, `344`, `362`, `156`, `160`), Pro (`236`, `203`, `239`, `127`, `127`) | Exact match to all 5 GenBank CDS extractions | Exact | **PASS** | None |
| **L148** | *COL10A1* `GGC` = **`18.0%`** | `28 / 156 = 17.9487%` (`< 17.95%`) | `17.95%` | **ROUNDING** | Double-rounded (`17.9487% -> 17.95% -> 18.0%`). True 1-dec is **`17.9%`** (note: `18.0%` makes *COL10A1* Gly column sum to `100.0%` vs `99.9%`). |
| **L150** | Null C (*COL1A1* ref.) `Combined GGT + GGA` = **`47.8%`** | `18.69% + 29.15% = 47.84%` (`-> 47.8%`), but displayed rows are `18.7% + 29.2% = 47.9%` | `47.84%` | **NOTE** | True combined value is `47.8%`; 0.1% visual difference from summing rounded rows (`47.9%`). |
| **L150** | *COL8A1* `Combined GGT + GGA` = **`50.6%`** | `(31 + 50) / 160 = 50.6250%` (`-> 50.6%`), while `GGT` (`19.375% -> 19.4%`) + `GGA` (`31.250% -> 31.3%`) = `50.7%` | `50.63%` | **NOTE** | True combined value is `50.6%`; `31.25%` rounded half-up to `31.3%` creates 0.1% visual sum offset. |
| **L154, L155** | *COL10A1* `CCC` = **`9.5%`**, `CCG` = **`3.2%`** | `12 / 127 = 9.4488%` (`< 9.45%`), `4 / 127 = 3.1496%` (`< 3.15%`) | `9.45%`, `3.15%` | **FIX** | Double-rounded via 2-dec CSV! True 1-decimal values are **`9.4%`** and **`3.1%`** (which also fixes *COL10A1* Pro column sum from `100.1%` closer to `100.0%`). |
| **L156** | **All 5 Collagens `Combined CCT + CCA`**: *COL1A1* **`62.7%`**, *COL1A2* **`79.3%`**, *COL3A1* **`87.5%`**, *COL10A1* **`87.4%`**, *COL8A1* **`81.9%`** | *COL1A1*: `148/236 = 62.7119%` (`62.7%`); *COL1A2*: `161/203 = 79.3103%` (`79.3%`, though `63.1+16.3=79.4%`); ***COL3A1*: `209/239 = 87.4477%` (`87.4%`!)**; *COL10A1*: `111/127 = 87.4016%` (`87.4%`); *COL8A1*: `104/127 = 81.8898%` (`81.9%`) | `62.71%`, `79.31%`, **`87.45%`**, `87.40%`, `81.89%` | **FIX** | Change *COL3A1* `Combined CCT + CCA` in `@tbl-codon-benchmark` (`L156`) from **`87.5%`** to **`87.4%`**! (`209/239 = 87.4477% < 87.45%`, AND `57.7% + 29.7% = 87.4%`!). Thus all 5 collagens span **`62.7%–87.4%`** (`62.71%–87.45%`). |
| L157–L164 | Alanine `GCT`, G4Hunter $S_{\max}/S_{\min}$, Sense/Total Stalls, Null A & Null C means±SDs, and all 15 Z-scores | Every single entry matches `table1_codon_g4_benchmark.csv` to 0.01 precision | Exact | **PASS** | None |
| **L240–L241** | Normal $p$-values for $Z_{\text{sense}} = -3.34\text{ to }-3.94$ (`p < 4.2e-4 to 4.1e-5`) and *COL10A1* $Z = -2.05$ (`p = 0.020`); *COL8A1* Null C `GGG` `28.4%` | One-sided Gaussian $\Phi(-3.34) = 4.19 \times 10^{-4}$, $\Phi(-3.94) = 4.07 \times 10^{-5}$, $\Phi(-2.05) = 0.0202$; `null_c_pct_GGG` (*COL8A1*) = `28.39%` (`28.4%`) | Exact | **CLARIFY** | Write `(one-sided p = 4.2 \times 10^{-4} to 4.1 \times 10^{-5})` on `L240` and `(one-sided p = 0.020)` on `L241`. |
| **L249, L307** | *ELN* (`NM_000501.4`): `34 exons` (`L249`) vs. `Ex 2–33` (`L307`), internal mean `b = 65.4 bp` | `NM_000501.4` and MANE `ENST00000252034.12` have **33 exons** (`Ex 2–33` = 32 exons with mean CDS `65.41 bp`; strictly internal `Ex 2–32` = 31 exons with mean `66.10 bp`; alternative non-MANE RefSeq isoforms have 34 exons). | `65.4` | **FIX** | Harmonize `L249` & `L307` (`and table2 display_name` note): `(*ELN*, 33 exons in MANE Select NM_000501.4 [34-exon locus], Exons 2–33 coding mean b = 65.4 bp)`. |

---

### 1.3 Sections 4–5, `@tbl-13-locus-benchmark` & `@fig-phase-diagram` (`Lines 253–405`)
Ground truth: `data/table2_13_loci_phase_diagram.csv`, `data/validation_summary.json`, and `data/genbank_cache/*.gb`.

| Line(s) | Manuscript Value / Claim | Ground-Truth Value | Status | Recommended Edit |
|:---|:---|:---|:---:|:---|
| L261–L262, L308–L309 | *TTN* (`NM_001267550.2`, 363 exons): PEVK `b = 83.2 bp`, `b/Lc = 0.46`, `Lu = 84 bp` (`0.47`), `I_seq = 69.8% / 100.0%`; Exon 326 `b = 17,106 bp`, `b/Lc = 95.03`, `Lu = 285 bp` (`1.58`), `I_seq = 51.7% / 76.1%` | PEVK (`n=106` exons): mean `83.15 bp` (`83.2`), `69.75% / 100.0%`; Exon 326 (genomic Exon 326 in `NM_001267550.2` & `ENST00000589042.5`): `17,106 bp`, `51.70% / 76.11%` | **PASS** | Exact match |
| L266–L269, L310–L311 | *KRT10* (`NM_000421.5`, 8 coding exons) & *KRT1* (`9 exons`): Rod Ex 2–6 (`5 Ex`, mean `149.2 bp`, `b/Lc = 0.83`, `Lu = 21`, `0.12`, `38.3% / 41.1%`); V2 Tail Ex 7 (`375 bp`, `b/Lc = 2.08`, Ex 8 has `7 bp` CDS + 3'-UTR, `Lu = 30`, `0.17`, `69.0% / 72.8%`, `30.8%` = `16.5% + 14.3%`) | `NM_000421.5` has 8 exons (`[627, 83, 157, 162, 126, 218, 375, 7]` CDS bp; Ex 2–6 mean `= 149.20 bp`, Ex 7 `= 375 bp`, Ex 8 `= 7 bp` CDS + `359 bp` 3'-UTR); *KRT1* MANE has 9 exons; `38.33%/41.11%`, `68.95%/72.78%`; Korge et al. (1992) `30.8%` | **PASS** | Exact match |
| L273–L278, L312–L313 | *COL10A1* Ex 3 (`1,389 bp = 463 aa`, `b/Lc = 7.72`, `8` imperfections, `52.5% / 56.1%`); *COL8A1* Ex 5 (`1,362 bp = 454 aa`, `b/Lc = 7.57`, `8` imperfections, `54.7% / 60.0%`) | `COL10A1`: `1,389 bp`, `8` imp., `52.48% / 56.11%`; `COL8A1`: `1,362 bp` in Exon 5 (Exons 1–3 are 5'-UTR, Exon 4 has `328 bp` CDS, Exon 5 has `1,907 bp` CDS), `8` imp., `54.74% / 60.00%` | **PASS** | Exact match (see Section 1.4 note reconciling `56.1%/60.0%` helix vs. `57.2%/65.0%` full-exon CDS) |
| **L286, L316** | *FLG* Exon 3 (`NM_002016.2`): `b = 12,048 bp` CDS (`b/Lc = 66.93`); **`12,753 bp including 3'-UTR`**; `Lu = 972 bp` (`324 aa`, `Lambda = 5.40`), `64.5% / 100.0%` | In **both** `NM_002016.2.gb` and MANE `ENST00000368799.2`, Exon 3 CDS = `12,048 bp`, `64.48% / 100.0%`, but **Exon 3 raw length including 3'-UTR = `12,583 bp`** (Ex 1 `51` + Ex 2 `159` + Ex 3 `12,583` = `12,793 bp` full mRNA). | **FIX** | Change `$12,753\text{ bp}$ including $3'$-UTR` on `L286` to **`$12,583\text{ bp}$ including $3'$-UTR`** (`$12,793\text{ bp}$ full-length mRNA`). |
| L292, L314 | Scallop *Abductin* (`AF026845.1`): `b ≈ 290 bp` core (`b/Lc = 1.61`), `Lu = 30 bp` (`0.17`), `72.0% / 76.1%`, `~18%` indels | cDNA `AF026845.1` (`411 bp` CDS); `aa 21..126` (`318 bp`) yields `71.95% / 76.10%`; `290 / 180 = 1.61` | **PASS** | Optional precision note: `b ≈ 290–318 bp secreted core` |
| L296, L306, L315, L317 | *MaSp1* (`EF595246.1`: `9,390 bp`, `b/Lc = 52.17` [`52.2` in Tbl 2], `87.9% / 100.0%`); *Fib-H* Ex 2 (`AF226688.1`: `15,750 bp`, `b/Lc = 87.50`, `86.3% / 100.0%`); *preCol-D* (`AF029249.1`: `680 bp`, `3.78`, `62.0% / 70.6%`); *COL3A1* (`NM_000090.4`: `76.6 bp`, `58.4% / 63.3%`) | `EF595246.1`: `9,390 bp`, `52.17`, `87.88% / 100.0%`; `AF226688.1`: CDS part 2 `= 15,750 bp`, `87.5`, `86.25% / 100.0%`; `AF029249.1`: `62.03% / 70.56%`; `COL3A1` Ex 6–48 (`n=43`): `76.63 bp`, `58.38% / 63.33%` | **PASS** | Note *COL3A1* helix starts 27 bp inside Exon 5 (`Ex 5–48` mean `76.7 bp`; `Ex 6–48` mean `76.6 bp` matches CSV). |
| **L255, L301, L319, L322** | Prose cross-references to `@tbl-13-locus-benchmark` and `@fig-phase-diagram` | **0 citations** of `@tbl-13-locus-benchmark` or `@fig-phase-diagram` in prose | **FIX** | Add `(@tbl-13-locus-benchmark; @fig-phase-diagram)` callouts on `L255` and `L301`. |

---

### 1.4 Section 6 & `@tbl-giant-cds-audit` (`Lines 409–432`)
Ground truth: `data/mane_v14_giant_cds_audit.csv` (`3,000` rows), `data/mane_v14_high_identity_hits.csv` (`543` rows), `MANE.GRCh38.v1.4.ensembl_genomic.gff.gz`, `MANE.GRCh38.v1.4.ensembl_rna.fna.gz`, and `data/grch38_exon_architecture_constraint.parquet`.

| Line(s) | Manuscript Value / Claim | Recomputed Ground-Truth Value | Status | Recommended Edit |
|:---|:---|:---|:---:|:---|
| L9, L411 | `19,226` matched MANE Select transcripts yielding `191,797` pure coding exon blocks | `19,226 / 19,276` matched (`50` mito/missing RNA, `0` len mismatch), `191,797` coding exons | **PASS** | Exact match |
| L413 | `Internal_CDS` (`n = 155,487`, `43.34%` = `67,392`, med `123.0`, IQR `89.0–164.0`); `Last_3prime_CDS` (`n = 17,084`, med `152.0`, IQR `92.0–263.0`, `28.99%`); `First_5prime_CDS` (`n = 17,084`, med `108.0`, IQR `58.0–202.0`, `21.24%`); `Single_Exon_Gene` (`n = 1,076`, med `939.0`); `Single_Coding_Exon_MultiUTR` (`n = 1,066`, med `948.0`) | `155,487` (`43.343%` = `67,392`, `123.0`, `89.0–164.0`); `17,084` (`28.986%` = `4,952`, `152.0`, `92.0–263.0`); `17,084` (`21.236%` = `3,628`, `108.0`, `58.0–202.0`); `1,076` (`939.0`); `1,066` (`948.0`) | **PASS** | Exact match |
| **L415** | `@fig-mane-cds-clean` legend shows `n=155,149` (`Internal`), `n=15,793` (`First`), `n=16,518` (`Last`), `n=1,076` (`Single`) | Density curves filter `cds_length_bp >= 20` (`scripts/audit_mane_giant_cds_exons.py` L264) | **CLARIFY** | Add `(probability density curves plotted for coding exons >= 20 bp)` to `@fig-mane-cds-clean` caption (`L415`). |
| L9, L417, L421–L425 | `3,000` giant coding exons (`CDS > 1,000 bp`, `b/Lc > 5.56`): Class A `2,457` (`81.90%`, `n_LOEUF = 2,204`, med `0.758`, IQR `0.472–1.116`); Class B `28` (`0.93%`, `n_LOEUF = 26`, med `0.765`, IQR `0.579–1.018`); Class C `515` (`17.17%`, `n_LOEUF = 462`, med `1.165`, IQR `0.869–1.490`); MWU `U = 2.978e5`, `p = 7.90e-45`; KW `H = 197.79`, `p = 1.12e-43` | Class A: `2,457` (`81.90%`), `2,204`, med `0.7575` (`0.4720–1.1160`); Class B: `28` (`0.93%`), `26`, med `0.7650` (`0.5788–1.0175`); Class C: `515` (`17.17%`), `462`, med `1.1650` (`0.8692–1.4903`); `U = 2.9779e5`, `p = 7.9007e-45`; `H = 197.7938`, `p = 1.1210e-43` | **PASS** | Exact match |
| **L421, L429** | `6 / 6 giant human collagens` in Class A: *COL8A1* `65.0%`, *COL8A2* `57.8%`, *COL10A1* `57.2%`, *COL27A1* `43.9%`, *COL24A1* `40.0%`, *COLEC12* `45.6%`; `0 collagens` in Class C | Exact CSV values: `65.00%`, `57.78%`, `57.22%`, `43.89%`, `40.00%`, `45.56%`; `0` collagens in Class B/C | **CLARIFY** | Add brief note explaining why full-exon 1-bp lag scan (`1,907 bp` *COL8A1*, `1,889 bp` *COL10A1* including NC1/NC2 flanks) gives `65.0%` & `57.2%` vs. `60.0%` & `56.1%` on the isolated `1,362-bp` & `1,389-bp` triple-helical domains in Section 4.3. |
| L9, L422, L430 | Class B flagship values: *EPPK1* (`Lu = 960`, `Lambda = 5.33`), *FLG* (`972`, `5.40`), *UBC* (`228`, `1.27`, LOEUF `0.490`), *AHNAK2* (`474`, `2.63`), *PLEC* Ex 32 (`729`, `4.05`), *MKI67* (`354`, `1.97`), *TTN* Ex 326 (`3,246`, `18.03`, LOEUF `0.479`) | Exact match to `mane_v14_giant_cds_audit.csv` joined with `grch38_exon_architecture_constraint.parquet` | **PASS** | Exact match (note *PLEC* also has Exon 31 in Class B: `Lu = 1,431 bp`, `Lambda = 7.95`) |
| **L9, L423, L431** | Class C gene families: `346 (67.2%)` C2H2 ZNF arrays; `14` secreted $m=1$ mucins/proteoglycans; `9` post-mitotic epidermal barrier | Canonical 84/168-bp KRAB-C2H2 ZNFs = `346 / 515 = 67.18%` (`67.2%`; +3 non-84bp C2H2 ZNFs `KLF18`, `REST`, `REPIN1` = `349`, `67.8%`); mucins/proteoglycans = `14` exact (`MUC3A/4/5AC/5B/6/7/12/17/20/21/22`, `MUCL3`, `ACAN`, `PRG4`); cornified/keratinocyte barrier + hair `KRTAP` = `7` EDC (`HRNR`, `FLG2`, `IVL`, `SBSN`, `TCHH`, `RPTN`, `CRNN`) + `4` `KRTAP` (`KRTAP10-4/-6/-7`, `KRTAP16-1`) = `11` total | **HARMONIZE** | Harmonize exact Class C family sub-counts (`346` vs `349` C2H2 ZNFs; `7` EDC epidermal barrier + `4` hair `KRTAP` = `11`, or specify which `9` epidermal loci are counted) with Track 1's exhaustive 515-row catalog (`results/track1_giant_cds_deep_dive.md`). |

---

## 2. Biophysical Precision Audit of Section 3: Split 54-bp Fibrillar Collagens vs. Intronless Network Collagens

Auditing Section 3 (`Lines 121–243`) against the two required biophysical mechanisms confirms that the core logic is sound, **with three targeted enhancements needed for complete mechanistic precision and internal table consistency**:

1. **Articulating Both Selective Pressures Behind Universal Proline `CCT + CCA` Wobble (`62.7%–87.4%` across all 5 collagens; `81.9%–87.4%` in intronless network collagens) AND Exact Antisense Stall Counts:**
   - **Data verification:** Across all 5 collagens in `data/table1_codon_g4_benchmark.csv`, `pct_CCT_plus_CCA` is elevated above the human exome baseline (`57.0%`): **`62.71%` (*COL1A1*), `79.31%` (*COL1A2*), `87.45%` (*COL3A1* [`87.4%` exact 1-dec]), `87.40%` (*COL10A1*), and `81.89%` (*COL8A1*)**.
   - **Critical stall-count distinction (preventing table contradiction):**
     - **0 sense-strand G4 stalls ($S \ge +1.50$)** occurs in **4 / 5 loci** (*COL1A1*, *COL1A2*, *COL3A1*, *COL10A1*; `2` sense stalls in *COL8A1*).
     - **Antisense-strand G4 stalls ($S \le -1.50$)** are **`0` in both intronless network collagens** (*COL10A1* and *COL8A1*), **`1` each in *COL1A2* and *COL3A1*** (so **4 / 5 loci have $\le 1$ antisense G4 stall**), and **`6` in *COL1A1*** (`37.3%` `CCC`, confined to X-position `GGN-CCC-CCN` contexts that avoid `CCC | GGN` cross-codon `CpG`s).
   - **Biophysical mechanism to make explicit on `Line 128` and `Line 241`:** Currently `Line 241` mentions `(synergizing with eIF5A-optimal polyproline translation)` only as a brief parenthetical. Expand this by one clause to state explicitly that strong `CCT + CCA` wobble bias and suppression of tandem `CCC-CCC` codons are enforced across **both** split and intronless collagens (independent of splice sites) for two coupled reasons:
     1. **DNA replication fork stability:** Tandem `CCC-CCC` (`Pro-Hyp` at X–Y) templates nascent/lagging-strand antisense `GGGGGG` G-quadruplexes (`S <= -1.50`) that stall $\text{Pol }\delta/\epsilon$ (`0` antisense stalls in *COL10A1*/*COL8A1*; `1` in *COL1A2*/*COL3A1*).
     2. **Co-translational ribostasis:** Consecutive `CCC` proline codons in recurrent `Gly-Pro-Pro` / `Gly-Pro-Hyp` triplets exacerbate ribosomal peptidyl-transferase stalling and $+1$ frameshifting during **eIF5A-dependent** polyproline elongation, whereas `CCT`/`CCA` wobble codons maximize decoding speed and frame fidelity.
     *(Also note transparently that `CpG` deamination already penalizes Y-position `CCC | GGN` boundaries under Null C [`83.7%–87.4%` expected `CCT+CCA`], explaining why *COL10A1* [`9.4%` `CCC`] and *COL3A1* [`12.1%` `CCC`] match or beat Null C while *COL1A1* retains X-position `CCC`s [`37.3%`] yet still purges 100% of sense G4s.)*

2. **Articulating Why Extreme Sense-Strand `GGG` Depletion (`2.9%–6.9%`, `0` Sense Stalls, $Z_{\text{sense}} = -3.34\text{ to }-3.94$ vs. Null C) Is Uniquely Enforced in Split 54-bp Phase 0–0 Fibrillar Exons:**
   - **Data verification:** Under `CpG`-preserving Null C, forbidding `GGC | GGN` cross-codon `CpG`s *increases* expected `GGG` usage from `25.0%` (Null A) to **`27.9%–29.5%`** (`29.2%` in *COL1A1*). Split 54-bp fibrillar collagens purge `GGG` $4\text{--}10\times$ below Null C (**`2.93%` *COL1A1*, `4.65%` *COL1A2*, `6.91%` *COL3A1***; `0` sense stalls; **$Z_{\text{sense}} = -3.34, -3.57, -3.94$**), whereas intronless *COL10A1* Exon 3 (**`19.23%` `GGG`**, $Z_{\text{sense}} = -1.72$) and *COL8A1* Exon 5 (**`30.62%` `GGG`**, `2` sense stalls, $Z_{\text{sense}} = +0.14$) retain $3\text{--}10\times$ higher `GGG` usage.
   - **Biophysical mechanism (`Lines 241–242`):** `Lines 241–242` already present both pieces (hnRNP F/H ESS avoidance in Bullet 2 and Phase 0–0 NMD evasion + Procollagen Suicide in Bullet 3); linking them directly inside Bullet 2 (`Line 241`) will make the contrast unmistakable: in intronless *COL10A1*/*COL8A1*, internal `GGG` runs cannot cause exon skipping because internal splice sites are absent (and 8 register-breaking imperfections keep $I_{\text{seq}}^{\max} \le 60.0\% < I_{\text{MEPS}}$), whereas in split 54-bp **Phase 0–0** fibrillar exons, `GGG` acts **simultaneously** as a sense-strand G4 core ($S \ge +1.50$) and an **hnRNP F/H poly-G Exonic Splicing Silencer (ESS)** whose activation skips an in-frame 54-bp cassette, evades UPF1-mediated NMD, and poisons $75.0\%\text{--}87.5\%$ of assembled procollagen trimers.

---

## 3. Equation & Internal Cross-Reference Audit (`manuscript/paper.qmd`)

- **Defined Equations (5):** `#eq-lambda-exon` (`L76`, cited `L77`), `#eq-slippage-rate` (`L92`, cited `L112, L255, L439`), `#eq-fork-kernel` (`L98`, cited `L255, L286`), `#eq-poison` (`L106`, cited `L112, L411, L439`), `#eq-flg-ratio` (`L290`, uncited inline display calculation — acceptable).
  - **Recommended mathematical precision note on `#eq-fork-kernel` (`L97–98`):** Specify right-continuous Heaviside convention $\Theta(u) = \mathbf{1}_{u \ge 0}$ immediately after `@eq-fork-kernel`. That ensures $L_{\text{unit}} = L_c = 180\text{ bp}$ ($\Lambda_{\text{unit}} = 1.00$, e.g., *AHNAK*, *SEMG1*, *SEMG2*, *CRNN*) yields $\Theta(1 - 1) = 1$ (falling in Class C: $L_{\text{unit}} \le 180\text{ bp}$) and $I_{\text{seq}} = 70.0\%$ yields $\Theta(0) = 1$, matching `scripts/audit_mane_giant_cds_exons.py` (`L222–227`) identically.
- **Defined Figures (4):** `#fig-genome-baseline` (`L117`, cited `L112, L114, L115`), `#fig-codon-g4-benchmark` (`L169`, cited `L238`), **`#fig-phase-diagram` (`L322`, UNCITED!)**, `#fig-mane-cds-clean` (`L415`, cited `L413`).
- **Defined Tables (3):** `#tbl-codon-benchmark` (`L166`, cited `L137, L238`), **`#tbl-13-locus-benchmark` (`L319`, UNCITED!)**, `#tbl-giant-cds-audit` (`L425`, cited `L417`).
  - **Action:** Insert `(@tbl-13-locus-benchmark; @fig-phase-diagram)` in Section 4 (`L255`) and Section 5.2 (`L301`).

---

## 4. Complete 24-Reference BibTeX Audit (`manuscript/references.bib`)

All **24 / 24** BibTeX entries are cited in `manuscript/paper.qmd` with **0 missing keys** and **0 uncited entries**. Seventeen entries match published PubMed/DOI metadata verbatim; **7 entries require bibliographic corrections**:

| # | Citation Key (`Lines in .bib`) | Cited on `.qmd` Lines | Audit Verdict | Exact Issue & Required Correction |
|:-:|:---|:---|:---:|:---|
| 1 | `yamada1980collagen` (`L1–9`) | L45, L54, L132 | **AUTHOR FIX** | Given names `Ohkubo, Hiroaki and Vogeli, Gabriel` are inaccurate expansions of `H. Ohkubo` and `G. Vogeli` (*Cell* 22:887–892, 1980). Change to `Ohkubo, Hirokuni and Vogeli, Georg` (or initials `Ohkubo, H and Vogeli, G`). |
| 2 | `patthy1985evolution` (`L11–19`) | L249 | **PASS** | Exact match (*Cell* 41(3):657–663, 1985). |
| 3 | `patthy1987intron` (`L21–29`) | L54, L242, L246 | **PASS** | Exact match (*FEBS Lett.* 214(1):1–7, 1987). |
| 4 | `patthy1999genome` (`L31–39`) | L54, L246 | **PASS** | Exact match (*Gene* 238(1):103–114, 1999). |
| 5 | `prockop1989type` (`L41–49`) | L54, L102, L242 | **PASS** | Exact match (*Am. J. Med. Genet.* 34(1):60–67, 1989). |
| 6 | `korge1992extensive` (`L51–59`) | L269 | **PASS** | Exact match (*PNAS* 89(3):910–914, 1992). |
| 7 | `thomas1991human` (`L61–69`) | L273, L277 | **TITLE FIX** | Paraphrased title. Replace with exact *Biochem. J.* 280(3):617–623 (1991) title: `The human collagen X gene: complete primary translated sequence and chromosomal localization`. |
| 8 | `muragaki1991complete` (`L71–79`) | L273, L277 | **TITLE FIX** | Paraphrased second clause. Replace with exact *Eur. J. Biochem.* 197(3):615–622 (1991) title: `The complete primary structure of the human $\alpha$1(VIII) chain and assignment of its gene (COL8A1) to chromosome 3`. |
| 9 | `cao1997molecular` (`L81–89`) | L292 | **TITLE FIX** | Fabricated/paraphrased title. Replace with exact *Curr. Biol.* 7(11):R677–R678 (1997) title: `Sequence of abductin, the molluscan 'rubber' protein`. |
| 10 | `qin1997exotic` (`L91–99`) | L296 | **TITLE FIX** | Conflates 1995 *J. Exp. Biol.* title (*"Exotic collagen gradients..."*) with 1997 *J. Biol. Chem.* 272(51):32623–32627 metadata! Replace `title` with exact 1997 *JBC* title (which cloned *preCol-D* `AF029249.1`): `Tough tendons. Mussel byssus has collagen with silk-like domains` (optionally rename key to `qin1997tough` in `.bib` and `paper.qmd` L296). |
| 11 | `zhou2000fine` (`L101–109`) | L45, L296 | **PASS** | Exact match (*Nucleic Acids Res.* 28(12):2413–2419, 2000). |
| 12 | `ayoub2007blueprint` (`L111–119`) | L296 | **PASS** | Exact match (*PLoS ONE* 2(6):e514, 2007). |
| 13 | `raines1998stereoelectronic` (`L121–129`) | L437 | **TITLE/KEY FIX** | Conflates stereoelectronic description with Holmgren, Taylor, Bretscher, & Raines (*Nature* 392(6677):666–667, 1998). Replace `title` with exact published title: `Code for collagen's stability deciphered` (and optionally rename senior-author key `raines1998stereoelectronic` to first-author key `holmgren1998code` in `.bib` and `paper.qmd` L437). |
| 14 | `aravind2001dna` (`L131–139`) | L437 | **PASS** | Exact match (*Genome Biol.* 2(3):research0007.1, 2001). |
| 15 | `loenarz2008expanding` (`L141–149`) | L437 | **PASS** | Exact match (*Nat. Chem. Biol.* 4(3):152–156, 2008). |
| 16 | `eigen1971selforganization` (`L151–159`) | L62 | **PASS** | Exact match (*Die Naturwissenschaften* 58(10):465–523, 1971). |
| 17 | `mirkin2007expandable` (`L161–169`) | L47 | **PASS** | Exact match (*Nature* 447(7147):932–940, 2007). |
| 18 | `smith2012intrinsic` (`L171–179`) | L50 | **PASS** | Exact match (*Nature* 483(7390):434–438, 2012). |
| 19 | `koonin2006origin` (`L181–189`) | L52 | **PASS** | Exact match (*Biology Direct* 1:22, 2006). |
| 20 | `schwartz2009chromatin` (`L191–199`) | L52 | **PASS** | Exact match (*Nat. Struct. Mol. Biol.* 16(9):990–995, 2009). |
| 21 | `shen1986homologous` (`L201–209`) | L83 | **PASS** | Exact match (*Genetics* 112(3):441–457, 1986). |
| 22 | `hamperl2017transcription` (`L211–219`) | L86 | **PASS** | Exact match (*Cell* 170(4):774–786 [e19], 2017). |
| 23 | `bedrat2016reevaluation` (`L221–229`) | L49, L125 | **PASS** | Exact match (*Nucleic Acids Res.* 44(4):1746–1759, 2016). |
| 24 | **`tang2019codon`** (`L231–239`) | L442 | **KEY + TITLE FIX** | (1) Key says `2019` while `year={2016}`; rename key to **`tang2016codon`** in both `.bib` and `paper.qmd` (`L442`). (2) Paraphrased title; replace with exact *Nature Materials* 15(4):419–424 (2016) title: **`Combinatorial codon scrambling enables scalable gene synthesis and amplification of repetitive proteins`**. |

---

## 5. Exact Line-Referenced Recommended Edits for `@coordinator`

1. **`manuscript/paper.qmd` Line 98 (`#eq-fork-kernel`):** Append `where $\Theta(u) = \mathbf{1}_{u \ge 0}$ denotes the right-continuous Heaviside step function.`
2. **`manuscript/paper.qmd` Line 127 (*COL1A1* exon/intron architecture):**
   - Replace: `across Exons 6–48 with a modal size of **$54\text{ bp}$** ($6 \times \text{Gly-X-Y}$; $b/L_c = 0.30 < 1$; mean $77.7\text{ bp}$ including terminal junction exons), separated by non-homologous introns of $280\text{--}1,200\text{ bp}$ ($\Lambda_{\text{exon}} \approx 2.24 > 1$).`
   - With: `across 43 exons (Exons 6–48 of 51-exon `NM_000088.4`: 41 pure-helix Phase 0–0 cassettes in Exons 7–47 plus 2 telopeptide junction exons, separated by 42 introns) with a modal size of **$54\text{ bp}$** ($6 \times \text{Gly-X-Y}$; $b/L_c = 0.30 < 1$; mean $77.7\text{ bp}$ across Exons 6–48), separated by non-homologous GRCh38 introns of $89\text{--}896\text{ bp}$ (mean $203.9\text{ bp}$, yielding mean $\Lambda_{\text{exon}} = 1.56 > 1$ in *COL1A1*, $2.79$ across `86–1,502 bp` helical introns in *COL3A1*, and $3.42$ across `87–2,936 bp` helical introns in *COL1A2*).`
3. **`manuscript/paper.qmd` Lines 148, 154, 155, 156 (`@tbl-codon-benchmark` double-rounding fixes):**
   - `Line 148` (*COL10A1* `GGC`): `**18.0%**` $\to$ `**17.9%**` (`28/156 = 17.9487%`, or keep `18.0%` if prioritizing 100.0% visual column sum and add table footnote noting 2-decimal CSV source).
   - `Line 154` (*COL10A1* `CCC`): `**9.5%**` $\to$ `**9.4%**` (`12/127 = 9.4488%`).
   - `Line 155` (*COL10A1* `CCG`): `**3.2%**` $\to$ `**3.1%**` (`4/127 = 3.1496%`).
   - `Line 156` (*COL3A1* `Combined CCT + CCA`): `**87.5%**` $\to$ **`**87.4%**`** (`209/239 = 87.4477%`, matching `57.7% + 29.7% = 87.4%`).
4. **`manuscript/paper.qmd` Lines 240–241 (Section 3 biophysical synthesis & one-sided $p$-values):**
   - `Line 240`: Change `($p < 4.2 \times 10^{-4}\text{ to }4.1 \times 10^{-5}$)` to `(one-sided $p = 4.2 \times 10^{-4}\text{ to }4.1 \times 10^{-5}$)`.
   - `Line 241`: Explicitly state that **all 5 collagens** enforce elevated Proline `CCT + CCA` wobble (`62.7%–87.4%`, reaching `81.9%–87.4%` in intronless *COL8A1*/*COL10A1*, with `0` antisense G4 stalls in both intronless loci and $\le 1$ antisense stall in `4/5` loci) to prevent **both** lagging-strand antisense `GGGGGG` G4 polymerase stalling **and** eIF5A-dependent polyproline (`CCC-CCC`) ribosomal stalling/frameshifting, whereas extreme sense-strand `GGG` depletion (`2.9%–6.9%` vs. `19.2%–30.6%` in intronless network collagens; `0` sense stalls in `4/5` loci; $Z_{\text{sense}} = -3.34\text{ to }-3.94$) is uniquely enforced in constitutive 54-bp **Phase 0–0** micro-exons because `GGG` functions simultaneously as a sense G4 core and an **hnRNP F/H micro-exon splicing silencer (ESS)** that would trigger NMD-evading, dominant-negative 54-bp exon skipping ($P_{\text{poison}} = 75.0\%\text{--}87.5\%$). Also specify `(one-sided $p = 0.020$)` for *COL10A1* $Z = -2.05$.
5. **`manuscript/paper.qmd` Line 249 & Line 307 (*ELN* exon count):**
   - `Line 249`: Change `(*ELN*, 34 exons, internal mean $b = 65.4\text{ bp}$)` to `(*ELN*, 33 exons in MANE Select `NM_000501.4` [34-exon locus], Exons 2–33 coding mean $b = 65.4\text{ bp}$)`.
6. **`manuscript/paper.qmd` Line 255 & Line 301 (Missing table/figure callouts):**
   - `Line 255`: Append `(@tbl-13-locus-benchmark; @fig-phase-diagram)` at end of sentence.
   - `Line 301`: Append `(@tbl-13-locus-benchmark; @fig-phase-diagram)` at end of paragraph.
7. **`manuscript/paper.qmd` Line 286 (*FLG* Exon 3 length with 3'-UTR):**
   - Change `$12,753\text{ bp}$ including $3'$-UTR` to **`$12,583\text{ bp}$ including $3'$-UTR`** (`$12,793\text{ bp}$ full-length spliced mRNA`).
8. **`manuscript/paper.qmd` Line 415 (`@fig-mane-cds-clean` caption) & Line 425 (`@tbl-giant-cds-audit` caption):**
   - `Line 415`: Add `Probability density curves are plotted for coding exons $\ge 20\text{ bp}$.`
   - `Line 425`: Add `Note that exact 1-bp lag scanning across full UTR-stripped giant exons (`1,907 bp` in *COL8A1*, `1,889 bp` in *COL10A1* including NC1/NC2 coding flanks) yields $I_{\text{seq}}^{\max} = 65.0\%$ and $57.2\%$, compared to $60.0\%$ and $56.1\%$ within the isolated `1,362-bp` and `1,389-bp` triple-helical domains (@tbl-13-locus-benchmark).`
9. **`manuscript/references.bib` & `manuscript/paper.qmd` (`L296, L437, L442`):**
   - Apply the 7 bibliographic fixes in Section 4 above (mandatory: rename `tang2019codon` $\to$ `tang2016codon` on `paper.qmd` `L442` and `references.bib` `L231`, and replace the paraphrased/conflated titles on `tang2016codon`, `qin1997exotic`, `cao1997molecular`, `raines1998stereoelectronic`, `thomas1991human`, `muragaki1991complete`, plus co-author given names on `yamada1980collagen`).
