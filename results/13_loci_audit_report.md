# Live NCBI Entrez 13-Locus & Collagen G4 Audit Report

**Audit Date:** 2026-12-02  
**Pipeline Script:** `scripts/fetch_and_validate_13_loci.py` (`10,000`-trial Null A, 64%-GC Null B, and Exact Global `CpG`-Count-Conserving Partition-Function DP **Null C2**, `seed = 2026`)  
**Cached Records:** 13 unique live NCBI Entrez GenBank/RefSeq files in `data/genbank_cache/` (`AF026845.1`, `AF029249.1`, `AF226688.1`, `EF595246.1`, `NM_000088.4`, `NM_000089.4`, `NM_000090.4`, `NM_000421.5`, `NM_000493.4`, `NM_000501.4`, `NM_001267550.2`, `NM_001850.5`, `NM_002016.2`).

---

## 1. Pipeline Upgrades & RefSeq Coordinate Verification

1. **Exact Global `CpG`-Count-Conserving Null C2 (`scripts/fetch_and_validate_13_loci.py`)**: Uses log-space partition-function dynamic programming (`seed = 2026`, `10,000` trials, 8-family `HUMAN_EXOME_NULL_A` synonymous weights) to sample strictly from $P_{\text{Null A}}(\text{seq} \mid \sum_k c_k = C_{\text{native}})$, guaranteeing `CpG_sim == CpG_native` across `10,000 / 10,000` trials (`107` *COL1A1*, `80` *COL1A2*, `60` *COL3A1*, `13` *COL10A1*, `13` *COL8A1`) alongside Phipson–Smyth empirical $p_{\text{emp}} = (r + 1)/(N + 1)$ and vectorized G4Hunter scoring (mathematically identical to Bedrat et al. 2016).
2. **Corrected `KRT10` (`NM_000421.5`) coding exon boundaries**: Inspection of live `NM_000421.5.gb` confirmed 8 coding exons: `[(1, 627), (2, 83), (3, 157), (4, 162), (5, 126), (6, 218), (7, 375), (8, 7)]`. Exon 8 contains only 7 bp of CDS + 3'-UTR, whereas **Exon 7 (`375 bp`, $b/L_c = 2.08$)** encodes the V2 glycine-loop tail and **Exons 2–6 (mean `149.2 bp`, $b/L_c = 0.83$)** encode the internal coiled-coil rod (`LocusSpec` rows 6–7).
3. **Dual-scale off-diagonal identity (`w_cass = min(round(b), 180)` vs. `180-bp` Okazaki window)**: Computes both exon-cassette homology footprint ($w = \min(b, L_c)$, `step = 3`, `min_offset = max(18, repeat_unit_bp)`) and full `180-bp` sliding-window off-diagonal identity across all 13 benchmark loci (`data/table2_13_loci_phase_diagram.csv`).
4. **Genome-wide Phase 3 baseline verification**: Confirmed from `results/phase3_statistical_report.md` that **42.71%** (`70,392 / 164,803`) of human MANE Select v1.4 internal exons lie inside the `110–185 bp` mononucleosome/Okazaki band (overall median **123.0 bp**, and **118.0–124.0 bp** outside `0 bp` direct CpG overlap across `27,949` primary-chromosome UCSC `cpgIslandExt` initiation zones).

---

## 2. Verified Table 1 Benchmark (`data/table1_codon_g4_benchmark.csv`, Exact `CpG` Null C2)

| Gene (`Accession`) | Metric | Null A / Exact `CpG` Null C2 Expectation | Live RefSeq Observed | Statistical Summary (`seed = 2026`, `10,000` trials) |
| :--- | :--- | :---: | :---: | :--- |
| **COL1A1** (`NM_000088.4`) | Triple Helix bp / Gly / Pro / Native `CpG` | Sim `CpG`: `226.3` (A) / **`107.0 [107,107]` (C2)** | **3,042 bp / 341 / 236 / 107** | Exact `CpG` conservation (`10,000 / 10,000` trials) |
| | `GGT` / `GGA` / `GGC` / `GGG` (%) | Null C2: `17.7 / 27.8 / 26.7 / 27.8` | **51.0 / 17.9 / 28.2 / 2.9** | `GGT+GGA = 68.9%`; `9.5x` `GGG` purge vs. Null C2 (`27.75%`) |
| | `CCT` / `CCA` / `CCC` / `CCG` (%) | Null C2: `37.2 / 35.9 / 26.8 / 0.1` | **60.6 / 2.1 / 37.3 / 0.0** | `CCT+CCA = 62.7%`; `0.0%` `CCG`; `GCT` Ala = **75.4%** |
| | Stalls ($\vert S\vert \ge 1.50$: sense / anti / total) & $S_{\max}/S_{\min}$ | Sense: `4.76±1.99` (A) / **`7.38±2.36` (C2)**; Tot: `7.14±2.42` / **`9.10±2.63`** | **0 / 6 / 6** (`1.12 / -1.88`) | **0 sense G4s**: $Z_{\text{sense}}(\text{C2}) = \mathbf{-3.13}$ ($p_{\text{emp}} = 1.00 \times 10^{-4}$); $Z_{\text{total}}(\text{C2}) = \mathbf{-1.18}$ ($Z_{\text{total}}(\text{A}) = -0.47$) |
| **COL1A2** (`NM_000089.4`) | Triple Helix bp / Gly / Pro / Native `CpG` | Sim `CpG`: `227.5` (A) / **`80.0 [80,80]` (C2)** | **3,051 bp / 344 / 203 / 80** | Exact `CpG` conservation (`10,000 / 10,000` trials) |
| | `GGT` / `GGA` / `GGC` / `GGG` (%) | Null C2 `GGG`: **`28.0%`** (`27.96%`) | **53.2 / 21.2 / 20.9 / 4.7** | `GGT+GGA = 74.4%`; `CCT+CCA = 79.3%`; `GCT` Ala = **76.6%** |
| | Stalls (sense / anti / total) & $S_{\max}/S_{\min}$ | Sense: `4.57±1.92` (A) / **`8.01±2.39` (C2)**; Tot: `5.80±2.14` / **`8.87±2.52`** | **0 / 1 / 1** (`1.32 / -1.96`) | $Z_{\text{sense}}(\text{C2}) = \mathbf{-3.36}$ ($p_{\text{emp}} = 5.00 \times 10^{-4}$); $Z_{\text{total}}(\text{C2}) = \mathbf{-3.12}$ ($Z_{\text{total}}(\text{A}) = -2.24$) |
| **COL3A1** (`NM_000090.4`) | Triple Helix bp / Gly / Pro / Native `CpG` | Sim `CpG`: `216.0` (A) / **`60.0 [60,60]` (C2)** | **3,087 bp / 362 / 239 / 60** | Exact `CpG` conservation (`10,000 / 10,000` trials) |
| | `GGT` / `GGA` / `GGC` / `GGG` (%) | Null C2 `GGG`: **`28.6%`** (`28.56%`) | **44.8 / 33.4 / 14.9 / 6.9** | `GGT+GGA = 78.2%`; `CCT+CCA = 87.4%` (`87.45%`); `GCT` Ala = **67.8%** |
| | Stalls (sense / anti / total) & $S_{\max}/S_{\min}$ | Sense: `5.37±2.07` (A) / **`9.14±2.48` (C2)**; Tot: `7.32±2.45` / **`10.31±2.67`** | **0 / 1 / 1** (`1.40 / -2.16`) | $Z_{\text{sense}}(\text{C2}) = \mathbf{-3.69}$ ($p_{\text{emp}} = 1.00 \times 10^{-4}$); $Z_{\text{total}}(\text{C2}) = \mathbf{-3.49}$ ($Z_{\text{total}}(\text{A}) = -2.58$) |
| **COL10A1** (`NM_000493.4`) | Triple Helix bp / Gly / Pro / Native `CpG` | Sim `CpG`: `81.5` (A) / **`13.0 [13,13]` (C2)** | **1,389 bp / 156 / 127 / 13** | Single-exon triple helix (Exon 3; 0 internal splice sites) |
| | `GGT` / `GGA` / `GGC` / `GGG` (%) | Null C2 `GGG`: **`27.6%`** (`27.59%`) | **23.7 / 39.1 / 17.9 / 19.2** | `GGG = 19.2%` retained; `CCT+CCA = 87.4%` (`CCC = 9.4%`, `CCG = 3.1%`) |
| | Stalls (sense / anti / total) & $S_{\max}/S_{\min}$ | Sense: `1.05±0.96` (A) / **`2.00±1.22` (C2)**; Tot: `2.62±1.45` / **`3.01±1.52`** | **0 / 0 / 0** (`1.40 / -1.36`) | $Z_{\text{sense}}(\text{C2}) = \mathbf{-1.64}$ ($p_{\text{emp}} = 0.0943$); $Z_{\text{total}}(\text{C2}) = \mathbf{-1.98}$ ($p_{\text{emp}} = 0.0302$; $Z_{\text{total}}(\text{A}) = -1.81$) |
| **COL8A1** (`NM_001850.5`) | Triple Helix bp / Gly / Pro / Native `CpG` | Sim `CpG`: `66.2` (A) / **`13.0 [13,13]` (C2)** | **1,362 bp / 160 / 127 / 13** | Single-exon triple helix (Exon 5; 0 internal splice sites) |
| | `GGT` / `GGA` / `GGC` / `GGG` (%) | Null C2 `GGG`: **`27.9%`** (`27.86%`) | **19.4 / 31.3 / 18.8 / 30.6** | `GGG = 30.6%` matches Null C2; `CCT+CCA = 81.9%` (`0` antisense stalls) |
| | Stalls (sense / anti / total) & $S_{\max}/S_{\min}$ | Sense: `1.06±0.92` (A) / **`1.76±1.10` (C2)**; Tot: `2.15±1.29` / **`2.54±1.33`** | **2 / 0 / 2** (`1.60 / -1.32`) | $Z_{\text{sense}}(\text{C2}) = \mathbf{+0.22}$ ($p_{\text{emp}} = 0.7730$); $Z_{\text{total}}(\text{C2}) = \mathbf{-0.41}$ ($Z_{\text{total}}(\text{A}) = -0.11$) |

**Key Biological Reconciliation for Table 1:**
- **Proline `CCT+CCA` wobble bias (`62.7%–87.4%` across all 5 collagens; `81.9%–87.4%` in intronless network collagens)** and antisense `CCC` G4 suppression (`0` antisense stalls in both *COL10A1* and *COL8A1*; $\le 1$ in `4/5` loci) reflect splice-independent lagging-strand `GGGGGG` G4 avoidance and eIF5A-dependent polyproline ribostasis.
- By contrast, the **4–10x glycine `GGG` purge (`2.9%–6.9%` vs. `27.8%–28.6%` under Exact `CpG` Null C2)** and complete sense-strand G4 elimination (`0` sense stalls, $Z_{\text{sense}} = -3.13\text{ to }-3.69$, $p_{\text{emp}} = 1.0 \times 10^{-4}\text{ to }5.0 \times 10^{-4}$) are **uniquely enforced in 54-bp split Phase 0–0 fibrillar collagens**, where `GGG` acts simultaneously as a sense-strand G4 core and an hnRNP F/H micro-exon splicing silencer (ESS) whose activation triggers NMD-evading dominant-negative exon skipping.

---

## 3. Verified Table 2 Benchmark (`data/table2_13_loci_phase_diagram.csv`)

| # | Locus (`Accession`) | Exon $b$ ($b/L_c$) | Cassette $w = \min(b, L_c)$ Mean / Max $I_{\text{seq}}$ | 180-bp Window Mean / Max $I_{\text{seq}}$ | Reported $I_{\text{seq}}$ | Regime |
|:-:|:---|:---|:---|:---|---:|:---|
| 1 | **Human *COL1A1*** (`NM_000088.4`, Ex 6–48) | **54.0 bp (0.30)**; 77.7 mean | **71.3% / 81.5%** (`54 bp`) | 61.1% / 67.2% (`0` imp.) | **81.5%** | Regime I: Sub-Okazaki Buffered |
| 2 | **Human *COL3A1*** (`NM_000090.4`, Ex 6–48) | **54.0 bp (0.30)**; 76.6 mean | **67.8% / 77.8%** (`54 bp`) | 58.4% / 63.3% (`0` imp.) | **77.8%** | Regime I: Sub-Okazaki Buffered |
| 3 | **Human *ELN*** (`NM_000501.4`, Ex 2–33) | **65.4 bp (0.36)** | **61.3% / 92.3%** (`65 bp`) | 49.7% / 70.6% | **92.3%** | Regime I: Sub-Okazaki Buffered |
| 4 | **Human *TTN* PEVK** (`NM_001267550.2`) | **83.2 bp (0.46)** | **79.5% / 100.0%** (`83 bp`) | 69.8% / 100.0% | **100.0%** | Regime I (Split Ctrl 1A) |
| 5 | **Human *TTN* Ex 326** (`NM_001267550.2`) | **17,106 bp (95.03)** | 51.7% / 76.1% (`180 bp`) | **51.7% / 76.1%** | **51.7%** | Regime II (Split Ctrl 1B) |
| 6 | **Human *KRT10* Rod** (`NM_000421.5`, Ex 2–6) | **149.2 bp (0.83)** | 39.2% / 42.3% (`149 bp`) | **38.3% / 41.1%** | **38.3%** | Regime II ($b/L_c < 1$, $I_{\text{seq}} \ll 70\%$) |
| 7 | **Human *KRT10* V2 Tail** (`NM_000421.5`, Ex 7) | **375.0 bp (2.08)** | 69.0% / 72.8% (`180 bp`) | **69.0% / 72.8%** | **72.8%** | Regime IV ($b/L_c > 1$, $I_{\text{seq}}^{\max} > 70\%$) |
| 8 | **Human *COL10A1* Ex 3** (`NM_000493.4`) | **1,389 bp (7.72)**, 8 imp. | 52.5% / 56.1% (`180 bp`) | **52.5% / 56.1%** | **56.1%** | Regime II (8 imp., $56.1\% < 70\%$) |
| 9 | **Human *COL8A1* Helix** (`NM_001850.5`, Ex 5) | **1,362 bp (7.57)**, 8 imp. | 54.7% / 60.0% (`180 bp`) | **54.7% / 60.0%** | **60.0%** | Regime II (8 imp., $60.0\% < 70\%$) |
| 10 | **Scallop *Abductin*** (`AF026845.1`) | **290.0 bp (1.61)** | 72.0% / 76.1% (`180 bp`) | **72.0% / 76.1%** | **76.1%** | Boundary: Secreted Compact Monomer |
| 11 | **Mussel *preCol-D*** (`AF029249.1`) | **680.0 bp (3.78)** | 62.0% / 70.6% (`180 bp`) | **62.0% / 70.6%** | **70.6%** | Regime IV ($b/L_c > 1$, $I_{\text{seq}}^{\max} > 70\%$) |
| 12 | **Human *FLG* Ex 3** (`NM_002016.2`) | **12,048 bp CDS (66.93)** (`12,583 bp` w/ 3'-UTR) | 64.5% / 100.0% (`180 bp`) | **64.5% / 100.0%** ($\Lambda_{\text{unit}} = 5.40$) | **100.0%** | Regime III ($\Lambda_{\text{unit}} = 5.40 > 1$) |
| 13 | **Spider *MaSp1* / Silkworm *Fib-H*** (`EF595246.1` / `AF226688.1`) | **9,390 bp (52.17) / 15,750 bp (87.50)** | 87.9%–86.3% / 100.0% | **87.9%–86.3% / 100.0%** | **100.0%** | Regime IV: TRC-Gated Polydisperse VNTR |
