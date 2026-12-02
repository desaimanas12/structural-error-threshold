# Track 3 Audit Report: Visual Typography, Figure Quality & LaTeX PDF Page-Margin Audit

**Target Manuscript:** `manuscript/paper.qmd` $\to$ `manuscript/paper.pdf` & `manuscript/paper.html`  
**Toolchain Inspected:** Quarto `1.11.9`, Pandoc `3.10`, TinyTeX LuaHBTeX `1.24.0` (TeX Live 2026), `article` (`10pt` Latin Modern + `unicode-math`)  
**Page Geometry:** US Letter (`612.00 × 792.00 pt` = `8.50 × 11.00 in`), `margin=1in` $\implies$ Body Text Block `x ∈ [72.00, 540.00] pt` (`\textwidth = \linewidth = 468.00 pt = 6.500 in`, `\textheight = 648.00 pt = 9.000 in`)

---

## 1. Executive Summary of Findings

1. **PDF Page Count & Baseline Compilation Diagnostics (`manuscript/paper.pdf`):**
   - Current `manuscript/paper.pdf` (`1,053,067` bytes; SHA256 prefix `e9ec1de9e1903b82`) spans **19 pages**.
   - Direct PDF content-stream glyph bounding-box extraction across all 19 pages combined with LuaLaTeX `.log` compilation diagnostics identified **30 `Overfull \hbox` warnings** (up to **`+40.15 pt` / `+0.558 in`**), **2 `Underfull \hbox` warnings** (up to badness `2961`), **two severe right-margin page overflows** (`+38.80 pt` on Page 4 and `+38.25 pt` on Page 17), **two inter-column text collisions/overprints** inside `@tbl-13-locus-benchmark` (`-0.95 pt` on Page 12 and **`-15.95 pt` black-on-black text overprinting** on Page 13), and **one out-of-order float drift** (`@fig-phase-diagram` floating out of Section 5 onto Page 14 *inside* Section 6 after `@fig-mane-cds-clean` is already cited on Page 13).
   - **Zero inline code spans (`\texttt{...}`)** in body prose overflow the `540.00 pt` right margin (`max x1 = 540.00 pt` across all 19 pages due to Pandoc's `\setlength{\emergencystretch}{3em}`).
2. **Root Cause of All Three Table Layout Failures:**
   - Because `manuscript/paper.qmd` uses pipe tables without explicit `tbl-colwidths`, Pandoc converts wide pipe tables to `longtable` using **separator-dash character ratios**:
     - `@tbl-codon-benchmark` (8 cols): uniform `12.5%` (`48.00 pt` = `0.67 in` per col after `14\tabcolsep = 84.00 pt`), crushing Col 1 metric labels and wrapping Col 7–8 headers across **8 lines**, stretching a 20-row table across **3 pages (Pages 6–8)** with a 1-row orphan on Page 8.
     - `@tbl-13-locus-benchmark` (9 cols): `[8.57%, 11.43% × 8]` (`31.89 pt` for `#`, and only **`42.51 pt` = `0.59 in`** for all other 8 columns after `16\tabcolsep = 96.00 pt`), generating **25 `Overfull \hbox` spills** across every accession (`NM_001267550.2` = `34.59 pt` overfull) and causing `(VSMC/Cornea)` in Col 8 (`[441.8, 513.4] pt`) to **overprint directly onto `repeat` in Col 9 (`[497.5, 524.9] pt`) by `15.95 pt`**.
     - `@tbl-giant-cds-audit` (6 cols): `[16%, 16%, 16%, 16%, 20%, 16%]`, wasting `195.8 pt` (`2.72 in`) on 2- to 4-digit integer columns while squeezing Col 6 (`Dominant Gene Families & Flagship Loci`) into `65.28 pt` (`0.91 in`), splitting a 3-row table across **2 pages (Pages 16–17)** and forcing `(*MUC4/5AC/5B/12/17*,` to spill **`+38.25 pt` (`+0.531 in`) past the right page margin**.
3. **Visual Audit of All 4 Figures:**
   - All 4 figures have high resolution (`192–300 DPI`; effective PDF resolution `316–688 DPI`).
   - **Critical visual bug found in Figure 2A (`fig-codon-g4-benchmark-output-1.png`):** The upper-right 2-column legend box (`ylim = (0, 114)`) drops down to `y ≈ 93%`, **physically occluding the top `7%` (`y = 93%–100%`) of the red `GGG` bars** on `COL3A1 (Split)` (hiding almost 100% of its `6.9%` `GGG` bar), `COL10A1 Ex3`, and `COL8A1 Ex5`. Raising `ax1.set_ylim(0, 122)` fixes this completely.
   - **Sample-size clarity check on Figure 4 (`fig_mane_cds_quantization_clean.png`):** Confirmed exact arithmetic reconciling the Figure 4 legend (`n = 155,149` internal; `15,793` `5'` first; `16,518` `3'` last; `1,076` single-exon = `188,536` exons plotted under the `CDS >= 20 bp` log-density filter) against Section 6 prose (`155,487` internal [`-338` `<20 bp`]; `17,084` `5'` first [`-1,291` `<20 bp`]; `17,084` `3'` last [`-566` `<20 bp`]; `1,076` `Single_Exon_Gene`; `1,066` `Single_Coding_Exon_MultiUTR` = `191,797` total coding exons). An explicit 1-sentence caption note makes this 100% transparent.
   - **Figure captions & in-plot text:** Figures 1–4 captions contain raw unformatted ASCII math (`Log10`, `p < 1e-300`, `S >= +1.50`, `b / L_c`, `I_seq %`, `I_MEPS = 70%`, `->`, `(L_c)`), unitalicized gene symbols, and raw file paths that hyphenate mid-token (`data/ta-ble2_...`).
4. ** Scratch-Tested Resolution Verification:**
   - Compiling a standalone scratch test of our YAML `include-in-header` (`\footnotesize` `longtable`, `\tabcolsep = 3.0pt`, `\LTcapwidth = \textwidth` with `\normalsize` caption preservation, `placeins` section barriers, and float-fraction tuning) + redesigned equations + `tbl-colwidths` reduced total length by **~4 pages**, placed every table (`@tbl-13-locus-benchmark`, `@tbl-giant-cds-audit`) on a single page, kept `@fig-phase-diagram` strictly inside Section 5 before Section 6, preserved clean responsive `<colgroup>` widths in HTML, and reduced all Overfull `\hbox` spills to **`0.000 pt` across every equation, table, caption, and paragraph**.

---

## 2. Exact Bounding-Box & LuaLaTeX Log Audit of `manuscript/paper.pdf`

> **Note on Microtype Optical Protrusion:** Pandoc loads `\usepackage[]{microtype}` with basicmath protrusion enabled, which intentionally protrudes trailing hyphens, commas, periods, and parentheses by `+0.3` to `+1.95 pt` past `x = 540.00 pt` for optical margin alignment. Below we report true layout overflows, equation tag wraps, and intra-table box overflows/collisions.

### 2.1 Equations (`@eq-lambda-exon` through `@eq-flg-ratio`)

| Equation ID & Label | PDF Page | `paper.qmd` Lines | Measured `x` Range (`pt`) | Right-Margin Delta (`x_max - 540 pt`) | LuaLaTeX Log `Overfull \hbox` | Audit Verdict & Defect Details |
|:---|:---:|:---:|:---:|:---:|:---:|:---|
| Eq 1 (`@eq-lambda-exon`) | p. 3 | L74–76 | `[268.02, 541.17]` | `+1.17 pt` *(protrusion)* | `0.00 pt` | **PASS.** Fits cleanly on 1 line with inline `(1)`. |
| Eq 2 (`@eq-slippage-rate`) | p. 4 | L90–92 | `[72.15, 539.84]` *(math)*; `[528.43, 541.17]` *(tag)* | `0.00 pt` *(crowded)* | `0.00 pt` *(tag forced down)* | **CROWDED TAG WRAP.** Math expression spans `467.69 pt` of `468.00 pt` (`0.31 pt` slack), leaving zero room for `(2)` and forcing `(2)` onto a separate line underneath (`y = 625.9` vs `640.8`). Wrap cleanly via `\begin{aligned}`. |
| Eq 3 (`@eq-fork-kernel`) | p. 4 | L96–98 | `[140.07, 541.17]` | `+1.17 pt` *(protrusion)* | `0.00 pt` | **PASS.** Fits cleanly (`401.09 pt`) on 1 line with inline `(3)`. |
| Eq 4 (`@eq-poison`) | p. 4 | L104–106 | **`[72.00, 578.80]`** | **`+38.80 pt` (`+0.539 in`)** | **`40.15 pt` too wide** | **FAIL — SEVERE MARGIN OVERFLOW.** Case 1 (`...or LLPS coacervate)`) reaches `x = 578.80 pt` (`+0.539 in` into right margin); Case 2 reaches `x = 542.59 pt` (`+2.59 pt`), forcing `(4)` onto a separate line below (`y = 420.3`). |
| Eq 5 (`@eq-flg-ratio`) | p. 11 | L288–290 | `[213.74, 541.17]` | `+1.17 pt` *(protrusion)* | `0.00 pt` | **PASS.** Fits cleanly (`327.43 pt`) on 1 line with inline `(5)`. |

### 2.2 Tables (`@tbl-codon-benchmark`, `@tbl-13-locus-benchmark`, `@tbl-giant-cds-audit`)

| Table ID & Structure | PDF Pages | `paper.qmd` Lines | Current Pandoc Width Ratios & Usable `p{...}` Box Widths (`10pt`, `\tabcolsep=6pt`) | LuaLaTeX `Overfull \hbox` Count & Max Spill | Measured PDF Defects (Overflow, Collisions & Page Sprawl) |
|:---|:---:|:---:|:---|:---:|:---|
| **Table 1** (`@tbl-codon-benchmark`, 8 cols × 20 rows) | pp. 6–8 *(3 pages)* | L143–166 | `8 × 12.50%` $\implies$ `48.00 pt` (`0.667 in`) per column (`84.00 pt` lost to `14\tabcolsep`) | **3 warnings** (`1.48 pt` on `G4Hunter`; `0.97 pt` × 2 on `*COL10A1*`) | Outer width respects `540 pt`, **but** Col 7–8 headers wrap across **8 lines** (`Intron-` / `less` / `COL10A1` / `Ex 3` / `(1,389 bp,` / `0` / `Introns)`), Col 1 labels hyphenate mid-word (`Com- bined`, `Two- Strand`), and Row 20 spills onto Page 8 as a **single-row orphan** with full repeated 8-line header. |
| **Table 2** (`@tbl-13-locus-benchmark`, 9 cols × 13 rows) | pp. 12–13 *(2 pages)* | L303–319 | `[8.57%, 11.43% × 8]` $\implies$ `31.89 pt` (Col 1) and **`42.51 pt` (`0.590 in`)** (Cols 2–9; `96.00 pt` lost to `16\tabcolsep`) | **25 warnings** (max **`34.59 pt`** on `NM_001267550.2)`; **`28.01 pt`** on `(VSMC/Cornea)`; `19.01 pt` × 3 on `NM_000088.4` etc.) | **CRITICAL INTRA-ROW GLYPH COLLISIONS:**<br>• **Page 13, Row 9 (`y = 572.8`):** Col 8 `(VSMC/Cornea)` (`x = [441.8, 513.4] pt`) overflows its `42.51 pt` box by `+28.01 pt`, crossing the `12 pt` gutter and **overprinting directly onto Col 9 `repeat` (`x = [497.5, 524.9] pt`) by `-15.95 pt` (`0.222 in`)**.<br>• **Page 12, Row 6 (`y = 228.0`):** Col 8 `(Basal/early)` (`[441.8, 498.4] pt`) **collides with Col 9 `benign;` (`[497.5, 529.3] pt`) by `-0.95 pt`**.<br>• **All 13/13 rows in Col 2** overflow their `42.51 pt` box into Col 3's vertical lane; Row 13 `9,390–15,750` (`+11.48 pt`) and `86.3–87.9%` (`+12.36 pt`) overflow Cols 3 & 6. |
| **Table 3** (`@tbl-giant-cds-audit`, 6 cols × 3 rows) | pp. 16–17 *(2 pages)* | L419–425 | `[16%, 16%, 16%, 16%, 20%, 16%]` $\implies$ `65.28 pt` (`0.907 in`) for Cols 1–4 & 6; `81.60 pt` for Col 5 | **1 severe warning** (**`37.00 pt` too wide**) + **2 `Underfull \hbox`** in caption (badness `2961`, `1163`) | **FAIL — SEVERE RIGHT-MARGIN OVERFLOW & SPRAWL:**<br>• **Page 17, Row 3 (`y = 572.9`):** Unbreakable slash token `(*MUC4/5AC/5B/12/17*,` (`x = [473.52, 578.25] pt`, width `104.73 pt` inside a `65.28 pt` box) **overflows the `540.00 pt` right margin by `+38.25 pt` (`+0.531 in`)**.<br>• Cols 2–4 waste `>50%–65%` whitespace while Col 6 wraps into 13–16 lines/row, splitting a 3-row summary table across 2 pages. |

### 2.3 Inline Code Spans, Captions & Float Ordering

1. **Inline Monospace Spans (`\texttt{...}`):** Checked all `LMMono10` spans across Pages 1–19. Every span terminates at `x1 <= 540.00 pt` (`0.00 pt` overflow), including `Internal_Exon` (`p. 4, x1 = 540.00 pt`), `First_5prime_CDS` (`p. 15, x1 = 540.00 pt`), `Single_Coding_Exon_MultiUTR` (`p. 15, x1 = 538.67 pt`), `MANE.GRCh38.v1.4.ensembl_rna.fna.gz`, `scripts/audit_mane_giant_cds_exons.py`, and `Exon[k-1]::Exon[k+1]`.
2. **Table 3 Caption `Underfull \hbox` (p. 16, badness `2961` & `1163`):** Triggered because the unbreakable 34-char `\texttt{data/mane\_v14\_giant\_cds\_audit.csv}` token (`~179 pt`) cannot fit at the end of caption line 2, stretching inter-word glue on lines 1–2. Allowing discretionary breaks after `/` and `_` inside `\texttt` (or writing ``in `data/` (`mane_v14_giant_cds_audit.csv`, `mane_v14_high_identity_hits.csv`)``) eliminates both underfull warnings.
3. **Out-of-Order Section 5 / Section 6 Float Drift (pp. 13–15):** Because `article.cls` defaults to `\bottomfraction = 0.30` and lacks section float barriers, `@fig-phase-diagram` (`height = 3.58 in = 39.8%` of `\textheight`) could not place at the bottom of Page 13 after Table 2. Section 6 prose therefore started on Page 13 and cited **`Figure 4`** at the bottom of Page 13 *before* **`Figure 3`** appeared on Page 14. Loading `\usepackage[section]{placeins}` + raising `\bottomfraction` to `0.80` fixes float ordering completely.

---

## 3. Visual Typography & Legibility Audit of All 4 Figures

| Figure & Source File | Pixel Dimensions & Metadata | Effective PDF Render Size & DPI (`width=100%` = `6.50 in`) | Typography, Axis, Legend & Alignment Assessment | Specific Actionable Refinements |
|:---|:---|:---|:---|:---|
| **Figure 1** (`#fig-genome-baseline`)<br>`figures/fig1_structural_error_threshold.png` | `4476 × 1822 px`<br>`300.0 DPI`<br>`607,761 B`<br>SHA256 `6d785542...` | `6.50 × 2.65 in` on p. 5 (`688 effective DPI`, `0.436×` scale) | • **Visual layout:** Clean two-panel layout; zero legend or stat-box overlap with curves or IQR error bars.<br>• **Minor note:** Because original figure width is `14.92 in` (`4476/300`), scaling to `6.50 in` reduces `8–9 pt` callout text to `~3.8–4.2 pt` in print (vector-sharp on zoom, slightly small on paper); in Panel B, the `147 bp nucleosome core` label sits close to the `1–2.5 kb` navy IQR whisker. | • **Caption (`paper.qmd` L117):** Replace raw `Log10`, `5'`, `3'`, and `p < 1e-300` with `$\log_{10}$`, `$5'$`, `$3'$`, and `$p < 10^{-300}$`. *(Optional: embed existing vector `figures/fig1_structural_error_threshold.pdf` in PDF format for infinite vector text sharpness.)* |
| **Figure 2** (`#fig-codon-g4-benchmark`)<br>`manuscript/paper_files/figure-html/fig-codon-g4-benchmark-output-1.png` | `2402 × 918 px`<br>`192.0 DPI`<br>`128,887 B`<br>SHA256 `8eb7435f...` | `6.50 × 2.48 in` on p. 8 (`369 effective DPI`, `0.516×` scale) | • **CRITICAL PANEL A LEGEND OCCLUSION:** In Panel A (`paper.qmd` L211, `ax1.set_ylim(0, 114)`), the 2-column upper-right legend box extends down to **`y ≈ 93%`**, **covering the top `93%–100%` of the stacked bars** for `COL3A1 (Split)` (hiding nearly all of its `6.9%` red `GGG` bar!), `COL10A1 Ex3`, and `COL8A1 Ex5`.<br>• **Panel B:** Legend in lower-right sits in open space below `COL10A1`/`COL8A1` bars (`0` overlap).<br>• **Label inconsistency:** Panel A x-ticks use `(0 Introns)` (L186–187) whereas Panel B uses `(Intronless)` (L195); Panel B legend uses raw ASCII `>=`. | 1. **Code (`paper.qmd` L211):** Change `ax1.set_ylim(0, 114)` $\to$ **`ax1.set_ylim(0, 122)`** so the legend clears `y = 100%` with generous whitespace.<br>2. **Code (L186–187, L195, L219–220):** Harmonize x-tick labels across Panels A & B (e.g., `(0 Helix Introns)` or `(Single-Exon Helix)`) and use math `$S \ge +1.50$`, `$\vert S\vert \ge 1.50$` in Panel B legend.<br>3. **Caption (L170):** Italicize gene names, wrap `data/table1_codon_g4_benchmark.csv` in backticks, and typeset `$S \ge +1.50$` and `$\vert S\vert \ge 1.50$`. |
| **Figure 3** (`#fig-phase-diagram`)<br>`manuscript/paper_files/figure-html/fig-phase-diagram-output-2.png` *(identical to `output-1.png`, max px diff = `0`)* | `2056 × 1132 px`<br>`192.0 DPI`<br>`206,930 B`<br>SHA256 `19280916...` | `6.50 × 3.58 in` on p. 14 (`316 effective DPI`, `0.602×` scale) | • **Marker & label spacing:** Zero collisions across all 14 plotted points (`Spider MaSp1`, `FLG Ex3`, and `Silkworm Fib-H` cleanly separated at `y = 100%`).<br>• **In-plot text (`paper.qmd` L347, L397–399):** Quadrant banners use raw ASCII underscores/operators (`b / Lc < 1; m >= 2`, `I_seq < 70%`, `L_unit > L_c`, `Lu=972`) while axis titles use proper LaTeX math.<br>• **Unexplained visual channel:** Bubble area (`s = 75 + 3.2 * poly`, L360) encodes population polymorphism `%`, but neither plot nor caption states this. | 1. **Code (`paper.qmd` L347, L397–399):** Typeset math subscripts/inequalities (`$b/L_c < 1;\; m \ge 2$`, `$I_{\mathrm{seq}} < 70\%$`, `$L_{\mathrm{unit}} > L_c$`, `$L_u = 972$`).<br>2. **Caption (L323):** Replace raw `b / L_c`, `I_seq %`, `I_MEPS = 70%`, `->`, unitalicized genes, and unquoted file paths with LaTeX math, italics, and backticks; add: *"Marker area scales linearly with population length polymorphism (%)."* |
| **Figure 4** (`#fig-mane-cds-clean`)<br>`figures/fig_mane_cds_quantization_clean.png` | `2909 × 1469 px`<br>`300.0 DPI`<br>`314,750 B`<br>SHA256 `32ff4f38...` | `6.50 × 3.28 in` on p. 15 (`448 effective DPI`, `0.670×` scale) | • **Visual layout:** Excellent legibility (`0.67×` scale preserves crisp `~6–7.5 pt` text in PDF); proper `$\log_{10}$` and `$L_c$` math on axes/legend; zero curve-legend overlap.<br>• **Legend sample-size audit (`sub >= 20` filter):** Legend shows `n=155,149` (internal), `n=15,793` (`5'`), `n=16,518` (`3'`), `n=1,076` (single-exon) = `188,536` plotted exons (`CDS >= 20 bp`), vs Section 6 prose (`155,487`, `17,084`, `17,084`, `1,076` + `1,066` `Single_Coding_Exon_MultiUTR` = `191,797` total). Differences (`338` internal, `1,291` `5'` leader, `566` `3'` trailer = `2,195` exons) are strictly micro-CDS fragments `< 20 bp` excluded from the log-histogram domain. | • **Caption (`paper.qmd` L415):** Typeset `$5'$`, `$3'$`, `($L_c$)`, `$\sim 940\text{ bp}$`, and append an explicit clarification sentence reconciling the `CDS >= 20 bp` plotted curve counts (`n = 155,149` etc.) with the full `191,797`-exon summary statistics in Section 6 prose so zero ambiguity remains. |

---

## 4. Exact Scratch-Verified Quarto YAML, Equations & `tbl-colwidths` Specifications

All specifications below were tested via Quarto `1.11.9` (`--to latex` and `--to html`) and TinyTeX `lualatex` (`TeX Live 2026`) in scratch compilation, confirming clean HTML `<colgroup>` percentages and **`0.000 pt` `Overfull \hbox`** across the entire manuscript.

### 4.1 Quarto YAML Header (`paper.qmd` Lines 19–28)

Replace the `pdf:` block in `manuscript/paper.qmd` with:

```yaml
format:
  pdf:
    documentclass: article
    papersize: letter
    geometry:
      - margin=1in
    number-sections: true
    colorlinks: true
    keep-tex: false
    include-in-header:
      text: |
        \usepackage{etoolbox}
        \IfFileExists{placeins.sty}{\usepackage[section]{placeins}}{}
        \renewcommand{\topfraction}{0.85}
        \renewcommand{\bottomfraction}{0.80}
        \renewcommand{\textfraction}{0.10}
        \renewcommand{\floatpagefraction}{0.75}
        \setlength{\LTcapwidth}{\textwidth}
        \makeatletter
        \pretocmd{\LT@makecaption}{\normalsize}{}{}
        \makeatother
        \AtBeginEnvironment{longtable}{%
          \footnotesize
          \setlength{\tabcolsep}{3.0pt}%
          \renewcommand{\arraystretch}{1.12}%
        }
```

**Why every line matters:**
- `\IfFileExists{placeins.sty}{\usepackage[section]{placeins}}{}` (`placeins v2.2` verified installed in TinyTeX) + `\bottomfraction = 0.80` keeps `@fig-phase-diagram` strictly inside Section 5 before Section 6 starts.
- `\AtBeginEnvironment{longtable}{\footnotesize\setlength{\tabcolsep}{3.0pt}...}` runs *before* Pandoc's `p{(\linewidth - 2(N-1)\tabcolsep) * \real{w_i}}` column expression is evaluated, reclaiming `42–48 pt` of dead padding while keeping `\normalsize` (`10pt`) captions across the full `468 pt` `\textwidth` via `\pretocmd{\LT@makecaption}{\normalsize}{}{}`.
- Has **zero effect on `format: html`**, which continues using clean Bootstrap table typography.

---

### 4.2 Display Equation Refinements (`@eq-slippage-rate` & `@eq-poison`)

1. **`@eq-slippage-rate` (`paper.qmd` Lines 90–92) — Multi-line `aligned` so `(2)` centers inline:**

```markdown
$$
\begin{aligned}
\mu_{\text{slip}}\!\left(b, L_{\text{unit}}, I_{\text{seq}}, H_{\text{wobble}}, J_{\text{txn}}^{\text{S-phase}}\right)
&= \mu_0 \cdot b \cdot \Big[1 + \alpha \cdot \Phi_{\text{fork}}(b, L_{\text{unit}}, I_{\text{seq}}) \\
&\qquad \cdot e^{\beta(1 - H_{\text{wobble}})} \cdot \left(1 + \kappa_{\text{TRC}} J_{\text{txn}}^{\text{S-phase}}\right)\Big]
\end{aligned}
$$ {#eq-slippage-rate}
```

2. **`@eq-poison` (`paper.qmd` Lines 104–106) — Eliminates `+38.80 pt` (`40.15 pt` Overfull `\hbox`) spill while keeping `(4)` inline:**
   *(Keep full terms "cleaved polyprotein", "Velcro loop", "LLPS coacervate", and "obligate axially register-locked" in the surrounding prose on L102–108.)*

```markdown
$$
P_{\text{poison}}(m) = 1 - 2^{-(m - \delta_{m,1})} = \begin{cases} 0, & m = 1 \text{ (monomer, polyprotein, Velcro, or coacervate)} \\ 1 - 2^{-m}, & m \ge 2 \text{ (register-locked dimer } [75.0\%] \text{ or trimer } [87.5\%]\text{)} \end{cases}
$$ {#eq-poison}
```

---

### 4.3 Exact Tested Table Specifications & Point-Budget Proof (`468.00 pt` = `6.50 in`)

#### A. Table 1: `@tbl-codon-benchmark` (8 columns, `tbl-colwidths="[25,10,11,10,10,10,12,12]"`)
- **Inter-column padding (`14\tabcolsep` at `3.0 pt`):** `42.00 pt` $\implies$ **Usable column text budget = `426.00 pt`** (`Sum = 468.00 pt = 6.500 in`).
- **Column-by-column verification (`8pt` `\footnotesize`):**
  - Col 1 (`25%` = `106.50 pt`, `:---`): `Metric / Codon Class` — fits `Glycine (GGN) Count`, `Combined GGT + GGA`, `Alanine GCT (T wobble)` on 1 line; wraps Z-score labels cleanly in 2 lines (`0.00 pt` overfull).
  - Col 2 (`10%` = `42.60 pt`, `---:`): `Exome Null A` — widest cell `7.12±2.42` (`~34.5 pt`, `+8.1 pt` slack).
  - Col 3 (`11%` = `46.86 pt`, `---:`): `` `CpG` Null C (*COL1A1* ref.) `` — widest token `(*COL1A1*` (`~38.0 pt`, `+8.9 pt` slack).
  - Cols 4–6 (`10%` each = `42.60 pt`, `---:`): `Split *COL1A1* (3,042 bp)`, `Split *COL1A2* (3,051 bp)`, `Split *COL3A1* (3,087 bp)` — widest token `(3,087 bp)` / `1.12 /` (`<= 36 pt`, `+6.6 pt` slack).
  - Cols 7–8 (`12%` each = `51.12 pt`, `---:`): `**Intronless *COL10A1* Ex 3** (1,389 bp)` and `**Intronless *COL8A1* Ex 5** (1,362 bp)` — `Intronless` (`38.8 pt`) and `*COL10A1*` (`37.5 pt`) fit unsplit in 3 compact lines instead of 8 hyphenated lines (`+12.3 pt` slack).
- **Drop-in `paper.qmd` header (L143) & caption attribute (L166):**

```markdown
| Metric / Codon Class | Exome Null A | `CpG` Null C (*COL1A1* ref.) | Split *COL1A1* (3,042 bp) | Split *COL1A2* (3,051 bp) | Split *COL3A1* (3,087 bp) | **Intronless *COL10A1* Ex 3** (1,389 bp) | **Intronless *COL8A1* Ex 5** (1,362 bp) |
|:---|---:|---:|---:|---:|---:|---:|---:|
...
: Live-validated NCBI RefSeq synonymous codon usage and G4Hunter ($w = 25\text{ nt}$, threshold $1.50$) suppression across split fibrillar collagens (*COL1A1*, *COL1A2*, *COL3A1*) versus single-helix-exon network collagens (*COL10A1* Exon 3, *COL8A1* Exon 5), benchmarked against human exome background (Null A) and `CpG`-preserving Markov shuffles (Null C; $10,000$ permutations per locus from `data/table1_codon_g4_benchmark.csv`). {#tbl-codon-benchmark tbl-colwidths="[25,10,11,10,10,10,12,12]"}
```

---

#### B. Table 2: `@tbl-13-locus-benchmark` (9 columns, `tbl-colwidths="[4,16,12,9,10,12,11,12,14]"`)
- **Inter-column padding (`16\tabcolsep` at `3.0 pt`):** `48.00 pt` $\implies$ **Usable column text budget = `420.00 pt`** (`Sum = 468.00 pt = 6.500 in`).
- **Exact LuaLaTeX `8pt` Glyph-Width Slack Proof (all 13 rows fit on ONE single page!):**

| Col | Compact Header | Align | Share | Allocated Box (`pt`) | Widest Unbreakable Token (`8pt` LuaLaTeX Measured) | Exact Slack (`pt`) |
|:---:|:---|:---:|:---:|---:|:---|---:|
| 1 | `#` | `:-:` | `4%` | `16.80 pt` | `**13**` (`9.20 pt`) | **`+7.60 pt`** |
| 2 | `Locus & System (Accession)` | `:---` | `16%` | `67.20 pt` | `` `NM_001267550.2`) `` (`62.56 pt`) | **`+4.64 pt`** |
| 3 | `Exon $b$ (Modal / Mean)` | `---:` | `12%` | `50.40 pt` | `9,390–15,750` (`46.08 pt`) | **`+4.32 pt`** |
| 4 | `$b / L_c$` | `---:` | `9%` | `37.80 pt` | `52.2–87.5` (`33.34 pt`) | **`+4.46 pt`** |
| 5 | `$L_{\text{unit}}$ ($\Lambda_{\text{unit}}$)` | `:---` | `10%` | `42.00 pt` | `18–105 bp` (`37.50 pt`) | **`+4.50 pt`** |
| 6 | `Off-Diag. $I_{\text{seq}}$ (Mean / Max)` | `---:` | `12%` | `50.40 pt` | `**86.3–87.9%**` (`46.80 pt`) | **`+3.60 pt`** |
| 7 | `Poisoning ($P_{\text{poison}}$)` | `---:` | `11%` | `46.20 pt` | `Sarcomeric` (`40.46 pt`) | **`+5.74 pt`** |
| 8 | `S-Phase TRC Exposure` | `:---` | `12%` | `50.40 pt` | `(Osteoblasts)` (`49.05 pt`); `(VSMC /` (`32.4 pt`) | **`+1.35 pt`** |
| 9 | `Length Polymorphism` | `:---` | `14%` | `58.80 pt` | `Polymorphism` (`52.60 pt`) | **`+6.20 pt`** |

- **Required cell break-point edits (`paper.qmd` L303, L310, L313, L319):**
  1. Compact header row (`L303`): replace `Modal/Mean Exon $b$`, `$b / L_c$ ($L_c=180$)`, and `Population Length Polymorphism` with `Exon $b$ (Modal / Mean)`, `$b / L_c$`, and `Length Polymorphism` (state `$L_c = 180\text{ bp}$` in the caption).
  2. Add spaces around `/` in Row 6 Col 8 (`High (Basal / early)`, `L310`) and Row 9 Col 8 (`Moderate (VSMC / Cornea)`, `L313`) so TeX wraps cleanly after `/` with zero inter-column collision.
  3. Append `tbl-colwidths="[4,16,12,9,10,12,11,12,14]"` to `{#tbl-13-locus-benchmark}` (`L319`):

```markdown
| # | Locus & System (Accession) | Exon $b$ (Modal / Mean) | $b / L_c$ | $L_{\text{unit}}$ ($\Lambda_{\text{unit}}$) | Off-Diag. $I_{\text{seq}}$ (Mean / Max) | Poisoning ($P_{\text{poison}}$) | S-Phase TRC Exposure | Length Polymorphism |
|:-:|:---|---:|---:|:---|---:|---:|:---|:---|
...
: Live-validated 13-locus NCBI RefSeq/GenBank benchmark ($L_c = 180\text{ bp}$) across all four structural genome regimes (`data/table2_13_loci_phase_diagram.csv` and `data/validation_summary.json`), incorporating three split controls (*TTN* PEVK vs. Exon 326; *KRT10* Rod vs. Exon 7 V2 Tail; Split Fibrillar *COL1A1/3A1* vs. Condensed Network *COL10A1/COL8A1*). {#tbl-13-locus-benchmark tbl-colwidths="[4,16,12,9,10,12,11,12,14]"}
```

---

#### C. Table 3: `@tbl-giant-cds-audit` (6 columns, `tbl-colwidths="[24,8,8,8,14,38]"`)
- **Inter-column padding (`10\tabcolsep` at `3.0 pt`):** `30.00 pt` $\implies$ **Usable column text budget = `438.00 pt`** (`Sum = 468.00 pt = 6.500 in`).
- **Column-by-column verification (compacts from 2 pages down to `~1.8 in` on 1 page alongside Figure 4!):**
  - Col 1 (`24%` = `105.12 pt`, `:---`): `Giant-Exon Regime ($\text{CDS} > 1,000\text{ bp}$)` (up from `65.28 pt`).
  - Col 2 (`8%` = `35.04 pt`, `---:`): `Exons ($n$)` (`2,457` = `18.0 pt`, `+17.0 pt` slack).
  - Col 3 (`8%` = `35.04 pt`, `---:`): `Share (%)` (`**81.90%**` = `27.8 pt`, `+7.2 pt` slack).
  - Col 4 (`8%` = `35.04 pt`, `---:`): `LOEUF ($n$)` (`2,204` = `18.0 pt`, `+17.0 pt` slack).
  - Col 5 (`14%` = `61.32 pt`, `:---:`): `Median LOEUF (IQR)` (`(0.472–1.116)` = `44.0 pt`, `+17.3 pt` slack).
  - Col 6 (`38%` = `166.44 pt`, `:---`): `Dominant Gene Families & Flagship Loci` (**`2.55×` wider** than baseline `65.28 pt`; writing `(*MUC4*, *MUC5AC*, *MUC5B*, *MUC12*, *MUC17*, *ACAN*)` eliminates the `+38.25 pt` right-margin spill and wraps naturally in both PDF and HTML).
- **Drop-in `paper.qmd` header (`L419`), Class C cell (`L423`), & caption (`L425`, also curing `Underfull \hbox` badness `2961`):**

```markdown
| Giant-Exon Regime ($\text{CDS} > 1,000\text{ bp}$) | Exons ($n$) | Share (%) | LOEUF ($n$) | Median LOEUF (IQR) | Dominant Gene Families & Flagship Loci |
|:---|---:|---:|---:|:---:|:---|
| **Class A — Regime II** ($I_{\text{seq}}^{\max} < 70\%$, Aperiodic / Desynchronized) | 2,457 | **81.90%** | 2,204 | **0.758** (0.472–1.116) | **6 / 6 giant human collagens** (*COL8A1* $65.0\%$, *COL8A2* $57.8\%$, *COL10A1* $57.2\%$, *COL27A1* $43.9\%$, *COL24A1* $40.0\%$, *COLEC12* $45.6\%$); aperiodic large scaffolds |
| **Class B — Regime III** ($I_{\text{seq}}^{\max} \ge 70\%$, $L_{\text{unit}} > 180\text{ bp}$, $\Lambda_{\text{unit}} > 1$) | 28 | **0.93%** | 26 | **0.765** (0.579–1.018) | *EPPK1* ($L_u=960$, $\Lambda=5.33$), *FLG* ($972$, $5.40$), *UBC* ($228$, $1.27$, LOEUF $0.490$), *AHNAK2* ($474$, $2.63$), *PLEC* Ex 32 ($729$, $4.05$), *MKI67* ($354$, $1.97$), *TTN* Ex 326 ($3,246$, $18.03$, LOEUF $0.479$) |
| **Class C — Regime IV Candidates** ($I_{\text{seq}}^{\max} \ge 70\%$, $L_{\text{unit}} \le 180\text{ bp}$, $\Lambda_{\text{unit}} \le 1$) | 515 | **17.17%** | 462 | **1.165** (0.869–1.490) | **346 ($67.2\%$)** tandem 84-bp $\text{C}_2\text{H}_2$ ZNF arrays; **14** secreted $m=1$ mucins/proteoglycans (*MUC4*, *MUC5AC*, *MUC5B*, *MUC12*, *MUC17*, *ACAN*); **9** post-mitotic epidermal barrier (*HRNR*, *FLG2*); **0 collagens** |

: Exhaustive whole-exome regime classification and gnomAD v4.1 LOEUF constraint across all 3,000 GRCh38 MANE Select v1.4 human coding exons with pure $\text{CDS} > 1,000\text{ bp}$ (in `data/`: `mane_v14_giant_cds_audit.csv`, `mane_v14_high_identity_hits.csv`). Class C short-unit high-identity exons exhibit sharply relaxed loss-of-function constraint compared to Class A desynchronized exons (Mann–Whitney $U = 2.978 \times 10^5$, $p = 7.90 \times 10^{-45}$; Kruskal–Wallis across Classes A–C: $H = 197.79$, $p = 1.12 \times 10^{-43}$). {#tbl-giant-cds-audit tbl-colwidths="[24,8,8,8,14,38]"}
```

---

### 4.4 Drop-in Figure Caption & Matplotlib Code Refinements (`paper.qmd`)

1. **Figure 1 Caption (`paper.qmd` L117):**
```markdown
![Genome-wide human exon length quantization and initiation-zone constraint baseline across 202,265 canonical GRCh38 MANE Select v1.4 exons. (A) $\log_{10}$ exon-length probability density stratified by exon class, highlighting the $110\text{--}185\text{ bp}$ mononucleosome/Okazaki band centered on $147\text{ bp}$ ($42.7\%$ of internal exons vs. $25.3\%$ of $5'$ first and $2.2\%$ of $3'$ last exons; KS and MWU $p < 10^{-300}$). (B) Median and interquartile range (IQR) of internal exon length (left axis, navy) and gnomAD v4.1 LOEUF (right axis, crimson) across four nucleotide distance regimes to the nearest UCSC hg38 CpG initiation zone.](../figures/fig1_structural_error_threshold.png){#fig-genome-baseline width=100%}
```

2. **Figure 2 Caption & Plot Bounds (`paper.qmd` L170, L186–195, L211, L219–220):**
   - `L170`:
     `#| fig-cap: "Live-validated two-scale protection and strand-resolved G-quadruplex suppression across human fibrillar (*COL1A1*, *COL1A2*, *COL3A1*) and single-helix-exon short-chain network (*COL10A1* Exon 3, *COL8A1* Exon 5) collagens (`data/table1_codon_g4_benchmark.csv`). (A) Glycine (`GGN`) synonymous codon usage comparing human exome (Null A) and `CpG`-preserving Markov expectations (Null C) against split 54-bp fibrillar collagens and single-helix-exon network collagens. (B) $10,000$-trial `CpG`-preserving Null C Monte Carlo $Z$-scores for sense-strand ($S \\ge +1.50$) and two-strand ($\\vert S\\vert \\ge 1.50$) G4Hunter stall windows."`
   - `L186–187` & `L195`: Use `"COL10A1 Ex3\n(0 Helix Introns)"` and `"COL8A1 Ex5\n(0 Helix Introns)"` consistently in both `loci` and `col_loci`.
   - `L211`: Change `ax1.set_ylim(0, 114)` $\to$ `ax1.set_ylim(0, 122)` *(eliminates Panel A legend occlusion over `COL3A1`, `COL10A1`, and `COL8A1` `GGG` bars)*.
   - `L219–220`: Change labels to `"Sense Strand ($S \\geq +1.50$)"` and `"Two-Strand ($|S| \\geq 1.50$)"`.

3. **Figure 3 Caption & In-Plot Math (`paper.qmd` L323, L347, L397–399):**
   - `L323`:
     `#| fig-cap: "Live-validated 13-locus phase diagram across Exon-to-Okazaki Length Ratio ($b / L_c$, $L_c = 180\\text{ bp}$) and 180-bp Off-Diagonal DNA Identity ($I_{\\text{seq}}\\%$), from `data/table2_13_loci_phase_diagram.csv` and `data/validation_summary.json`. Marker area scales linearly with population length polymorphism ($\\%$). Dashed grey lines denote physical thresholds $b / L_c = 1.0$ and $I_{\\text{MEPS}} = 70\\%$; dotted arrows trace the three split controls: (1) *TTN* PEVK $\\to$ *TTN* Exon 326, (2) *KRT10* Rod $\\to$ *KRT10* Exon 7 V2 Tail, and (3) Fibrillar *COL1A1* $\\to$ Network *COL10A1*/*COL8A1*."`
   - `L347`: `"FLG Ex3 ($L_u=972$)"`
   - `L397–399`:
     ```python
     ax.text(0.20, 107.5, "Regime I: Sub-Okazaki Buffered\n($b / L_c < 1$; $m \\geq 2$ or High TRC)", fontsize=8.3, color="#1f77b4", fontweight="bold", va="top")
     ax.text(9.5, 33.0, "Regime II: Sequence-Desynchronized\n($I_{\\mathrm{seq}} < 70\\%$ MEPS; Zero Repeat Slip)", fontsize=8.3, color="#117a65", fontweight="bold")
     ax.text(1.35, 107.5, "Regime III/IV: Super-Okazaki High-Identity\n(FLG: $L_{\\mathrm{unit}} > L_c$ | Silks/Tails: $m=1$ + TRC Avoidance)", fontsize=8.3, color="#c0392b", fontweight="bold", va="top")
     ```

4. **Figure 4 Caption (`paper.qmd` L415):**
```markdown
![Pure coding-sequence (CDS) exon length distributions across all 191,797 GRCh38 MANE Select v1.4 coding exons after stripping $5'$ and $3'$ UTRs. Even terminal $5'$ (median $108\text{ bp}$) and $3'$ (median $152\text{ bp}$) coding exons compress sharply below the $180\text{ bp}$ lagging-strand Okazaki limit ($L_c$), leaving single-exon genes (peaking near $\sim 940\text{ bp}$, predominantly GPCRs and histones) as the primary genome-wide exception. Legend sample sizes reflect plotted exons with $\text{CDS} \ge 20\text{ bp}$ ($n = 155,149$ internal, $15,793$ $5'$ first, $16,518$ $3'$ last, and $1,076$ intronless single-exon genes; excluding $2,195$ micro-coding segments $< 20\text{ bp}$ and $1,066$ multi-UTR single-CDS transcripts included in the $191,797$-exon totals).](../figures/fig_mane_cds_quantization_clean.png){#fig-mane-cds-clean width=100%}
```


---

## 5. Wave 4A Final 25-Page Release (`v1.0.1`) Programmatic & Visual Verification Addendum

**Audit Timestamp:** `2026-12-02`  
**Verification Scope:** Complete 25-page content-stream glyph bounding-box, horizontal collision, clickable `/URI` link-annotation, delimiter-balance, raw-path, BibTeX-bijection, and visual page-by-page screenshot audit across the final Reviewer-2-hardened and Zenodo-archived release build.

### 5.1 Final Verified Artifact Hashes & Guardrails (`BOM=False` on All Files)

| File | Size (Bytes) | UTF-8 BOM | SHA256 Digest |
|:---|---:|:---:|:---|
| `manuscript/paper.qmd` | `107,167` | `False` | `a2713c0eb426ac3642fffd76e3a9a564117ba8f838d1bd3a3e6fa42c1934d4ed` |
| `manuscript/paper.pdf` (**25 pages**) | `1,150,836` | `False` | `86af7ab7c408cf1c400a68dcf562922755b3b2709743c0f244e77367d2beee8e` |
| `manuscript/paper.html` | `242,726` | `False` | `150005c090cf24975446f772755d822a71e2283ae2647af5758aa19bb732eaf0` |
| `manuscript/references.bib` (`41` entries) | `14,847` | `False` | `0e36b1bcfdb7b86faea2e51fc9229351b618d7819922ef851448c616c26cde3f` |
| `manuscript/abstract_250w_journal_portal.md` | `1,803` | `False` | `3969d29d3e83f5b6ae8ad38b643669d561613d9a8ffce286cc8ebaa198c92c87` |
| `manuscript/cover_letter_MBE_GenomeResearch.md` | `6,507` | `False` | `5a6470bcb3bcd1e25e637ed0b1729f48e22df815b32c4992b3e322333434367f` |

- **`GEMINI.md` Rule 6 Preflight Verification:** `pdf-engine: lualatex` active, `\usepackage{xurl}` + `\emergencystretch=3em` active, and **`0` raw Unicode math/Greek/degree characters** in `manuscript/paper.qmd`.

### 5.2 Five-Point Mandatory Final Submission Gate Results (`5 / 5 PASS`)

1. **Check 1 — Page 1 Abstract Word Count (`<= 250` Words) — PASS:**
   - `manuscript/paper.qmd` YAML `abstract:` = **`225` words**.
   - `manuscript/abstract_250w_journal_portal.md` = **`239` words**.
   - Rendered Page-1 Abstract on `manuscript/paper.pdf` (`x ∈ [102.38, 511.09] pt`) = **`238` alphanumeric/math-variable words** (excluding `20` standalone TeX `\thickmuskip`-spaced math operator glyphs `=`, `×`, `≥`, `≈`).
2. **Check 2 — `41 / 41` BibTeX & CSL Citation Bijection — PASS:**
   - All **`41 / 41`** BibTeX entries and DOIs in `manuscript/references.bib` resolve across `manuscript/paper.pdf` Pages 22–25 (`Missing in PDF Refs = []`; Prockop et al. 1989 DOI `10.1002/ajmg.1320340112` verified intact on Page 24) and **`41 / 41`** `csl-entry` blocks resolve in `manuscript/paper.html` (`43` total `https://doi.org/` links = `41` bibliography DOIs + `2` Zenodo DOIs).
   - **`0`** unresolved `?`, `??`, `(?)`, `[?]`, or `?@` citation/cross-reference placeholders in `paper.pdf` or `paper.html`.
3. **Check 3 — Zero Raw Repository File Paths in Prose & Captions — PASS:**
   - **`0`** raw `data/`, `scripts/`, `results/`, `figures/`, `.csv`, `.py`, `.tsv`, or `.qmd` tokens anywhere in Sections 1–8 or figure/table captions of `manuscript/paper.pdf` (`Pages 1–21`) or `manuscript/paper.html` prior to `# Data and Code Availability` (`PDF = []`, `HTML = []`).
4. **Check 4 — Full 25-Page Glyph Bounding-Box, Table Delimiter, & Visual Typography Audit — PASS:**
   - **Total Glyph Spans Audited:** `19,350` spans across **`25 / 25` pages**.
   - **Margin Spills (`< 70.50 pt` or `> 542.00 pt` vs. `[72.00, 540.00] pt` 1-inch US Letter text block):** **`0` spills across all 25 pages** (`global x_min = 70.83 pt`, `global x_max = 541.95 pt`, max right optical protrusion `+1.95 pt = 0.027 in`).
   - **Horizontal Glyph Collisions (`overlap > 1.80 pt`):** **`0` collisions across all 25 pages** (including Page 8 `@tbl-codon-benchmark` [`tbl-colwidths="[24,11,11,10,10,10,12,12]"`], Pages 13–14 `@tbl-13-locus-benchmark` [`tbl-colwidths="[4,15,11,8,10,12,14,12,14]"` with unbreakable `\mbox` grouping on `(M=3, m=2` $\alpha 1)$ and `(M, m)`], Page 16 7-column `@tbl-giant-cds-audit` [`tbl-colwidths="[21,7,7,7,12,12,34]"`], and Pages 21–22 `# Data and Code Availability`).
   - **Table 2 Delimiter Balance:** **`62 / 62`** `(`–`)` and **`7 / 7`** `[`–`]` on Page 13 (`75 / 75` `(`–`)` and `7 / 7` `[`–`]` including the Page 14 continuation header and Rows 12–13; `100%` LIFO stack-balanced).
   - **Visual Figure Inspection (`300 DPI` on Rendered PDF Pages):** Figure 1 (Page 6), Figure 2 (Page 9, `Exact CpG Null C2`), Figure 3 (Page 14, including `TTN Ex326 C-zone` super-repeat marker), and Figure 4 (Page 15, `log_10` subscript & explicit `CDS >= 20 bp` sample-size note) render with crisp typography and zero clipped outer labels, titles, or legends.
5. **Check 5 — Clickable PDF `/Subtype /Link` `/URI` Annotations & Glyph Text Presence — PASS:**
   - **`46`** unique clickable `/URI` link annotations verified in `manuscript/paper.pdf` (`41` bibliography DOIs + `5` header/repository/archive links), with both `clickable_/URI = True` and `glyph_text = True` confirmed for:
     - `https://orcid.org/0009-0001-3700-2056` (Page 1 author block)
     - `mailto:desaimanas12@gmail.com` / `desaimanas12@gmail.com` (Page 1 author block)
     - `https://github.com/desaimanas12/structural-error-threshold` (Page 21 `Data and Code Availability`)
     - `https://doi.org/10.5281/zenodo.24742797` (Page 21 Zenodo Concept DOI)
     - `https://doi.org/10.5281/zenodo.24742798` (Page 21 Zenodo `v1.0.0` Release DOI)
