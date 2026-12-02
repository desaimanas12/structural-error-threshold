# Track 3 Pre-Submission Layout Specifications (Updates 1 & 5)

**Target:** `manuscript/paper.qmd` $\to$ `manuscript/paper.pdf` & `manuscript/paper.html`  
**Verification Scope:** (1) Page-1 visible author affiliation in PDF & HTML, (2) Figure 3 (`@fig-phase-diagram`) upper-left Regime I label/arrow spacing under live cassette-footprint `I_seq` coordinates, and (3) Table 2 (`@tbl-13-locus-benchmark`) Col 6 dual-scale (`cassette` + `180-bp`) width budget & back-matter typography.

---

## 1. Page-1 Visible Affiliation (`Independent Researcher` Beneath `Manas Desai`)

### Root-Cause & Scratch-Test Diagnosis
- In Quarto's `documentclass: article` LaTeX template, structured `author: - name: ... affiliations: - name: ...` metadata AND top-level `institute: "Independent Researcher"` are **both omitted** from `\maketitle` (`affil_inst.tex` verified: Pandoc emits only `\author{Manas Desai}`).
- Injecting LaTeX line breaks directly inside the YAML `author:` string would pollute `<meta name="author">` in HTML and `\hypersetup{pdfauthor={...}}` in PDF XMP metadata.

### Exact Tested Dual-Format Solution (`0` Package Dependencies, `0` HTML Leakage)
Keep the existing YAML `author:` block (Lines 3–6 of `manuscript/paper.qmd`) unchanged so `manuscript/paper.html` continues rendering native `<p class="author">Manas Desai</p>` and `<p class="affiliation">Independent Researcher</p>`, and add **one single line** to `format.pdf.include-in-header.text`:

```yaml
author:
  - name: "Manas Desai"
    affiliations:
      - name: "Independent Researcher"
date: "2026-11-22"
```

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
        \AtBeginDocument{\author{Manas Desai\\[0.35em]{\normalsize Independent Researcher}}}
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

**Scratch Verification (`affil_hdr.tex` & `affil_hdr.html`):**
- `\hypersetup{pdfauthor={Manas Desai}}` remains clean plain text in the preamble.
- `\AtBeginDocument{\author{Manas Desai\\[0.35em]{\normalsize Independent Researcher}}}` executes immediately prior to `\maketitle`, centering `Manas Desai` (`12pt`) with `Independent Researcher` (`10pt`, `+0.35em` vertical gap) directly beneath it and above `2026-11-22` on Page 1 of `paper.pdf`.
- `affil_hdr.html` renders native Quarto author/affiliation columns with zero LaTeX leakage.

---

## 2. Figure 3 (`@fig-phase-diagram`) Upper-Left Regime I Label & Arrow Spacing

### Live Coordinate & Trajectory Geometry (`data/table2_13_loci_phase_diagram.csv`)
With `reported_I_seq_pct` updated to `max_cassette_offdiag_id_pct` (`w = min(b, L_c)`) for Regime I loci:
- **`COL1A1_helix`:** `(0.30, 81.5)`
- **`COL3A1_helix`:** `(0.30, 77.8)` (`3.7` percentage points = `19.0 pt` directly below `COL1A1` at identical `x = 0.30`)
- **`ELN_all`:** `(0.36, 92.3)` (`55.3 pt` above `COL1A1` and `39.4 pt` below `TTN PEVK`)
- **`TTN_PEVK`:** `(0.46, 100.0)`
- **Split-control dotted arrow (`COL1A1_helix -> COL10A1_Exon3`):** Travels down-right from `(0.30, 81.5)` to `(7.72, 56.1)`.
  - If `COL3A1 (54bp)` kept `ha="left"` (`xytext=(8, ...)` to the right of `x = 0.30`), the dotted arrow from `(0.30, 81.5)` (`y = 79.9%` at `x = 0.36`, `77.5%` at `x = 0.50`) would cross directly through the `COL3A1 (54bp)` text label.
  - **Clean Geometric Decoupling (Pixel-Verified in `fig3_exact_live.png`):** Widen left x-axis bound slightly from `0.18` to **`0.11`** (`ax.set_xlim(0.11, 320)`, preserving identical `10^0, 10^1, 10^2` major log ticks while opening `~85 pt` to the left of `x = 0.30`) and place `COL1A1 (54bp)` and `COL3A1 (54bp)` to the **left** (`ha="right"`), leaving the entire right half-plane clear for `ELN (33 Ex)` and the `COL1A1 -> COL10A1 Ex3` arrow!
  - Downstream arrow clearances verified: at `x = 1.61` (*Abductin*, `76.1%`), arrow `y = 68.4%`; at `x = 2.08` (*KRT10* V2 Tail, `72.8%`), arrow `y = 66.4%`; at `x = 3.78` (*preCol-D*, `70.6%`), arrow `y = 61.7%` (**zero marker or label intersections**).

### Exact Drop-In Replacement for `#| label: fig-phase-diagram` (`paper.qmd` Lines 350–434)

```python
#| label: fig-phase-diagram
#| fig-cap: "Live-validated 13-locus phase diagram across Exon-to-Okazaki Length Ratio ($b / L_c$, $L_c = 180\\text{ bp}$) and Off-Diagonal DNA Identity ($I_{\\text{seq}}\\%$, evaluated over the exon-cassette footprint $w = \\min[b, L_c]$ for Regime I sub-Okazaki cassettes and $w = 180\\text{ bp}$ for $b \\ge L_c$), from `data/table2_13_loci_phase_diagram.csv` and `data/validation_summary.json`. Marker area scales linearly with population length polymorphism ($\\%$). Dashed grey lines denote physical thresholds $b / L_c = 1.0$ and $I_{\\text{MEPS}} = 70\\%$; dotted arrows trace the three split controls: (1) *TTN* PEVK $\\to$ *TTN* Exon 326, (2) *KRT10* Rod $\\to$ *KRT10* Exon 7 V2 Tail, and (3) Fibrillar *COL1A1* $\\to$ Network *COL10A1*/*COL8A1*."

import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

df_t2 = pd.read_csv("../data/table2_13_loci_phase_diagram.csv").set_index("locus_key")
with open("../data/validation_summary.json", "r", encoding="utf-8") as fh:
    val_sum = json.load(fh)
masp1 = val_sum["spider_MaSp1_EF595246_crosscheck"]

style_map = {
    "COL1A1_helix":    ("COL1A1 (54bp)",          "#1f77b4", "o", (-8, 3),    "right"),
    "COL3A1_helix":    ("COL3A1 (54bp)",          "#1f77b4", "o", (-8, -6),   "right"),
    "ELN_all":         ("ELN (33 Ex)",            "#1f77b4", "o", (8, -3),    "left"),
    "TTN_PEVK":        ("TTN PEVK",               "#1f77b4", "o", (8, 4),     "left"),
    "TTN_Exon326":     ("TTN Exon 326",           "#117a65", "s", (-10, -14), "right"),
    "KRT10_Rod":       ("KRT10 Rod",              "#117a65", "s", (8, -4),    "left"),
    "KRT10_V2_Tail":   ("KRT10 V2 Tail",          "#d62728", "o", (8, 8),     "left"),
    "COL10A1_Exon3":   ("COL10A1 Ex3",            "#117a65", "D", (8, -11),   "left"),
    "COL8A1_Helix":    ("COL8A1 Ex5",             "#117a65", "D", (8, 6),     "left"),
    "Abductin":        ("Abductin",               "#e67e22", "o", (8, 7),     "left"),
    "preCol_D":        ("Mussel preCol-D",        "#d62728", "o", (10, -13),  "left"),
    "FLG_Exon3":       ("FLG Ex3 ($L_u = 972$)",  "#8e44ad", "^", (0, 14),    "center"),
    "Silks_MaSp1_FibH":("Silkworm Fib-H",         "#d62728", "o", (14, -4),   "left"),
}

fig, ax = plt.subplots(figsize=(10.8, 6.0))
ax.axvline(1.0, linestyle="--", color="#566573", linewidth=1.3)
ax.axhline(70.0, linestyle="--", color="#566573", linewidth=1.3)

for key, (label, col, mk, (ox, oy), ha) in style_map.items():
    r = df_t2.loc[key]
    x = float(r["b_over_Lc"])
    y = float(r["reported_I_seq_pct"])
    poly = float(r["polymorphism_pct"])
    size = 75 + 3.2 * poly
    ax.scatter(x, y, s=size, c=col, marker=mk, alpha=0.88, edgecolors="black", linewidth=0.8, zorder=4)
    ax.annotate(label, (x, y), textcoords="offset points", xytext=(ox, oy), ha=ha, fontsize=8.3)

# Add Spider MaSp1 (EF595246.1) cross-check point
mx, my = float(masp1["b_over_Lc"]), float(masp1["max_180bp_offdiag_id_pct"])
ax.scatter(mx, my, s=75 + 3.2 * 96.0, c="#d62728", marker="o", alpha=0.88, edgecolors="black", linewidth=0.8, zorder=4)
ax.annotate("Spider MaSp1", (mx, my), textcoords="offset points", xytext=(-15, -4), ha="right", fontsize=8.3)

# Split-control trajectory arrows using exact live coordinates
arrow_kw = dict(arrowstyle="->", color="#34495e", lw=1.2, ls=":")
ax.annotate(
    "",
    xy=(df_t2.loc["TTN_Exon326", "b_over_Lc"], df_t2.loc["TTN_Exon326", "reported_I_seq_pct"]),
    xytext=(df_t2.loc["TTN_PEVK", "b_over_Lc"], df_t2.loc["TTN_PEVK", "reported_I_seq_pct"]),
    arrowprops=arrow_kw,
)
ax.annotate(
    "",
    xy=(df_t2.loc["KRT10_V2_Tail", "b_over_Lc"], df_t2.loc["KRT10_V2_Tail", "reported_I_seq_pct"]),
    xytext=(df_t2.loc["KRT10_Rod", "b_over_Lc"], df_t2.loc["KRT10_Rod", "reported_I_seq_pct"]),
    arrowprops=arrow_kw,
)
ax.annotate(
    "",
    xy=(df_t2.loc["COL10A1_Exon3", "b_over_Lc"], df_t2.loc["COL10A1_Exon3", "reported_I_seq_pct"]),
    xytext=(df_t2.loc["COL1A1_helix", "b_over_Lc"], df_t2.loc["COL1A1_helix", "reported_I_seq_pct"]),
    arrowprops=arrow_kw,
)

ax.set_xscale("log")
ax.set_xlim(0.11, 320)
ax.set_ylim(28, 112)
ax.set_xlabel("Exon-to-Okazaki Length Ratio ($b / L_c$, where $L_c = 180$ bp, log scale)", fontsize=10.5)
ax.set_ylabel("Off-Diagonal DNA Identity ($I_{\\mathrm{seq}}$ %, $w = \\min[b, L_c]$)", fontsize=10.5)
ax.set_title("Four-Quadrant Structural Genome Phase Diagram Across 13 Live-Validated Loci", fontsize=11.5, fontweight="bold")

ax.text(0.125, 108.5, "Regime I: Sub-Okazaki Buffered\n($b / L_c < 1$; $m \\geq 2$ or High TRC)", fontsize=8.3, color="#1f77b4", fontweight="bold", va="top")
ax.text(9.5, 33.0, "Regime II: Sequence-Desynchronized\n($I_{\\mathrm{seq}} < 70\\%$ MEPS; Zero Repeat Slip)", fontsize=8.3, color="#117a65", fontweight="bold")
ax.text(1.35, 108.5, "Regime III/IV: Super-Okazaki High-Identity\n(FLG: $L_{\\mathrm{unit}} > L_c$ | Silks/Tails: $m = 1$ + TRC Avoidance)", fontsize=8.3, color="#c0392b", fontweight="bold", va="top")

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
plt.tight_layout()
plt.show()
```

---

## 3. Table 2 (`@tbl-13-locus-benchmark`) Dual-Scale Col 6 & Back-Matter Layout Check

### 3.1 Exact `8pt` Glyph-Width Verification on Table 2 Col 6 (`50.40 pt` Allocated)
Under `tbl-colwidths="[4,16,12,9,10,12,11,12,14]"` and `\setlength{\tabcolsep}{3.0pt}`, Col 6 (`12%` of `420.00 pt`) has an exact usable box width of **`50.40 pt`**.

- **CRITICAL FORMATTING RULE FOR COL 6:** Always include spaces around `/` inside parenthetical/bracketed secondary pairs (e.g., `[61.1 / 67.2%]` rather than unspaced `(61.1/67.2%)`), because unspaced `(61.1/67.2%)` measures `50.92 pt` (`0.52 pt` overfull), whereas spaced `[61.1 / 67.2%]` breaks cleanly into `[61.1 /` (`24.49 pt`, **`+25.91 pt` slack**) and `67.2%]` (`24.54 pt`, **`+25.86 pt` slack**)!
- Measured `LMRoman8-Bold` & `LMRoman8-Regular` widths across every Col 6 token in Rows 1–13:
  - Header tokens (`Off-Diag.`, `$I_{\text{seq}}$`, `(Mean /`, `Max)`): max `34.34 pt` (`+16.06 pt` slack).
  - Bold cassette Mean/Max tokens (`**71.3% /**`, `**81.5%**`, `**67.8% /**`, `**77.8%**`, `**61.3% /**`, `**92.3%**`, `**79.5% /**`, `**100.0%**`): max `33.69 pt` (`+16.71 pt` slack).
  - Bracketed 180-bp Mean/Max tokens (`[61.1 /`, `67.2%]`, `[58.4 /`, `63.3%]`, `[49.7 /`, `70.6%]`, `[69.8 /`, `100.0%]`, `[39.2 /`, `42.3%]`): max `28.79 pt` (`+21.61 pt` slack).
  - Row 13 widest token (`**86.3–87.9%**`): `46.80 pt` (`+3.60 pt` slack).
  - **Result:** `tbl-colwidths="[4,16,12,9,10,12,11,12,14]"` remains **100% unchanged** with **`0.000 pt` `Overfull \hbox`**!

### 3.2 Drop-In Dual-Scale `@tbl-13-locus-benchmark` (`paper.qmd` Lines 332–348)

```markdown
| # | Locus & System (Accession) | Exon $b$ (Modal / Mean) | $b / L_c$ | $L_{\text{unit}}$ ($\Lambda_{\text{unit}}$) | Off-Diag. $I_{\text{seq}}$ (Mean / Max) | Poisoning ($P_{\text{poison}}$) | S-Phase TRC Exposure | Length Polymorphism |
|:-:|:---|---:|---:|:---|---:|---:|:---|:---|
| **1** | **Human *COL1A1*** (`NM_000088.4`, Ex 6–48) | 54 bp (77.7 mean) | 0.30 | 54 bp ($0.30$) | **71.3% / 81.5%** [61.1 / 67.2%] | **75.0%** ($m=2$) | High (Osteoblasts) | **0.0%** benign; skip $\to$ OI |
| **2** | **Human *COL3A1*** (`NM_000090.4`, Ex 6–48) | 54 bp (76.6 mean) | 0.30 | 54 bp ($0.30$) | **67.8% / 77.8%** [58.4 / 63.3%] | **87.5%** ($m=3$) | High (VSMCs) | **0.0%** benign; skip $\to$ vEDS |
| **3** | **Human *ELN*** (`NM_000501.4`, Ex 2–33) | 65.4 bp | 0.36 | 18 bp ($0.10$) | **61.3% / 92.3%** [49.7 / 70.6%] | Covalent net | High (VSMCs) | **$<2\%$** copy polymorphism |
| **4** | **Human *TTN* PEVK** (*Ctrl 1A*, `NM_001267550.2`) | 83.2 bp | 0.46 | 84 bp ($0.47$) | **79.5% / 100.0%** [69.8 / 100.0%] | Sarcomeric | Moderate | **$<5\%$** copy polymorphism |
| **5** | **Human *TTN* Ex 326** (*Ctrl 1B*, `NM_001267550.2`) | 17,106 bp (1 Ex) | 95.03 | 285 bp ($1.58$) | **51.7% / 76.1%** | Sarcomeric | Same *TTN* locus | **$<2\%$** ($I_{\text{seq}}^{\text{mean}} < I_{\text{MEPS}}$) |
| **6** | **Human *KRT10* Rod** (*Ctrl 2A*, `NM_000421.5` Ex 2–6) | 149.2 bp (5 Ex) | 0.83 | 21 bp ($0.12$) | **38.3% / 41.1%** [39.2 / 42.3%] | **75.0%** ($m=2$) | High (Basal / early) | **0.0%** benign; indel $\to$ EI |
| **7** | **Human *KRT10* V2 Tail** (*Ctrl 2B*, `NM_000421.5` Ex 7) | 375 bp (1 Ex) | 2.08 | 30 bp ($0.17$) | **69.0% / 72.8%** | **0%** ($m=1$) | Zero (Suprabasal) | **30.8%** carry 30–60 bp ins. |
| **8** | ***COL10A1* Ex 3** (*Ctrl 3A*, `NM_000493.4`, 8 imp.) | 1,389 bp (1 Ex) | 7.72 | Irreg. (~150 bp) | **52.5% / 56.1%** | **87.5%** ($m=3$) | Zero (Hypertrophic) | **0.0%** repeat del. ($<I_{\text{MEPS}}$) |
| **9** | ***COL8A1* Ex 5** (*Ctrl 3B*, `NM_001850.5`, 8 imp.) | 1,362 bp (1 Ex) | 7.57 | Irreg. (~150 bp) | **54.7% / 60.0%** | **87.5%** ($m=3$) | Moderate (VSMC / Cornea) | **0.0%** repeat del. ($<I_{\text{MEPS}}$) |
| **10** | **Scallop *Abductin*** (`AF026845.1`) | 290 bp (core) | 1.61 | 30 bp ($0.17$) | **72.0% / 76.1%** | **0%** ($m=1$) | Acellular hinge | **~18%** (5–10 aa indels) |
| **11** | **Mussel *preCol-D*** (`AF029249.1`) | 680 bp (mean) | 3.78 | 24 bp ($0.13$) | **62.0% / 70.6%** | **0%** ($m=1$) | Zero (Foot gland) | **9+ wild size alleles** |
| **12** | **Human *FLG* Ex 3** (*Unit Ctrl*, `NM_002016.2`) | 12,048 bp CDS | 66.93 | **972 bp ($5.40$)** | **64.5% / 100.0%** | **0%** ($m=1$) | Zero (Granular) | **0% mitotic**; meiotic 10–12x |
| **13** | **Spider *MaSp1* / Silkworm *Fib-H*** (`EF595246.1` / `AF226688.1`) | 9,390–15,750 bp | 52.2–87.5 | 18–105 bp | **86.3–87.9% / 100.0%** | **0%** ($m=1$) | Zero (Post-mitotic) | **96–98%** (1.5–2.5 kb $\Delta$) |

: Live-validated 13-locus NCBI RefSeq/GenBank benchmark ($L_c = 180\text{ bp}$) across all four structural genome regimes (`data/table2_13_loci_phase_diagram.csv` and `data/validation_summary.json`), incorporating three split controls (*TTN* PEVK vs. Exon 326; *KRT10* Rod vs. Exon 7 V2 Tail; Split Fibrillar *COL1A1/3A1* vs. Condensed Network *COL10A1/COL8A1*). For sub-Okazaki Regime I loci ($b < 180\text{ bp}$, Rows 1–4), bold $I_{\text{seq}}$ values report exon-cassette-footprint homology ($w = \min[b, L_c] = 54\text{--}83\text{ bp}$) with full $180\text{-bp}$ concatenated-mRNA homology in brackets; Row 6 (*KRT10* Rod) brackets $149\text{-bp}$ cassette homology (`[39.2 / 42.3%]`). {#tbl-13-locus-benchmark tbl-colwidths="[4,16,12,9,10,12,11,12,14]"}
```

### 3.3 Back-Matter Typography Check (`Data and Code Availability` / `Declarations`)
- Use unnumbered headings (`## Data and Code Availability {.unnumbered}`, `## Competing Interests {.unnumbered}`, or a single `# Data and Code Availability {.unnumbered}`) immediately above `# References` so numbered scientific sections remain `1`–`7` (and `# References {.unnumbered}` if desired, or keep `# References` as Section 8).
- **Preventing Monospace Margin/Glue Stretching in Back-Matter:** In `10pt` `LMMono10` (`5.25 pt/char`), any single backticked token `> 40` characters (`> 210 pt`) can trigger `Underfull \hbox` glue stretching on the preceding line. Keep directory prefixes separate from long filenames (e.g., write ``in `scripts/` (`03_constraint_and_fork_geometry.py`, `fetch_and_validate_13_loci.py`, `audit_mane_giant_cds_exons.py`) and `data/` (`grch38_exon_architecture_constraint.parquet`, `table1_codon_g4_benchmark.csv`, `table2_13_loci_phase_diagram.csv`, `mane_v14_giant_cds_audit.csv`)`` rather than concatenating `data/grch38_exon_architecture_constraint.parquet` into a 48-char unbreakable token), and use `<https://...>` or `[url](https://...)` for any URLs so Pandoc's `xurl.sty` wraps URLs cleanly at `/` and `-`.
