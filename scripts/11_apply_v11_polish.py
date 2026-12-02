#!/usr/bin/env python3
"""
11_apply_v11_polish.py
======================
Deterministic v1.1.0 manuscript and portal-abstract polish + Unicode preflight gate:
  1. Replaces `\\usepackage{url}` (+ conditional `xurl`) with unconditional `\\usepackage{xurl}`
     in YAML `include-in-header` so long DOIs (Patthy 1985, Upholt & Sandell 1986) wrap cleanly.
  2. Synchronizes the Page 1 Abstract (`<= 248` words, balanced parentheses) and
     `manuscript/abstract_250w_journal_portal.md`, ending with `yielding five falsifiable design principles.`
  3. Retitles Section 2 and Section 7 and updates `compiler` phrasing to `sequence-design principles`.
  4. Concisely inserts the exact empirical statistics from `results/uniprot_germline_and_continuous_audit.md`
     into Sections 6.1, 6.2, and 8.5 (continuous threshold-free regressions, blind UniProt `Coiled coil`
     vs. `Disordered` domain validation, human mitotic `Spermatogonia` nCPM alongside U-2 OS `FUCCI`,
     and the continuous ~150-230 bp Okazaki transition zone).
  5. Fixes Table 2 Row 4 `\\mbox{[69.8/100.0\\%]}`, merges duplicate `(Phipson and Smyth 2010)` in Section 3.2,
     closes `MOEUF` [`mis.oe_ci.upper`] in Section 8.1, and updates `./data/raw`, `./data/raw_v11`,
     `scripts/10_uniprot_germline_and_continuous_audit.py`, and `release v1.1.0` in `Data and Code Availability`.
  6. Enforces UTF-8 without BOM (`encoding="utf-8"`) and runs the mandatory LuaLaTeX Unicode preflight check.
"""

from __future__ import annotations

import re
from pathlib import Path

WORKSPACE = Path(__file__).resolve().parent.parent
QMD_PATH = WORKSPACE / "manuscript" / "paper.qmd"
PORTAL_ABS_PATH = WORKSPACE / "manuscript" / "abstract_250w_journal_portal.md"


def replace_exact_once(text: str, old: str, new: str, label: str) -> str:
    cnt = text.count(old)
    if cnt != 1:
        raise RuntimeError(f"[{label}] Expected exactly 1 match, found {cnt}:\n  OLD={old!r}")
    return text.replace(old, new, 1)


def verify_balanced_delimiters(text: str, label: str) -> None:
    # Strip math arrows like -> before checking () and []
    pairs = {")": "(", "]": "["}
    stack: list[str] = []
    for idx, ch in enumerate(text):
        if ch in ("(", "["):
            stack.append(ch)
        elif ch in pairs:
            if not stack or stack[-1] != pairs[ch]:
                snippet = text[max(0, idx - 30) : idx + 30]
                raise AssertionError(f"[{label}] Unbalanced '{ch}' at pos {idx}: {snippet!r}")
            stack.pop()
    if stack:
        raise AssertionError(f"[{label}] Unclosed delimiters remaining on stack: {stack}")


def main() -> None:
    raw_bytes = QMD_PATH.read_bytes()
    assert not raw_bytes.startswith(b"\xef\xbb\xbf"), "Input paper.qmd has UTF-8 BOM"
    qmd = raw_bytes.decode("utf-8").replace("\r\n", "\n")

    # 1. YAML header-includes: unconditional \usepackage{xurl} + verify pdf-engine: lualatex
    assert "pdf-engine: lualatex" in qmd, "Mandatory pdf-engine: lualatex missing from paper.qmd"
    qmd = replace_exact_once(
        qmd,
        "        \\usepackage{url}\n        \\IfFileExists{xurl.sty}{\\usepackage{xurl}}{}\n",
        "        \\usepackage{xurl}\n",
        "yaml_xurl",
    )

    # 2. Page 1 Abstract: verified closed ')' after -3.69 and falsifiable design principles ending
    qmd = replace_exact_once(
        qmd,
        "($Z_{\\text{sense}}=-3.13\\text{ to }{-3.69}$),",
        "($Z_{\\text{sense}}=-3.13\\text{ to }-3.69$),",
        "abstract_zsense_paren",
    )
    qmd = replace_exact_once(
        qmd,
        "yielding five compiler rules.\n",
        "yielding five falsifiable design principles.\n",
        "abstract_ending",
    )

    # 3. Retitle Section 2 and Section 7 + update compiler phrasing to sequence-design principles
    qmd = replace_exact_once(
        qmd,
        "# Mathematical Formulation of the Structural Error Threshold\n",
        "# Analytical Scaling Framework and Regime Classifier for the Structural Error Threshold\n",
        "sec2_title",
    )
    qmd = replace_exact_once(
        qmd,
        "# Discussion & Synthetic Biology Compiler Rules\n",
        "# Discussion: Evolutionary Implications and Testable Design Principles for Repetitive Coding Sequences\n",
        "sec7_title",
    )
    qmd = replace_exact_once(
        qmd,
        "yield **five testable computational bioengineering compiler predictions** for stably integrating repetitive biomaterials into dividing chromosomes",
        "yield **five testable sequence-design principles** for stably integrating repetitive biomaterials into dividing chromosomes",
        "sec7_lead_principles",
    )
    qmd = replace_exact_once(
        qmd,
        "First, @tang2016codon and non-repetitive part compilers [@hossain2020automated] established proof-of-concept for Compiler Rule 2 during *in vitro* oligonucleotide assembly and bacterial cloning; Rules 1 and 3–5 extend sequence desynchronization into a complete eukaryotic chromosome-engineering grammar for $50\\text{--}100+$ mitotic generations.",
        "First, @tang2016codon and automated non-repetitive sequence-design algorithms [@hossain2020automated] established proof-of-concept for Principle 2 during *in vitro* oligonucleotide assembly and bacterial cloning; Principles 1 and 3–5 extend sequence desynchronization into a multi-scale eukaryotic sequence-design framework for $50\\text{--}100+$ mitotic generations.",
        "sec7_para_principles",
    )
    qmd = replace_exact_once(
        qmd,
        "Third, each of these five compiler rules is directly falsifiable in a prospective **mitotic generational stability assay**: integrating matched repetitive constructs—contrasting native unbuffered arrays against designs compiled under Rules 1–5",
        "Third, each of these five sequence-design principles is directly falsifiable in a prospective **mitotic generational stability assay**: integrating matched repetitive constructs—contrasting native unbuffered arrays against sequences engineered under Principles 1–5",
        "sec7_assay_principles",
    )

    # 4. Merge duplicate (Phipson and Smyth 2010) citation in Section 3.2
    qmd = replace_exact_once(
        qmd,
        "achieving **$Z_{\\text{sense}} = -3.13, -3.36, \\text{ and }-3.69$** [@phipson2010permutation] (Phipson–Smyth empirical $p_{\\text{emp}} = 1.0 \\times 10^{-4}\\text{ to }5.0 \\times 10^{-4}$ [$0/10,000$ shuffles in *COL1A1* and *COL3A1*, $4/10,000$ in *COL1A2*];",
        "achieving **$Z_{\\text{sense}} = -3.13, -3.36, \\text{ and }-3.69$** (empirical $p_{\\text{emp}} = 1.0 \\times 10^{-4}\\text{ to }5.0 \\times 10^{-4}$ [@phipson2010permutation]; $0/10,000$ shuffles in *COL1A1* and *COL3A1*, $4/10,000$ in *COL1A2*;",
        "sec32_phipson_dedup",
    )

    # 5. Table 2 Row 4 compact \mbox{[69.8/100.0\%]}
    qmd = replace_exact_once(
        qmd,
        "**79.5% / 100.0%** \\mbox{[69.8 / 100.0\\%]}",
        "**79.5% / 100.0%** \\mbox{[69.8/100.0\\%]}",
        "table2_row4_mbox",
    )

    # 6. Insert empirical audit statistics into Sections 6.1, 6.2, Figure 6 caption, and Section 8.5
    qmd = replace_exact_once(
        qmd,
        "ensuring the `4 / 28` versus `0 / 515` ($p = 5.72 \\times 10^{-6}$) contrast is completely independent of expression binning.\n",
        "ensuring the `4 / 28` versus `0 / 515` ($p = 5.72 \\times 10^{-6}$) contrast is completely independent of expression binning. A pre-specified blind automated cross-check mapping exact giant-exon CDS peptides onto reviewed UniProtKB/Swiss-Prot canonical entries ($28/28$ Class B and $513/515$ Class C mapped; Section 8.5)—calling blind $M \\ge 2$ strictly from multimeric `SUBUNIT` annotations, $\\ge 25\\%$ exon residue overlap with `Coiled coil` or rod/triple-helical features, and $< 50\\%$ `Disordered` overlap—independently confirms **`0 / 513` ($0.0\\%$) Class C exons** ($0/167$ non-ZNF) versus **`2 / 28` ($7.1\\%$) Class B exons** (*DSP*, *PLEC* Exon 31; Fisher $p = 2.59 \\times 10^{-3}$; $3/28$ including `self-associates` *CENPF*; naive whole-protein `SUBUNIT` multimer $7/28$ [$25.0\\%$] vs. $30/513$ [$5.8\\%$], $\\text{OR} = 5.37$, $p = 1.62 \\times 10^{-3}$), with non-ZNF Class C exons strongly enriched for `Disordered` regions (median $62.7\\%$ vs. $15.8\\%$ in Class B, Mann–Whitney $p = 4.50 \\times 10^{-7}$; `Coiled coil`/rod overlap $p = 0.0212$).\n",
        "sec61_uniprot_blind",
    )

    qmd = replace_exact_once(
        qmd,
        "while the empirical `LOEUF` inflection along $L_{\\text{unit}}$ localizes across the $175\\text{--}240\\text{ bp}$ eukaryotic Okazaki boundary: Class B versus Class C separation peaks at $(150\\text{--}180\\text{ bp}, 65\\%\\text{--}70\\%)$ ($p = 6.75 \\times 10^{-6}\\text{ to }1.63 \\times 10^{-3}$) and vanishes when $I_{\\text{MEPS}} \\ge 75\\%$ ($p = 0.644$) or $L_c = 250\\text{ bp}$ ($p = 0.454$).\n",
        "confirming that $L_c \\approx 180\\text{ bp}$ represents the midpoint of a continuous $\\sim 150\\text{--}230\\text{ bp}$ lagging-strand transition zone rather than a discontinuous step (Class B vs. Class C separation peaks at $150\\text{--}180\\text{ bp}$ and $65\\%\\text{--}70\\%$, $p = 6.75 \\times 10^{-6}\\text{ to }1.63 \\times 10^{-3}$, and attenuates at $I_{\\text{MEPS}} \\ge 75\\%$, $p = 0.644$, or $L_c = 250\\text{ bp}$, $p = 0.454$). Crucially, threshold-free continuous analyses across all $3,000$ giant exons without Heaviside binning confirm that continuous $I_{\\text{seq}}^{\\max}$ independently predicts relaxed constraint (`lof.oe` Spearman $\\rho = +0.133$, $p = 4.30 \\times 10^{-12}$; `LOEUF` $\\rho = +0.178$, $p = 1.20 \\times 10^{-20}$; `HC3`-robust multivariable OLS controlling for $\\log_{10}[\\text{CDS}]$ and ZNF status: `lof.oe` $\\beta/\\text{SD} = +0.0814$, $p = 4.92 \\times 10^{-13}$ and `LOEUF` $\\beta/\\text{SD} = +0.145$, $p = 4.01 \\times 10^{-28}$; non-ZNF $n = 2,276$: `lof.oe` $p = 4.57 \\times 10^{-5}$, `LOEUF` $p = 5.39 \\times 10^{-13}$; within periodic exons [$n = 488$], linear $\\log_{10}[L_{\\text{unit}}]$ slope against SNV-calibrated `LOEUF` is flat [$p = 0.240$] because $94.7\\%$ sit at $\\le 180\\text{ bp}$, contrasting with its steep suppression of long-read VNTR slippage below).\n",
        "sec61_continuous_transition",
    )

    qmd = replace_exact_once(
        qmd,
        "demonstrating why short-read constraint maps capture selective tolerance (`lof.oe`) while long reads are required to observe $\\mu_{\\text{struct}}$ directly.\n",
        "demonstrating why short-read constraint maps capture selective tolerance (`lof.oe`) while long reads are required to observe $\\mu_{\\text{struct}}$ directly. Threshold-free continuous models across all $3,000$ giant exons likewise confirm that $I_{\\text{seq}}^{\\max}$ predicts both `HPRC256` ($\\rho = +0.189$, $p = 1.61 \\times 10^{-25}$; multivariable logistic controlling for $\\log_{10}[\\text{CDS}]$ and ZNF: $\\text{OR/SD} = 5.19$, $p = 3.77 \\times 10^{-35}$) and long-read catalog VNTR polymorphism ($\\rho = +0.416$, $p = 4.24 \\times 10^{-126}$; $\\text{OR/SD} = 5.86$, $p = 6.23 \\times 10^{-88}$)—remaining significant when conditioned strictly on the $557$ exons carrying $\\ge 1$ cataloged reference VNTR ($\\text{OR/SD} = 2.44$, $p = 1.85 \\times 10^{-7}$)—while continuous $\\log_{10}(L_{\\text{unit}})$ across periodic exons ($n = 543$) strongly suppresses `HPRC256` polymorphism ($\\rho = -0.332$, $p = 1.86 \\times 10^{-15}$; multivariable $\\text{OR/SD} = 0.274$, $p = 9.22 \\times 10^{-11}$).\n",
        "sec62_continuous_vntr",
    )

    qmd = replace_exact_once(
        qmd,
        "2. **Quantitative Single-Cell `FUCCI` S-Phase Expression ($J_{\\text{txn}}^{\\text{S-phase}}$):**",
        "2. **Quantitative Single-Cell `FUCCI` S-Phase and Human Mitotic `Spermatogonia` Expression ($J_{\\text{txn}}^{\\text{S-phase}}$):**",
        "sec62_germline_lead",
    )
    qmd = replace_exact_once(
        qmd,
        "directly links high $J_{\\text{txn}}^{\\text{S-phase}}$ plus sub-Okazaki `21-bp` repeats to recurrent *de novo* ZTTK frameshifts [@kim2016denovo].\n",
        "directly links high $J_{\\text{txn}}^{\\text{S-phase}}$ plus sub-Okazaki `21-bp` repeats to recurrent *de novo* ZTTK frameshifts [@kim2016denovo]. Cross-checking human mitotic `Spermatogonia` expression across all $3,000$ giant exons in the complete Human Protein Atlas single-cell matrix (`rna_single_cell_type.tsv.zip`, strongly correlated with U-2 OS S-phase `TPM`: Spearman $\\rho = +0.531$, $p = 8.47 \\times 10^{-217}$) confirms significantly higher dividing-germline expression in Class B scaffolds than in non-ZNF Class C arrays (**median $9.4\\text{ vs. }1.7\\text{ nCPM}$, Mann–Whitney $p = 0.0204$**; *UBC* $341.9$, *KNL1* $208.8$, *CENPF* $195.0$, *ASPM* $84.3$, *SGO2* $82.1$, *MKI67* $53.0$, and nuclear $M = 1$ *SON* $355.3\\text{ nCPM}$ vs. $0.0\\text{--}0.8\\text{ nCPM}$ across *MUC4*, *MUC5AC*, *MUC5B*, *DSPP*, *HRNR*, and *FLG2*, whereas germline-active $M = 1$ ZNFs [$8.6\\text{ nCPM}$, pooled Class C $7.2\\text{ nCPM}$, $p = 0.338$] and spermatocyte-enriched *PRDM9* [$74.3\\text{ nCPM}$] lack multimeric poisoning).\n",
        "sec62_germline_stats",
    )

    qmd = replace_exact_once(
        qmd,
        "paired with `GSE146773` U-2 OS `FUCCI` single-cell S-phase expression (`TPM`). (C)",
        "paired with `GSE146773` U-2 OS `FUCCI` single-cell S-phase expression (`TPM`) and Human Protein Atlas mitotic spermatogonia expression (`nCPM`). (C)",
        "fig6_caption_germline",
    )

    # 7. Section 8.1 MOEUF [`mis.oe_ci.upper`], Section 8.5 methods, and Data & Code Availability
    qmd = replace_exact_once(
        qmd,
        "(`lof.oe`, `LOEUF` \\mbox{[\\texttt{lof.oe\\_ci.upper}]}, `pLI`, `lof.exp`, `mis.oe`, `MOEUF` \\mbox{[\\texttt{mis.oe\\_ci.upper}]}, `syn.oe`, and `constraint_flags`)",
        "(`lof.oe`, `LOEUF` [`lof.oe_ci.upper`], `pLI`, `lof.exp`, `mis.oe`, `MOEUF` [`mis.oe_ci.upper`], `syn.oe`, and `constraint_flags`)",
        "sec81_moeuf_brackets",
    )

    qmd = replace_exact_once(
        qmd,
        "joined with Human Protein Atlas cell-cycle dependency (`CCD`) and mesenchymal single-cell `nCPM` profiles [@mahdessian2021spatiotemporal]. For comparative phylogenomics,",
        "joined with Human Protein Atlas cell-cycle dependency (`CCD`), mesenchymal, and unfiltered mitotic germline (`undifferentiated`/`differentiating spermatogonia`, `early primary spermatocytes`, `early spermatids` from `rna_single_cell_type.tsv.zip`) `nCPM` profiles [@mahdessian2021spatiotemporal]. Threshold-free continuous sensitivity regressions across all $3,000$ giant exons fit iteratively reweighted least-squares (IRLS) logistic models (Wald $p$) and heteroskedasticity-robust `HC3` OLS models on $z$-scored $I_{\\text{seq}}^{\\max}$, $\\log_{10}(\\text{CDS})$, ZNF status, and $\\log_{10}(L_{\\text{unit}})$, while blind domain stoichiometry mapped exact giant-exon CDS peptides onto reviewed UniProtKB/Swiss-Prot canonical sequences ($541/543$ Class B/C exons mapped) to score residue overlap with `Coiled coil`/rod features ($\\ge 25\\%$) versus `Disordered` regions ($< 50\\%$) and multimeric `SUBUNIT` comments. For comparative phylogenomics,",
        "sec85_audit_methods",
    )

    qmd = replace_exact_once(
        qmd,
        "(6) Human Protein Atlas (`proteinatlas.tsv.zip`) and U-2 OS **FUCCI** single-cell proteogenomics (`GSE146773`) [@mahdessian2021spatiotemporal];",
        "(6) Human Protein Atlas (`proteinatlas.tsv.zip` and unfiltered single-cell `rna_single_cell_type.tsv.zip`), U-2 OS **FUCCI** single-cell proteogenomics (`GSE146773`) [@mahdessian2021spatiotemporal], and reviewed **UniProtKB/Swiss-Prot** canonical feature annotations;",
        "dca_sources_v11",
    )

    qmd = replace_exact_once(
        qmd,
        "configured via the portable `STRUCTURAL_SHARED_DATA` environment variable with automatic \\mbox{\\texttt{./data/raw}} and \\mbox{\\texttt{./data/raw\\_v11}} caching), Quarto manuscript source, and benchmark datasets are publicly available on GitHub at <https://github.com/desaimanas12/structural-error-threshold>, with baseline release `v1.0.2` permanently archived under Zenodo Concept DOI <https://doi.org/10.5281/zenodo.24742797> under the MIT License:",
        "configured via the portable `STRUCTURAL_SHARED_DATA` environment variable with automatic `./data/raw` and `./data/raw_v11` caching), Quarto manuscript source, and benchmark datasets are publicly available on GitHub at <https://github.com/desaimanas12/structural-error-threshold>, with release `v1.1.0` archived under Zenodo Concept DOI <https://doi.org/10.5281/zenodo.24742797> under the MIT License:",
        "dca_raw_and_v110",
    )

    qmd = replace_exact_once(
        qmd,
        "and the visualization script `scripts/09_plot_v11_mechanistic_phylogenomic.py` for multi-panel Figure 6, alongside the baseline tabular benchmarks",
        "`scripts/09_plot_v11_mechanistic_phylogenomic.py` for multi-panel Figure 6, and `scripts/10_uniprot_germline_and_continuous_audit.py` for threshold-free continuous regression, blind UniProt feature stoichiometry, and human spermatogonial expression generating `data/uniprot_germline_sensitivity.csv` and `results/uniprot_germline_and_continuous_audit.md`, alongside the baseline tabular benchmarks",
        "dca_script10",
    )

    # Verify zero leftover 'compiler' occurrences in paper.qmd
    compiler_hits = list(re.finditer(r"compiler", qmd, flags=re.IGNORECASE))
    assert not compiler_hits, f"Unexpected 'compiler' remaining in paper.qmd: {[m.group(0) for m in compiler_hits]}"

    # Mandatory GEMINI.md Section 6 Unicode preflight check on paper.qmd
    unicode_math_pat = re.compile(r"[\u2212\u2265\u2264\u00d7\u207a\u207b\u2080-\u2089\u03b1-\u03c9\u0391-\u03a9]")
    bad_glyphs = [
        (ln_no, m.group(0), hex(ord(m.group(0))))
        for ln_no, ln in enumerate(qmd.splitlines(), 1)
        for m in unicode_math_pat.finditer(ln)
    ]
    assert not bad_glyphs, f"Raw Unicode math/Greek glyphs found in paper.qmd: {bad_glyphs[:10]}"

    # Verify YAML abstract word count and balanced parentheses
    abs_lines = [ln.strip() for ln in qmd.splitlines() if ln.strip().startswith("Macroscopic biological materials")]
    assert len(abs_lines) == 1
    qmd_abs = abs_lines[0]
    verify_balanced_delimiters(qmd_abs, "paper.qmd abstract")
    qmd_abs_words = len(qmd_abs.split())
    assert qmd_abs_words <= 248, f"paper.qmd abstract word count {qmd_abs_words} > 248"

    # Synchronize manuscript/abstract_250w_journal_portal.md (plain UTF-8 without BOM, <= 248 words)
    portal_abs = (
        "Macroscopic biological materials require periodic amino-acid repeats forcing coding DNA into tandem arrays. "
        "During S-phase, exposing repeats above the mismatch-repair / minimum-efficient-processing-segment (MMR/MEPS) "
        "threshold (I_seq>=70%) within one lagging-strand Okazaki window (L_c~180 bp) triggers template-switching "
        "indels and non-B DNA stalling. Under the Structural Error Threshold, exon architecture is governed by "
        "exon-to-Okazaki ratio (b/L_c), repeat-unit scaling (Lambda_unit=L_unit/L_c), off-diagonal identity "
        "(I_seq, w=min[b,L_c]), and poisoning across axially co-registered multimers (M>=2; P_poison[M,m]). "
        "Across 202,265 GRCh38 MANE Select v1.4 exons and gnomAD v4.1, 42.71% of 164,803 internal exons cluster "
        "in the 110–185 bp nucleosome/Okazaki band (median 123.0 bp, p<10^-300). Across 13 loci, three split "
        "controls, 10,000 exact CpG-conserving shuffles (Z_sense=-3.13 to -3.69), and human fibroblast OK-seq "
        "confirm 100% co-directional COL1A1 sense-strand lagging exposure (+0.444) versus head-on COL3A1 (-0.197, "
        "p=9.59e-16). Across all 3,000 human giant coding exons (>1,000 bp), 81.90% (2,457; 6/6 collagens) are "
        "desynchronized (<70%), 0.93% (28; S-phase-active mitotic scaffolds, PLEC, FLG, UBC) scale Lambda_unit>1 "
        "(0/28 sub-Okazaki VNTRs), and 17.17% (515; 0/515 M>=2) relax loss-of-function constraint (lof.oe p=6.17e-28; "
        "LOEUF p=7.90e-45) with 52.2x enriched PacBio HiFi coding-VNTR slippage (24.3% non-ZNF vs. 0.6%, p=7.53e-39; "
        "72.2% long-read catalog, p=1.65e-112). Comparing 43 orthologs across 10 eukaryotes confirms an ~8-fold "
        "compacted Takifugu Okazaki floor (Lambda_exon=1.07–1.17>1) and 1.5-billion-year UBI4->UBC conservation "
        "(L_unit=228 bp), yielding five falsifiable design principles.\n"
    )
    verify_balanced_delimiters(portal_abs, "portal abstract")
    portal_words = len(portal_abs.split())
    assert portal_words <= 248, f"Portal abstract word count {portal_words} > 248"

    QMD_PATH.write_text(qmd, encoding="utf-8", newline="\n")
    PORTAL_ABS_PATH.write_text(portal_abs, encoding="utf-8", newline="\n")

    assert not QMD_PATH.read_bytes().startswith(b"\xef\xbb\xbf")
    assert not PORTAL_ABS_PATH.read_bytes().startswith(b"\xef\xbb\xbf")

    print(f"[OK] Updated {QMD_PATH.relative_to(WORKSPACE)} ({QMD_PATH.stat().st_size:,} B; abstract={qmd_abs_words} tokens, 0 raw Unicode math glyphs)")
    print(f"[OK] Updated {PORTAL_ABS_PATH.relative_to(WORKSPACE)} ({PORTAL_ABS_PATH.stat().st_size:,} B; abstract={portal_words} words)")


if __name__ == "__main__":
    main()
