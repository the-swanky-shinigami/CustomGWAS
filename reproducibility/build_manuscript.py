#!/usr/bin/env python3
"""Build publication-ready CustomGWAS_Revised_MGG.docx and response DOCX exports directly from archived evidence."""

from __future__ import annotations

import json
from pathlib import Path

import docx
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Inches, Pt, RGBColor
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
MGG_DIR = REPO_ROOT.parent
EVIDENCE_DIR = MGG_DIR / "evidence"
FIG_DIR = EVIDENCE_DIR / "figures"
OUT_DIR = MGG_DIR / "response"
OLD_DOCX = MGG_DIR / "Old Submission" / "Final Draft CustomGWAS (MGG).docx"
CLEAN_DOCX = OUT_DIR / "CustomGWAS_Revised_MGG.docx"


def set_cell_bg(cell, hex_color: str) -> None:
    shading = parse_xml(f'<w:shd {nsdecls("w")} w:fill="{hex_color}"/>')
    cell._tc.get_or_add_tcPr().append(shading)


def set_cell_margins(cell, top=75, bottom=75, left=105, right=105) -> None:
    tcPr = cell._tc.get_or_add_tcPr()
    tcMar = OxmlElement("w:tcMar")
    for m, val in [("top", top), ("bottom", bottom), ("left", left), ("right", right)]:
        node = OxmlElement(f"w:{m}")
        node.set(qn("w:w"), str(val))
        node.set(qn("w:type"), "dxa")
        tcMar.append(node)
    tcPr.append(tcMar)


def add_styled_table(doc: docx.Document, caption: str, headers: list[str], rows: list[list[str]],
                     col_widths: list[float] | None = None, font_pt: float = 8.4) -> None:
    p_cap = doc.add_paragraph()
    p_cap.paragraph_format.keep_with_next = True
    p_cap.paragraph_format.space_before = Pt(8)
    p_cap.paragraph_format.space_after = Pt(4)
    rc = p_cap.add_run(caption)
    rc.font.name = "Calibri"
    rc.font.size = Pt(9.5)
    rc.bold = True

    table = doc.add_table(rows=1 + len(rows), cols=len(headers))
    table.style = "Table Grid"
    table.alignment = WD_TABLE_ALIGNMENT.CENTER

    for ci, h in enumerate(headers):
        cell = table.rows[0].cells[ci]
        set_cell_bg(cell, "1E3A8A")
        set_cell_margins(cell)
        p = cell.paragraphs[0]
        p.paragraph_format.space_before = Pt(2)
        p.paragraph_format.space_after = Pt(2)
        run = p.add_run(h)
        run.bold = True
        run.font.name = "Calibri"
        run.font.size = Pt(font_pt)
        run.font.color.rgb = RGBColor(255, 255, 255)
        if col_widths:
            cell.width = Inches(col_widths[ci])

    for ri, row in enumerate(rows, start=1):
        bg = "F8FAFC" if ri % 2 == 1 else "FFFFFF"
        for ci, val in enumerate(row):
            cell = table.rows[ri].cells[ci]
            set_cell_bg(cell, bg)
            set_cell_margins(cell)
            p = cell.paragraphs[0]
            p.paragraph_format.space_before = Pt(2)
            p.paragraph_format.space_after = Pt(2)
            run = p.add_run(str(val))
            run.bold = (ci == 0)
            run.font.name = "Calibri"
            run.font.size = Pt(font_pt)
            if col_widths:
                cell.width = Inches(col_widths[ci])
    doc.add_paragraph()


def add_heading_p(doc: docx.Document, text: str, level: int = 1) -> None:
    p = doc.add_paragraph()
    p.paragraph_format.keep_with_next = True
    p.paragraph_format.space_before = Pt(12 if level == 1 else 8)
    p.paragraph_format.space_after = Pt(4)
    run = p.add_run(text)
    run.bold = True
    run.font.name = "Calibri"
    run.font.size = Pt(13.5 if level == 1 else (11.5 if level == 2 else 10.5))
    run.font.color.rgb = RGBColor(15, 23, 42) if level <= 2 else RGBColor(30, 58, 138)


def add_body_p(doc: docx.Document, text: str) -> None:
    p = doc.add_paragraph()
    p.paragraph_format.line_spacing = 1.15
    p.paragraph_format.space_after = Pt(6)
    r = p.add_run(text)
    r.font.name = "Calibri"
    r.font.size = Pt(10.5)


def add_figure_block(doc: docx.Document, img_paths: list[tuple[Path, str, float]], caption: str) -> None:
    if len(img_paths) == 1:
        path, _, width_in = img_paths[0]
        p_img = doc.add_paragraph()
        p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p_img.paragraph_format.space_before = Pt(6)
        p_img.paragraph_format.space_after = Pt(3)
        p_img.add_run().add_picture(str(path), width=Inches(width_in))
    else:
        tbl = doc.add_table(rows=1, cols=len(img_paths))
        tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
        for ci, (path, sub_lbl, width_in) in enumerate(img_paths):
            cell = tbl.rows[0].cells[ci]
            p = cell.paragraphs[0]
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p.add_run().add_picture(str(path), width=Inches(width_in))
            if sub_lbl:
                p2 = cell.add_paragraph()
                p2.alignment = WD_ALIGN_PARAGRAPH.CENTER
                r = p2.add_run(sub_lbl)
                r.bold = True
                r.font.size = Pt(9.5)
                r.font.name = "Calibri"
    p_cap = doc.add_paragraph()
    p_cap.paragraph_format.space_before = Pt(3)
    p_cap.paragraph_format.space_after = Pt(8)
    rc = p_cap.add_run(caption)
    rc.font.name = "Calibri"
    rc.font.size = Pt(9.5)
    rc.italic = True


def md_to_docx(md_path: Path, docx_path: Path) -> None:
    doc = docx.Document()
    for sec in doc.sections:
        sec.top_margin = Inches(0.85)
        sec.bottom_margin = Inches(0.85)
        sec.left_margin = Inches(0.9)
        sec.right_margin = Inches(0.9)
    for raw in md_path.read_text().splitlines():
        line = raw.rstrip()
        if not line or line == "---":
            continue
        if line.startswith("# "):
            add_heading_p(doc, line[2:].strip(), 1)
        elif line.startswith("## "):
            add_heading_p(doc, line[3:].strip(), 2)
        elif line.startswith("### "):
            add_heading_p(doc, line[4:].strip(), 3)
        elif line.startswith("> "):
            p = doc.add_paragraph()
            p.paragraph_format.left_indent = Inches(0.3)
            r = p.add_run(line[2:].replace("*", ""))
            r.italic = True
            r.font.size = Pt(10.0)
            r.font.name = "Calibri"
            r.font.color.rgb = RGBColor(51, 65, 85)
        else:
            p = doc.add_paragraph()
            p.paragraph_format.line_spacing = 1.15
            p.paragraph_format.space_after = Pt(4)
            r = p.add_run(line.replace("**", "").replace("`", ""))
            r.font.size = Pt(10.5)
            r.font.name = "Calibri"
    doc.save(docx_path)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ft_raw = json.loads((EVIDENCE_DIR / "FT10_rev" / "config_snapshot.json").read_text())
    gls_ft = json.loads((EVIDENCE_DIR / "parity" / "FT10" / "gls_null_cov_check.json").read_text())
    gls_baap = json.loads((EVIDENCE_DIR / "parity" / "BAAP" / "gls_null_cov_check.json").read_text())
    fwl_check = json.loads((EVIDENCE_DIR / "benchmarks" / "fwl_vs_sm_ols_check.json").read_text())
    baap_f3 = pd.read_csv(
        EVIDENCE_DIR / "BAAP_rev" / "BAAP_rev_20261211_124311_fast3vmrmlm_fast3vmrmlm_results.csv",
        float_precision="round_trip",
    )
    kr3_f3 = pd.read_csv(
        EVIDENCE_DIR / "3KRG_rev" / "3KRG_rev_20261211_152536_fast3vmrmlm_fast3vmrmlm_results.csv",
        float_precision="round_trip",
    )
    baap_f3_min_p = float(baap_f3["p"].min())
    kr3_f3_min_p = float(kr3_f3["p"].min())
    glm_df = pd.read_csv(EVIDENCE_DIR / "benchmarks" / "glm_benchmark_summary.csv")
    lmm_df = pd.read_csv(EVIDENCE_DIR / "benchmarks" / "lmm_benchmark_summary.csv")
    g50k = glm_df.loc[glm_df["Dataset"] == "BAAP 50k"].iloc[0]
    g500k = glm_df.loc[glm_df["Dataset"] == "BAAP 500k"].iloc[0]
    g2m = glm_df.loc[glm_df["Dataset"] == "BAAP 2M"].iloc[0]
    l50k = lmm_df.loc[lmm_df["Dataset"] == "BAAP 50k"].iloc[0]
    l500k = lmm_df.loc[lmm_df["Dataset"] == "BAAP 500k"].iloc[0]

    doc = docx.Document()
    for sec in doc.sections:
        sec.top_margin = Inches(0.85)
        sec.bottom_margin = Inches(0.85)
        sec.left_margin = Inches(0.9)
        sec.right_margin = Inches(0.9)

    old_doc = docx.Document(OLD_DOCX)
    old_paras = [p.text.strip() for p in old_doc.paragraphs if p.text.strip()]
    idx_abs = old_paras.index("Abstract")
    front_paras = old_paras[:idx_abs]
    p_title = doc.add_paragraph()
    p_title.paragraph_format.space_after = Pt(8)
    rt = p_title.add_run(front_paras[0])
    rt.bold = True
    rt.font.name = "Calibri"
    rt.font.size = Pt(16)
    rt.font.color.rgb = RGBColor(15, 23, 42)
    for fp in front_paras[1:]:
        add_body_p(doc, fp)

    add_heading_p(doc, "Abstract", 1)
    add_body_p(
        doc,
        "Genome-wide association studies (GWAS) frequently require chaining heterogeneous standalone tools and custom scripts for data preparation, structure estimation, "
        "association modeling, and post-GWAS interpretation, which introduces undocumented parameter drift and limits cross-model comparability. We developed CustomGWAS (v1.1-mgg), "
        "a containerized end-to-end Jupyter and command-line framework that integrates multi-format genotype ingestion, deterministic quality control (QC), haplotype or statistical imputation, "
        "Horn's parallel analysis for principal component (PC) selection, VanRaden genomic relationship matrix (GRM) construction, native generalized and single-variance-component mixed-model solvers "
        "(Naive GLM, PCA-GLM via Frisch–Waugh–Lovell OLS, single-δ P3D LMM, LOCO-LMM, and Stepwise MLM), and four bridged R multi-locus methods (FarmCPUpp v1.2.0, BLINK v0.1.0, mrMLM v5.0.1, "
        f"and Fast3VmrMLM v3.0) over identically aligned post-QC inputs. Replacing v1.0.0's per-SNP Python statsmodels loops with vectorized FWL and shared null-δ P3D kernels under unified GNU /usr/bin/time -v instrumentation inside a 24-vCPU Docker container (BAAP_clean, n = 247), "
        f"CustomGWAS ran faster in wall time than single-threaded PLINK v1.9.3-dev on 2,000,735 SNPs ({g2m['CustomGWAS_Time_s']:.2f} s [{g2m['CustomGWAS_CPU_s']:.1f} CPU-s] vs. {g2m['PLINK_Time_s']:.2f} s [{g2m['PLINK_CPU_s']:.1f} CPU-s]) and faster than GEMMA 0.98.5 per-SNP REML (-gk 1 + -lmm 1, 0 PCs) "
        f"on 501,230 SNPs ({l500k['CustomGWAS_LMM_Time_s']:.2f} s [{l500k['CustomGWAS_LMM_CPU_s']:.1f} CPU-s] vs. {l500k['GEMMA_Total_Time_s']:.2f} s [{l500k['GEMMA_CPU_s']:.1f} CPU-s]), while multi-threaded C++ PLINK v2.00a6 (--glm --threads 24) remained 23.3× faster at 2M GLM ({g2m['PLINK2_Time_s']:.2f} s, {g2m['PLINK2_CPU_s']:.2f} CPU-s, {g2m['PLINK2_RSS_MB']:.1f} MB RSS) and CustomGWAS incurred an explicit float64 RAM trade-off ({g2m['CustomGWAS_RSS_MB']/1024:.2f} GB vs. {g2m['PLINK_RSS_MB']:.2f} MB for 2M GLM; {l500k['CustomGWAS_LMM_RSS_MB']/1024:.2f} GB vs. {l500k['GEMMA_Peak_RSS_MB']:.2f} MB for 500k LMM). "
        "Across full-panel post-QC verification on Arabidopsis FT10 (n = 194, 203,813 SNPs) and BAAP (n = 247, 1,983,910 SNPs), CustomGWAS GLM and PCA-GLM agreed with PLINK 1.9 --linear to PLINK's 4-significant-digit printed precision "
        f"on -log10(P) (R² >= 0.999999992 [0.9999999924–0.9999999996], median |Δ| <= 2.46e-5, max |Δ| <= 2.17e-4; vs. PLINK 2.00a6 6-digit R² = 0.99999999999986, max |Δ| = 2.20e-6), FWL OLS matched statsmodels.OLS on a 1,000-SNP subset within float64 precision (max |ΔP| = {fwl_check['max_abs_delta_p']:.2e}), and single-δ P3D LMM matched an independent dense "
        f"Exact GLS solver at the null covariance to max |Δ(-log10 P)| <= {gls_ft['max_abs_delta_neglog10P']:.2e} while showing expected between-method agreement against matched GEMMA per-SNP REML (R² = 0.9754 FT10; R² = 0.9842 BAAP). "
        "Empirical evaluation across Arabidopsis FT10 (statistical calibration from λ_GC = 3.488 Naive to 0.977 LOCO-LMM without reproducing prior Bonferroni SVP/CPL3 claims; Box–Cox λ_GC = 0.967), rice BAAP (suggestive single-locus peak Os08g0282200 at 0 bp; BLINK/FarmCPUpp seqQTN = NULL base PC scans; mrMLM 21 and Fast3VmrMLM 30 QTNs including EP3 and HAK1), "
        "and the 3,000 Rice Genomes CULT_REPRO panel (n = 1,466 × 163,632 SNPs; recovering Bonferroni-significant OsBT at 0 bp [P_LOCO = 4.11e-8] and 4 identical plus 20 proximate QTN pairs between mrMLM and Fast3VmrMLM) confirmed statistical concordance, candidate-locus proximity/recovery on rice panels, and multi-locus integration. "
        "Finally, Fast3VmrMLM scaled cleanly within CustomGWAS from BAAP 2M (62.66 s, 1.54 GB Max RSS, svpal = 0.05) and 3KRG (25.45 s, 2.07 GB, svpal = 0.01) to a PLINK 1.9 (--dummy) 10,000-sample × 1,000,000-SNP cohort (943.85 s, 17.02 GB, svpal = 1e-5), recovering 5/5 large-effect (0.6 SD) planted QTNs."
    )
    add_body_p(doc, "Keywords: Genome-wide association study (GWAS); Computational reproducibility; Workflow standardization; P3D Linear Mixed Model; Multi-locus GWAS; Fast3VmrMLM; Plant genomics.")

    add_heading_p(doc, "1. Introduction", 1)
    add_body_p(
        doc,
        "Genome-wide association studies (GWAS) are a cornerstone methodology for dissecting the genetic architecture of complex traits across model organisms, crops, "
        "and human cohorts (Atwell et al., 2010; Norton et al., 2018; Wang et al., 2018). However, modern GWAS spans far more than association testing alone: a complete analysis "
        "requires synchronized multi-format data ingestion, ordered quality control (QC), missing genotype imputation, population structure dimensionality reduction, genomic relationship matrix (GRM) "
        "estimation, multiple single- and multi-locus association scans, false-discovery and inflation diagnostics, linkage disequilibrium (LD) clumping, physical gene annotation, and provenance archival."
    )
    add_body_p(
        doc,
        "Numerous high-performance standalone tools and multi-model frameworks serve this ecosystem. Foundational C/C++ engines including PLINK (Purcell et al., 2007) and GEMMA "
        "(Zhou and Stephens, 2012) deliver memory-compact generalized linear and per-SNP REML linear mixed-model tests, while R packages such as TASSEL (Bradbury et al., 2007), "
        "GAPIT v3 (Lipka et al., 2012; Wang and Zhang, 2021), rMVP (Yin et al., 2021), FarmCPU / FarmCPUpp (Liu et al., 2016; Kusmec and Schnable, 2018), BLINK (Huang et al., 2019), "
        "mrMLM (Wang et al., 2016), and Fast3VmrMLM (Wang et al., 2025) extend statistical power across iterative and multi-locus frameworks. Earlier integrative pipelines have likewise "
        "sought to unify fragmented steps: IPGWAS (Fan and Song, 2012) combined PLINK-based QC, association tests, and plotting in a desktop GUI; MultiGWAS (Garreta et al., 2021) packaged "
        "four GWAS backends inside Docker for polyploid and diploid comparisons on shared inputs; easyGWAS (Grimm et al., 2017) offered hosted cloud execution; and H3AGWAS (Brandenburg et al., 2022) "
        "provided portable containerized Nextflow pipelines for HPC environments (Online Resource S1)."
    )
    add_body_p(
        doc,
        "Despite these advances, two practical gaps persist when researchers evaluate single-locus, P3D/LOCO mixed models, and recent variance-component QTN solvers side by side: "
        "(1) upstream script handoffs frequently alter sample sets, PC counts, or imputation state between R, Python, and C++ binaries, confounding model differences with data-preparation drift; and "
        "(2) compressed multi-locus solvers such as Fast3VmrMLM require distinct R toolchain dependencies that conflict with legacy R GWAS libraries on end-user machines. "
        "To address these gaps, we developed CustomGWAS (v1.1-mgg), a containerized single-control Jupyter and CLI framework that exports an identical aligned post-QC bundle across five native Python kernels "
        "and four bridged R packages—including isolated Fast3VmrMLM v3.0 execution—together with empirical numerical parity checks, unified GNU time resource benchmarks, and real plus 10M-cell scalability validation."
    )

    add_heading_p(doc, "2. Materials and Methods", 1)
    add_heading_p(doc, "2.1 Overall Analytical Framework", 2)
    add_body_p(
        doc,
        "CustomGWAS standardizes end-to-end GWAS around a single user configuration block in GWAS_Pipeline_v3.ipynb (mirrored programmatically by run_gwas_cli.py for headless reproducibility), "
        "delegating numerical execution to modular backend modules (gwas_models.py, gwas_analytics.py, interactive_plots.py, r_blink_wrapper.py, and run_blink.R). "
        "Every compatible association solver consumes the exact same quality-controlled sample intersection, post-QC variant set, principal components, covariates, and VanRaden GRM (Figure 1), "
        "eliminating inter-tool preprocessing drift and capturing full run metadata inside config_snapshot.json."
    )
    add_figure_block(
        doc,
        [(FIG_DIR / "Figure_1_Workflow.png", "", 6.3)],
        "Figure 1. Updated architecture of the standardized CustomGWAS v1.1-mgg workflow. Inputs pass through ordered deterministic QC (fixed random seed 42), Horn's parallel analysis or fixed PC selection, VanRaden GRM computation, and aligned post-QC binary export before entering 5 Python statistical kernels and 4 bridged R multi-locus tools (including Fast3VmrMLM v3.0 in an isolated R 4.3.3 environment), followed by λ_GC diagnostics, native r² LD clumping, local GFF3 / Ensembl annotation, holdout PRS, interactive Plotly HTML plots, and PDF/Markdown reports."
    )

    add_heading_p(doc, "2.2 Software Architecture, Container Provenance, and Locked Package Versions", 2)
    add_body_p(
        doc,
        "CustomGWAS is packaged on rocker/r2u:24.04 (Ubuntu 24.04, ARM64/x86_64 Docker) to prevent system upgrade incompatibilities. Exact runtime and package versions locked in customgwas:v1.1-mgg are: "
        "PLINK v1.9.3-dev (8 Dec 2026), PLINK v2.00a6 (23 Nov 2023), GEMMA 0.98.5 (2021-08-25), OpenJDK 17.0.21.1, Beagle 5.5 (beagle.27Feb25.75f.jar, SHA-256 7319f4af9638be05...), "
        "Python 3.12.3 (NumPy 1.26.4, pandas 2.3.3, SciPy 1.17.1, statsmodels 0.15.0, scikit-learn 1.10.0, pandas-plink 2.3.2, Plotly 7.2.0), "
        "base R 4.6.2 (BLINK 0.1.0, FarmCPUpp 1.2.0, mrMLM 5.0.1, MASS 7.3-65, data.table 1.18.6.1, RcppEigen 0.5.0.1-1), and an isolated native-architecture R 4.3.3 toolchain (/opt/fast3-env) provisioning "
        "Fast3VmrMLM 3.0, BEDMatrix 2.0.4, pgenlibr 0.7.1, data.table 1.17.8, MASS 7.3.60.0.1, and openxlsx 4.2.8 (Online Resource S3D). During container hardening under RcppEigen 0.5.0.1-1, an Eigen matrix slice "
        "indexing mismatch in FarmCPUpp v1.2.0 (src/QuickLM.cpp) that zeroed multi-covariate (CV) P-values under this compiler/RcppEigen toolchain was patched at container build time via .transpose() and gated with an automated stats::lm() parity assertion (max |Δβ| <= 1e-10)."
    )

    add_heading_p(doc, "2.3 Data Preprocessing, Filtering Order, Defaults, and Executed Cohort Settings", 2)
    add_body_p(
        doc,
        "CustomGWAS ingests VCF, PLINK (.bed/.bim/.fam), or chunked CSV matrices, aligns sample IDs strictly against phenotype and optional covariate files (raising an explicit error on incomplete covariate coverage rather than silently zero-filling), "
        "and applies QC under RANDOM_SEED = 42 in a fixed sequence: (1) sample–phenotype intersection; (2) sample call-rate filtering; (3) optional heterozygosity outlier removal (±N SD); "
        "(4) marker call-rate filtering; (5) optional Hardy–Weinberg equilibrium (HWE) filtering; (6) minor allele frequency (MAF) filtering; (7) missing genotype imputation (mean, median, KNN, or Beagle 5.5) "
        "plus optional Shapiro–Wilk skewness diagnostics and Box–Cox/log phenotype sensitivity transformation; (8) LD pruning (window=50 SNPs, step=10, r²=0.5); and (9) simultaneous PCA and VanRaden GRM calculation plus post-QC PLINK binary export (EXPORT_POSTQC_PLINK=True, mode='pre_imputation'). "
        "Note that while Box–Cox reduces skewness, it does not guarantee strict normality (on FT10, post-Box–Cox Shapiro–Wilk remained P = 0.0001). Software defaults alongside exact per-dataset settings executed for Arabidopsis FT10, Rice BAAP, and Rice 3KRG are documented in Table 1."
    )
    add_styled_table(
        doc,
        "Table 1. Deterministic QC execution order, software defaults, and exact analytical parameter configurations applied across all validation datasets.",
        ["Stage / Parameter", "Software Default", "Arabidopsis FT10 (Raw / Box–Cox)", "Rice BAAP (2M)", "Rice 3KRG (CULT_REPRO)"],
        [
            ["Input format & raw dim", "VCF / PLINK / CSV", "PLINK (1,307 × 214,051)", "PLINK BAAP_clean (260 × 2,000,735)", "PLINK (3,024 × 404,388)"],
            ["Sample intersection & CR", "Intersect; CR >= 0.95", "194 phenotyped; CR >= 0.95 (0 dropped)", "247 phenotyped; CR >= 0.90 (0 dropped)", "1,466 aligned; CR >= 0.90 (83 of 3,024 dropped pre-align)"],
            ["Heterozygosity outlier filter", "Disabled (False; ±3 SD)", "Disabled (0 dropped)", "Disabled (0 dropped)", "Disabled (0 dropped)"],
            ["Marker filter order & drops", "CR -> HWE -> MAF", "CR>=0.95 (0), HWE off, MAF>=0.05 (10,238); 203,813 kept", "CR>=0.90 (0), HWE off, MAF>=0.05 (16,825); 1,983,910 kept", "CR>=0.90 (69,776), HWE off, MAF>=0.05 (170,980); 163,632 kept"],
            ["Genotype imputation", "mean (or Beagle 5.5)", "mean (continuous); pre-imp export (0% missing)", "mean; pre-imp PLINK export (0% missing)", "mean; pre-imp export (2.17% missing calls)"],
            ["Phenotype transform check", "False (log / Box–Cox optional)", "Raw primary (False); Box–Cox sensitivity (True, Shapiro P=1e-4)", "Disabled (Shapiro–Wilk P=0.6525, normal)", "Disabled (raw trait units)"],
            ["LD pruning & PC selection", "50/10/r²=0.5; Horn PA (50 perms, max 50)", "101,653 pruned SNPs; Horn PA -> 42 PCs (seed=42, 0.07% margin)", "252,900 pruned SNPs; fixed 5 PCs (Norton et al.)", "71,384 pruned SNPs; Horn PA hit cap -> 50/50 PCs"],
            ["Kinship GRM & Fast3 svpal", "VanRaden GRM; svpal=None (auto by n)", "VanRaden K (194×194); Fast3 not run", "VanRaden K (247×247); Fast3 svpal=0.05 (n<1,000)", "VanRaden K (1,466×1,466); Fast3 svpal=0.01 (n<4,000)"],
            ["Annotation & clumping", "GFF3 / Ensembl; r²>0.1", "Local TAIR10.63 GFF3; ±500 kb clump", "Local IRGSP-1.0 GFF3; ±250 kb clump", "Local IRGSP-1.0 GFF3; ±250 kb clump"],
        ],
        col_widths=[1.45, 1.35, 1.45, 1.35, 1.45], font_pt=8.2
    )

    add_heading_p(doc, "2.4 Population Structure, Single-δ P3D vs. LOCO Mixed Models, and Fast3VmrMLM Integration", 2)
    add_body_p(
        doc,
        "To eliminate arbitrary elbow heuristics while retaining user override capability, CustomGWAS implements Horn's parallel analysis (Horn, 1965; 50 permutations at the 95th percentile, "
        "capped at min(n, 50) by default via NUM_PCS/upper cap under RANDOM_SEED=42) over LD-pruned genotypes, yielding k = 42 PCs in Arabidopsis FT10 and hitting the k = 50 cap in Rice 3KRG while supporting fixed settings such as k = 5 in BAAP. "
        "Random polygenic covariance is modeled via the VanRaden GRM (VanRaden, 2008). To resolve terminology ambiguity between EMMAX and exact REML mixed models, CustomGWAS consolidates its native whole-genome mixed model "
        "into LMM (Single-δ P3D / EMMAX-style) and its leave-one-chromosome-out extension LOCO-LMM (Table 2). Specifically, LMM eigendecomposes K = U Λ Uᵀ once, optimizes δ = σₑ²/σ_g² once on the null model (y ~ PCs + covariates + u, u ~ N(0, K σ_g²)) "
        "via bounded 1-D REML, and tests all SNPs by generalized least squares projection in rotated coordinates. LOCO-LMM repeats GRM construction and null-δ estimation per chromosome using K₋c built outside chromosome c. "
        "By contrast, GEMMA -lmm 1 re-optimizes the variance ratio λ per tested SNP under the alternative hypothesis via Brent/Newton REML (Zhou and Stephens, 2012)."
    )
    add_body_p(
        doc,
        "Alongside five Python kernels (Naive GLM, PCA-GLM using vectorized Frisch–Waugh–Lovell OLS, P3D LMM, LOCO-LMM, and Stepwise MLM), CustomGWAS exports synced post-QC PLINK files, real physical maps, and aligned PCs/covariates "
        "to execute three unmodified R algorithms (BLINK v0.1.0 in isolated temp workdirs, mrMLM v5.0.1 FASTmrMLM reporting QTN detections from result2 at LOD >= 3.0, and Fast3VmrMLM v3.0 in /opt/fast3-env R 4.3.3 [Wang et al., 2025] with automatic sample-size svpal priors: 0.05 for n<1,000, 0.01 for n<4,000, 0.005 for n<20,000, and 1e-5 for n>=20,000 or explicit override) alongside our build-time patched FarmCPUpp v1.2.0 (§2.2). "
        "Genome-wide inflation λ_GC and QQ diagnostics are strictly computed over full-genome P-value scans and explicitly exclude QTN-only outputs (mrMLM and Fast3VmrMLM)."
    )
    add_styled_table(
        doc,
        "Table 2. Mathematical formulations, population structure controls, and runtime backends of the nine GWAS models integrated in CustomGWAS v1.1-mgg.",
        ["Model", "Structure Control (Fixed)", "Random Effect / Kinship", "Type", "Backend & Key Implementation Notes"],
        [
            ["Naive GLM", "Intercept only", "None", "Single-locus", "Python FWL OLS (scan_glm_fwl); printed parity with PLINK --linear"],
            ["PCA-GLM", "PCs (Horn PA / fixed) + covars", "None", "Single-locus", "Python FWL OLS; printed parity with PLINK --linear --covar"],
            ["LMM (P3D)", "PCs + covars", "VanRaden K (single null δ)", "Single-locus", "Eigendecomposition + bounded 1-D REML null δ (EMMAX/P3D-style)"],
            ["LOCO-LMM", "PCs + covars", "Per-chr K₋c (per-chr δ₋c)", "Single-locus", "Prevents proximal contamination on tested chromosome c"],
            ["Stepwise MLM", "PCs + LD-pruned lead cofactors", "Optional conditioned scan", "Multi-locus", "Iterative FWL forward cofactor scan (disabled by default)"],
            ["FarmCPUpp", "Aligned PCs + pseudo-QTNs (CV)", "Iterative REM pseudo-QTNs", "Multi-locus", "R 4.6.2 (FarmCPUpp 1.2.0; build-time QuickLM.cpp patch)"],
            ["BLINK", "Aligned PCs + BIC-selected QTNs", "LD-pruned BIC criterion", "Multi-locus", "R 4.6.2 (BLINK 0.1.0; executed in isolated temp workdir)"],
            ["mrMLM", "Aligned PCs (psmatrix)", "2-stage random + EB (LOD>=3)", "QTN-level", "R 4.6.2 (mrMLM 5.0.1 FASTmrMLM); excluded from λ_GC"],
            ["Fast3VmrMLM", "Aligned PCs (fast3_pcs.csv)", "3-variance compressed MLM", "QTN-level", "R 4.3.3 (/opt/fast3-env; BEDMatrix; svpal prior by n); excluded from λ_GC"],
        ],
        col_widths=[1.15, 1.5, 1.5, 0.9, 2.0], font_pt=8.3
    )

    add_heading_p(doc, "2.5 Post-GWAS Annotation, LD Clumping, and Provenance", 2)
    add_body_p(
        doc,
        "Downstream analytics perform native Python LD clumping (sliding window, r² > 0.1) to collapse correlated signals into independent Top Loci, local GFF3 parsing reporting nearest gene ID, biotype, and base-pair distance "
        "(supporting 0 bp intragenic overlap and fallback nearest protein-coding gene whenever a non-coding RNA lies closest; TAIR10.63 for Arabidopsis and IRGSP-1.0 for rice, with Ensembl REST fallback when no local GFF3 is provided), "
        "optional clump-and-threshold polygenic risk score (PRS) holdout evaluation, interactive Plotly HTML plots, automated Markdown/PDF summary reports, and complete config_snapshot.json provenance recording git SHA, RAM usage, λ_GC, and tool versions."
    )

    add_heading_p(doc, "2.6 Computational Benchmarking, Verification Scripts, and Parity Design", 2)
    add_body_p(
        doc,
        "All standalone computational benchmarks (benchmarks/) and verification scripts (reproducibility/) are kept modularly separate from GWAS_Pipeline_v3.ipynb while directly importing gwas_models.py so benchmarked code equals shipped code. "
        "Container resource profiling ran inside customgwas:v1.1-mgg (ARM64 Linux, image digest sha256:189b4a692738, built 2026-12-11; 24 vCPU host, 256 GB Docker RAM, bind-mounting repository tag v1.1-mgg at /work) using unified GNU /usr/bin/time -v (Maximum Resident Set Size, wall time, and User+Sys CPU-seconds) on pre-QC BAAP_clean subsets (50k: 50,377; 500k: 501,230; 2M: 2,000,735 SNPs; n = 247): "
        "Phase 1 compared CustomGWAS FWL GLM (24-vCPU multi-threaded OpenBLAS/NumPy) against both single-threaded PLINK v1.9.3-dev (--linear --threads 1, matching the version used in parity/QC) and multi-threaded PLINK v2.00a6 (--glm allow-no-covars --threads 24); Phase 2 compared GEMMA 0.98.5 centered-IBS kinship + per-SNP REML (-gk 1 + -lmm 1, 0 PCs) against CustomGWAS P3D LMM (VanRaden GRM, 0 PCs; Online Resource S3A). "
        "Crucially, the v1.0.0 submission reported slower native runtimes (31.63 s at 2M GLM; 166.07 s at 500k LMM) because v1.0 executed Python per-SNP statsmodels.OLS loops and per-SNP mixed-model np.linalg.solve loops; v1.1 replaces both in gwas_models.py with vectorized chunked FWL projection and shared null-δ P3D factorization (consistent with the cross-host shift from 31.63 to 13.12 s on GLM and 166.07 to 20.89 s on LMM). Because both kernel implementation and host/container environment changed from v1.0 (which also reported host macOS PLINK 8.41 s / GEMMA 74.89 s), we do not compare directly against v1.0 timings and report strictly within-revision ratios measured together in one container. "
        "Numerical verification (benchmarks/run_parity_and_scale.py & reproducibility/, Online Resource S3B) comprised: (1) FWL OLS vs. statsmodels.OLS on 1,000 BAAP SNPs (reproducibility/fwl_vs_statsmodels.py); (2) full-panel post-QC GLM and PCA-GLM vs. PLINK --linear across FT10 (203,813 SNPs) and BAAP (1,983,910 SNPs); "
        f"(3) P3D LMM vs. dense Exact GLS at the same null covariance V = K + δ I across stratified SNP subsets (reproducibility/gls_null_cov_check.py; n = {gls_ft['n_tested']:,} FT10; n = {gls_baap['n_tested']:,} BAAP); and (4) full-panel P3D LMM vs. GEMMA -lmm 1 under matched (postqc VanRaden K + identical PCs) and unmatched (-gk 1 IBS + 0 PCs) designs. "
        "Fast3VmrMLM scalability (reproducibility/measure_fast3_rss.py & benchmarks/run_parity_and_scale.py) was profiled on BAAP 2M (svpal = 0.05), 3KRG (svpal = 0.01), and a PLINK 1.9 (--dummy) 10,000 × 1,000,000 synthetic cohort (1% missing calls, 3 synthetic N(0, 0.02²) random covariates [no PCA], 5 planted causal SNPs with 0.6 SD additive effect each, svpal = 1e-5 explicit, 16 threads; Online Resource S3C)."
    )

    add_heading_p(doc, "2.7 Validation Datasets", 2)
    add_body_p(
        doc,
        "Framework validity was evaluated across three contrasting real plant cohorts plus one large-scale synthetic benchmark (Online Resource S2): (1) Arabidopsis thaliana AtPolyDB flowering time FT10 (n = 194 accessions, 203,813 post-QC SNPs, Atwell et al., 2010), "
        "evaluated consistently using raw FT10 (primary, preserving days-to-flowering units) alongside a Box–Cox sensitivity run (Shapiro–Wilk P < 1e-4 pre- and P = 0.0001 post-transform); "
        "(2) Rice Bengal and Assam Aus Panel (BAAP, n = 247 accessions, 1,983,910 post-QC SNPs from 2,000,735 pre-QC variants, Mn1_AWD_Grain grain mass, Norton et al., 2018); "
        "(3) 3,000 Rice Genomes (3KRG, Rice SNP-Seek 404k core PLINK panel base_filtered_v0.7_0.8_10kb_1_0.8_50_1, Alexandrov et al., 2015; Mansueto et al., 2017; Wang et al., 2018: 3,024 -> 1,466 post-QC aligned accessions × 163,632 SNPs, 2.17% missingness) paired with the continuous CULT_REPRO compilation (phenotype_3KRG_continuous.csv; IRRI Genebank / Genesys PGR characterization descriptor cult_repro, culm length at reproductive stage in cm; n = 1,507 IRIS_313 accessions, 137 integer values spanning 27–202 cm [median 112 cm, mean 110.36 ± 29.34 cm], distinct from the 1–9 ordinal culm-strength score CUST_REPRO and coded culm-length classes CULT_CODE_REPRO); and "
        "(4) Synthetic PLINK 1.9 (--dummy) 10,000 × 1,000,000 scalability panel."
    )

    add_heading_p(doc, "3. Results", 1)
    add_heading_p(doc, "3.1 Computational Performance and Speed–Memory Trade-Offs", 2)
    add_body_p(
        doc,
        "Measured consistently with GNU /usr/bin/time -v on pre-QC BAAP_clean subsets inside the 24-vCPU container (Table 3, Figures 2–3), CustomGWAS revealed three clear computational regimes across wall-clock time, total CPU-seconds, and Max RSS. "
        f"In Phase 1 GLM vs. single-threaded PLINK v1.9.3-dev (--threads 1), Python startup favored PLINK 1.9 at 50k SNPs ({g50k['PLINK_Time_s']:.3f} s vs. {g50k['CustomGWAS_Time_s']:.3f} s), whereas 24-vCPU OpenBLAS projection overtook 1-thread PLINK 1.9 at 500k ({g500k['CustomGWAS_Time_s']:.3f} s vs. {g500k['PLINK_Time_s']:.3f} s) "
        f"and finished 2,000,735 SNPs {g2m['PLINK_Time_s']/g2m['CustomGWAS_Time_s']:.2f}× faster in wall time ({g2m['CustomGWAS_Time_s']:.3f} s vs. {g2m['PLINK_Time_s']:.3f} s), while consuming {g2m['CustomGWAS_CPU_s']/g2m['PLINK_CPU_s']:.2f}× more total CPU work ({g2m['CustomGWAS_CPU_s']:.2f} vs. {g2m['PLINK_CPU_s']:.2f} CPU-s) and ~{g2m['CustomGWAS_RSS_MB']/g2m['PLINK_RSS_MB']:.1f}× more RAM ({g2m['CustomGWAS_RSS_MB']/1024:.2f} GB vs. {g2m['PLINK_RSS_MB']:.2f} MB). "
        f"However, benchmarking multi-threaded C++ SIMD PLINK v2.00a6 (--glm --threads 24) in the exact same container showed PLINK 2 completing 2M SNPs in {g2m['PLINK2_Time_s']:.3f} s ({g2m['PLINK2_CPU_s']:.2f} CPU-s, {g2m['PLINK2_RSS_MB']:.2f} MB Max RSS — {g2m['CustomGWAS_Time_s']/g2m['PLINK2_Time_s']:.1f}× faster wall time and {g2m['CustomGWAS_RSS_MB']/g2m['PLINK2_RSS_MB']:.1f}× lower RAM than CustomGWAS, while matching FWL at 6-digit precision R² = {g2m['PLINK2_R2_neglog10P']:.14f}, max |Δ(-log10 P)| = {g2m['PLINK2_Max_abs_delta_neglog10P']:.2e}). "
        f"In Phase 2 LMM (un-PC'd raw-speed comparison: GEMMA centered-IBS -gk 1 + per-SNP REML -lmm 1 vs. CustomGWAS VanRaden GRM single-δ P3D), skipping per-SNP REML optimization reduced BOTH wall time and CPU-seconds: CustomGWAS finished 50k SNPs {l50k['GEMMA_Total_Time_s']/l50k['CustomGWAS_LMM_Time_s']:.2f}× faster ({l50k['CustomGWAS_LMM_Time_s']:.3f} s [{l50k['CustomGWAS_LMM_CPU_s']:.2f} CPU-s] vs. {l50k['GEMMA_Total_Time_s']:.3f} s [{l50k['GEMMA_CPU_s']:.2f} CPU-s]) and 500k SNPs {l500k['GEMMA_Total_Time_s']/l500k['CustomGWAS_LMM_Time_s']:.2f}× faster ({l500k['CustomGWAS_LMM_Time_s']:.3f} s [{l500k['CustomGWAS_LMM_CPU_s']:.2f} CPU-s] vs. {l500k['GEMMA_Total_Time_s']:.3f} s [{l500k['GEMMA_CPU_s']:.2f} CPU-s]), "
        f"trading {l500k['CustomGWAS_LMM_RSS_MB']/l500k['GEMMA_Peak_RSS_MB']:.2f}× higher peak RSS at 500k ({l500k['CustomGWAS_LMM_RSS_MB']:.2f} MB = {l500k['CustomGWAS_LMM_RSS_MB']/1024:.2f} GB vs. {l500k['GEMMA_Peak_RSS_MB']:.2f} MB)."
    )
    add_figure_block(
        doc,
        [(FIG_DIR / "Figure_2_Benchmark_Comparison.png", "", 6.3)],
        f"Figure 2. Containerized GNU /usr/bin/time -v runtime, total CPU-seconds, and Peak Resident Set Size (Max RSS) comparing CustomGWAS (24-vCPU multi-threaded BLAS) against native C++ baselines on pre-QC BAAP_clean subsets (n = 247): (A) wall-clock seconds and User+Sys CPU-s for 2M Naive GLM (PLINK 1.9 1T {g2m['PLINK_Time_s']:.2f}s [{g2m['PLINK_CPU_s']:.1f} CPU-s], PLINK 2.00a6 24T {g2m['PLINK2_Time_s']:.2f}s [{g2m['PLINK2_CPU_s']:.1f} CPU-s], CustomGWAS {g2m['CustomGWAS_Time_s']:.2f}s [{g2m['CustomGWAS_CPU_s']:.1f} CPU-s]) and 500k LMM (CustomGWAS P3D {l500k['CustomGWAS_LMM_Time_s']:.2f}s [{l500k['CustomGWAS_LMM_CPU_s']:.1f} CPU-s] vs. GEMMA {l500k['GEMMA_Total_Time_s']:.2f}s [{l500k['GEMMA_CPU_s']:.1f} CPU-s]); (B) Peak RSS on a log scale contrasting bit-packed streaming memory ({g2m['PLINK_RSS_MB']:.0f} MB / {g2m['PLINK2_RSS_MB']:.0f} MB / {l500k['GEMMA_Peak_RSS_MB']:.0f} MB) against float64 dense arrays ({g2m['CustomGWAS_RSS_MB']/1024:.2f} GB / {l500k['CustomGWAS_LMM_RSS_MB']/1024:.2f} GB)."
    )
    add_figure_block(
        doc,
        [(FIG_DIR / "Figure_3A_GLM_Scaling.png", "(A)", 3.15), (FIG_DIR / "Figure_3B_LMM_Scaling.png", "(B)", 3.15)],
        "Figure 3. Marker-density scaling on pre-QC BAAP_clean subsets (n = 247). (A) Naive GLM scaling across 50,377, 501,230, and 2,000,735 SNPs comparing PLINK v1.9.3-dev (--threads 1), multi-threaded PLINK v2.00a6 (--glm --threads 24), and CustomGWAS FWL GLM (24-vCPU BLAS). (B) Raw-speed LMM scaling across 50,377 and 501,230 SNPs (0 PCs) vs. GEMMA 0.98.5 (-gk 1 + -lmm 1)."
    )

    t3_rows = []
    for _, row in glm_df.iterrows():
        c_t, p1_t, p2_t = float(row["CustomGWAS_Time_s"]), float(row["PLINK_Time_s"]), float(row["PLINK2_Time_s"])
        cw_vs_p1 = f"{c_t/p1_t:.2f}× slower than PLINK 1.9" if c_t >= p1_t else f"{p1_t/c_t:.2f}× faster than PLINK 1.9"
        t3_rows.append(["Phase 1 GLM", row["Dataset"], f"{int(row['SNPs']):,}", "PLINK v1.9.3-dev (1T)", f"{p1_t:.3f} / {row['PLINK_CPU_s']:.2f}", f"{row['PLINK_RSS_MB']:.2f}", "1.00× (bit-packed 1T baseline)"])
        t3_rows.append(["Phase 1 GLM", row["Dataset"], f"{int(row['SNPs']):,}", "PLINK v2.00a6 (--glm 24T)", f"{p2_t:.3f} / {row['PLINK2_CPU_s']:.2f}", f"{row['PLINK2_RSS_MB']:.2f}", f"{p1_t/p2_t:.1f}× faster than PLINK 1.9; R²=1.000000000 (max Δ {row['PLINK2_Max_abs_delta_neglog10P']:.2e})"])
        t3_rows.append(["Phase 1 GLM", row["Dataset"], f"{int(row['SNPs']):,}", "CustomGWAS (24-vCPU FWL)", f"{c_t:.3f} / {row['CustomGWAS_CPU_s']:.2f}", f"{row['CustomGWAS_RSS_MB']:.2f}", f"{cw_vs_p1}; {c_t/p2_t:.1f}× slower than PLINK 2"])
    for _, row in lmm_df.iterrows():
        sp = float(row["GEMMA_Total_Time_s"]) / float(row["CustomGWAS_LMM_Time_s"])
        t3_rows.append(["Phase 2 LMM", row["Dataset"], f"{int(row['SNPs']):,}", "GEMMA 0.98.5 (-gk 1 + -lmm 1)", f"{row['GEMMA_Total_Time_s']:.3f} / {row['GEMMA_CPU_s']:.2f}", f"{row['GEMMA_Peak_RSS_MB']:.2f}", "1.00× (per-SNP REML, 0 PCs)"])
        t3_rows.append(["Phase 2 LMM", row["Dataset"], f"{int(row['SNPs']):,}", "CustomGWAS (Single-δ P3D)", f"{row['CustomGWAS_LMM_Time_s']:.3f} / {row['CustomGWAS_LMM_CPU_s']:.2f}", f"{row['CustomGWAS_LMM_RSS_MB']:.2f}", f"{sp:.2f}× faster than GEMMA"])
    add_styled_table(
        doc,
        "Table 3. Standalone computational benchmarks on pre-QC BAAP_clean subsets measured uniformly via GNU /usr/bin/time -v inside customgwas:v1.1-mgg (sha256:189b4a69, 24 vCPU host). Complete parity and scaling metrics are provided in Online Resource S3.",
        ["Phase", "Dataset (Pre-QC, n=247)", "SNPs", "Implementation", "Wall Time / CPU-s", "OS Max RSS (MB)", "Speed Ratio / Notes"],
        t3_rows,
        col_widths=[0.82, 0.90, 0.74, 1.50, 0.95, 0.88, 1.36], font_pt=7.9
    )

    add_heading_p(doc, "3.2 Numerical Parity Verification Across statsmodels, PLINK, Exact GLS, and GEMMA", 2)
    add_body_p(
        doc,
        f"Direct verification of gwas_models.run_gwas_naive against statsmodels.api.OLS across a 1,000-SNP BAAP subset confirmed floating-point equivalence (max |ΔP| = {fwl_check['max_abs_delta_p']:.2e}, max |Δ(-log10 P)| = {fwl_check['max_abs_delta_neglog10P']:.2e}). "
        "Across full post-QC panels (Figure 6A; Online Resource S3B), CustomGWAS Naive GLM and PCA-GLM agreed with matched PLINK --linear runs to PLINK's 4-significant-digit printed precision on -log10(P): "
        "FT10 (203,813 SNPs) achieved Naive R² = 0.9999999986 (rounds to 0.999999999; median |Δ(-log10 P)| = 2.31e-5, max |Δ| = 2.16e-4, top-100 overlap = 100/100, λ_PLINK = 3.4892 vs. λ_Custom = 3.4885) and "
        f"PCA-GLM R² = 0.9999999924 (median |Δ| = 2.00e-5, max |Δ| = 2.16e-4, top-100 overlap = 100/100, λ_PLINK = 1.0881 vs. λ_Custom = 1.0880); BAAP (1,983,910 SNPs) achieved Naive R² = 0.9999999996 (median |Δ| = 2.46e-5, max |Δ| = 2.17e-4, top-100 overlap = 99/100, λ_PLINK = 8.2876 vs. λ_Custom = 8.2877) and PCA-GLM R² = 0.9999999925 (moreover, against 6-digit PLINK 2.00a6 --glm output on BAAP 2M pre-QC, R² = {g2m['PLINK2_R2_neglog10P']:.14f} with max |Δ(-log10 P)| = {g2m['PLINK2_Max_abs_delta_neglog10P']:.2e}, proving the 10⁻⁴ bound against PLINK 1.9 is strictly ASCII rounding)."
    )
    add_body_p(
        doc,
        "For mixed models, GLS projection within CustomGWAS single-δ P3D LMM matched an independent dense Exact GLS solver evaluated under identical null-model covariance V = K + δ I to floating-point precision "
        f"(FT10 n = {gls_ft['n_tested']:,} SNPs at δ = {gls_ft['delta_null']:.4f}: median |Δ(-log10 P)| = {gls_ft['median_abs_delta_neglog10P']:.2e}, max |Δ| = {gls_ft['max_abs_delta_neglog10P']:.2e}; "
        f"BAAP n = {gls_baap['n_tested']:,} SNPs at δ = {gls_baap['delta_null']:.4f}: median |Δ| = {gls_baap['median_abs_delta_neglog10P']:.2e}, max |Δ| = {gls_baap['max_abs_delta_neglog10P']:.2e}). "
        "To evaluate the P3D fixed-δ approximation itself, we compared full post-QC scans against GEMMA 0.98.5 -lmm 1 (exact per-SNP REML, where l_remle spans 0.492–12.675 across first 50k FT10 SNPs and 0.014–0.477 across BAAP) using identical exported VanRaden GRMs and aligned PCs (Figure 6B): "
        "FT10 yielded R² = 0.9754 (Spearman ρ = 0.9810, median |Δ| = 0.0276, p90 = 0.1014, p99 = 0.3001, max |Δ| = 2.619, top-100 overlap = 74/100, λ_GEMMA = 1.009 vs. λ_Custom = 0.952), and "
        "BAAP yielded R² = 0.9842 (ρ = 0.9890, median |Δ| = 0.0246, p90 = 0.0776, p99 = 0.2326, max |Δ| = 1.341, top-100 overlap = 69/100, λ_GEMMA = 1.000 vs. λ_Custom = 0.943); unmatched GEMMA -gk 1 IBS runs gave R² = 0.9750 (FT10) and 0.9793 (BAAP)."
    )
    add_figure_block(
        doc,
        [(FIG_DIR / "Figure_6A_GLM_Parity.png", "(A)", 3.15), (FIG_DIR / "Figure_6B_LMM_Parity.png", "(B)", 3.15)],
        f"Figure 6. Numerical concordance and method agreement on the -log10(P) scale across all 1,983,910 matched post-QC BAAP SNPs. (A) Hexbin log-density comparison of CustomGWAS Naive GLM (FWL) against PLINK v1.9.3-dev (--linear): printed-precision R² = 0.9999999996, ρ = 0.999999998, median |Δ| = 2.46e-5, max |Δ| = 2.17e-4. (B) CustomGWAS single-δ P3D LMM (δ = 2.500; Exact GLS linear-algebra match <= {gls_baap['max_abs_delta_neglog10P']:.2e}) vs. GEMMA 0.98.5 (-lmm 1 per-SNP REML, matched K + 5 PCs): between-method agreement R² = 0.9842, ρ = 0.9890, median |Δ| = 0.0246, p99 = 0.233, max |Δ| = 1.341, top-100 overlap = 69/100."
    )

    add_heading_p(doc, "3.3 Statistical Calibration and Candidate-Proximity Audit: Arabidopsis FT10", 2)
    add_body_p(
        doc,
        "In the initial manuscript draft, FT10 QQ plots came from a legacy 200,155-SNP run (yielding λ_Naive ≈ 3.11 under that variant set, alongside fixed 5 PCs at λ_PCA ≈ 1.18 and duplicate EMMAX/LMM curves both at λ = 0.964) while the text reported 203,813 SNPs and strong locus claims at SVP and CPL3. "
        "In this revision, the entire FT10 pipeline was re-executed cleanly from one consistent 203,813-SNP post-QC matrix (n = 194, Horn PA retaining 42/50 PCs at seed=42 with a narrow 0.07% threshold margin [PC42 obs = 551.577 > thr = 551.183]; 427.7 s / 7.1 min, 7.14 GB RSS) separating single-δ P3D LMM from LOCO-LMM: the variant-set update shifted λ_Naive (3.11 -> 3.488), 42 Horn-PA PCs shifted λ_PCA (1.18 -> 1.088, expected residual inflation with 42 PCs on 194 accessions), and LMM separation resolved 0.964 into P3D LMM (0.952, δ = 0.2618) and LOCO-LMM (0.977, δ_c 0.2475–0.2786; Figure 4A). "
        "Importantly, this consistent 42-PC run does not reproduce the initial submission's biological-recovery claim at SVP and CPL3 (Figure 4B): no variant cleared strict Bonferroni significance (2.45e-7), and LD clumping identified one suggestive locus at Chr4_486261 (P_LOCO = 1.01e-6, q = 0.206, β = +7.17 ± 1.41 days) lying intragenically (0 bp) inside AT4G01130 (GDSL-like Lipase/Acylhydrolase protein; ~25.0 kb downstream of CPL3 [AT4G01060] and ~214.8 kb downstream of FRI [AT4G00650]), "
        "while chromosome 2 showed only sub-threshold proximity ~84.7 kb upstream of SVP (Chr2_9494980, P_LOCO = 7.59e-5; Chr2_9587338 3.4 kb downstream attenuated from P_naive = 1.55e-5 to P_LOCO = 4.28e-3). Positive Bonferroni biological locus recovery in this revision therefore rests on 3KRG OsBT and BAAP multi-locus analyses (§3.4–§3.5). "
        "A pre-planned Box–Cox sensitivity run (424.8 s, where Shapiro–Wilk P = 0.0001 remained skewed, λ_GC = 3.071 Naive -> 1.113 PCA -> 0.948 LMM -> 0.967 LOCO-LMM) highlighted Chr3_6216855 (P_LOCO = 5.69e-6, q = 0.705, 621 bp from ath-MIR3440b / 2,051 bp from LST8-1) and Chr4_486261 (P_LOCO = 6.91e-6); raw FT10 was kept primary to preserve interpretable days-to-flowering units."
    )
    add_figure_block(
        doc,
        [(FIG_DIR / "Figure_4A_FT10_QQ.png", "(A)", 3.1), (FIG_DIR / "Figure_4B_FT10_Manhattan.png", "(B)", 3.3)],
        "Figure 4. Arabidopsis thaliana FT10 calibration and candidate-proximity audit (consistent 203,813-SNP post-QC run, n = 194, Horn PA k = 42 PCs). (A) Comparative QQ plot showing observed calibration across Naive GLM (λ_GC = 3.488), PCA-GLM (1.088), LMM (Single-δ P3D, 0.952), and LOCO-LMM (0.977). (B) LOCO-LMM Manhattan plot for raw FT10 highlighting suggestive Chr4_486261 (P = 1.01e-6, q = 0.206; AT4G01130 0 bp, ~25.0 kb CPL3 / ~214.8 kb FRI), sub-threshold Chr2_9494980 (~84.7 kb SVP; no Bonferroni replication), and Box–Cox sensitivity callout."
    )

    add_heading_p(doc, "3.4 Rice BAAP 2M Multi-Model Comparison and Integrated R Outputs", 2)
    add_body_p(
        doc,
        "Evaluating BAAP Mn1_AWD_Grain (n = 247, 1,983,910 post-QC SNPs, fixed 5 PCs; total workflow 105.5 min, peak RSS 24.79 GB) across identical post-QC inputs highlighted both cross-model behavior and algorithm-specific sensitivity limits (Figure 5A). "
        "Naive GLM (λ_GC = 8.288) inflated heavily; PCA-GLM showed mild residual inflation (1.111); and LMM (0.943, δ = 2.500) and LOCO-LMM (1.022) calibrated cleanly, localizing the top single-locus peak inside Os08g0282200 (0 bp: LMM 8:11078180 P = 1.20e-6; LOCO 8:11078164 P = 1.63e-6; Figure 5B) alongside suggestive Norton et al. (2018) intervals on Chr4 (4:19443586, P_LOCO = 1.06e-5, 8,244 bp from Os04g0395100) and Chr10 (10:10258364, P_LOCO = 1.06e-5, Os10g0344550 0 bp). "
        "Critically, inspectable R execution logs showed that both FarmCPUpp (iteration 2: 'Top SNPs have too small effects. Setting seqQTN to NULL.') and BLINK (iteration 2: 'Top snps have little effect, set seqQTN to NULL!') selected zero pseudo-QTNs on BAAP; consequently, FarmCPUpp returned per-SNP P-values identical to PCA-GLM (max |ΔP| = 1.35e-13, λ = 1.111, lead 8:11078164 P = 1.11e-6) and BLINK returned a monotone linear rescale of -log10(P_PCA) (r = 1.0000, slope = 0.927, λ = 0.984, P = 3.00e-6). "
        f"They are therefore reported transparently as baseline PC scans rather than converged multi-locus detections. By contrast, Empirical Bayes multi-locus QTN frameworks genuinely resolved multiple candidate loci on the exact same inputs (Figure 7A): mrMLM (36.37 min) detected 21 QTNs (lead 10:10324902, LOD = 9.04, P = 1.11e-10, 12,475 bp from Os10g0345600), and Fast3VmrMLM (svpal = 0.05 auto-selected for n<1,000, filtering 1,983,910 SNPs to 4,122 stage-1 candidates in 62.66 s and 1.54 GB OS Max RSS) identified 30 joint-model QTNs including EP3 (Os02g0260200, 4,067 bp, joint LOD = 122.22, marginal PVE = 2.08%, P = {baap_f3_min_p:.2e}), Chr11 (11:13170766, joint LOD = 55.63; 426.8 kb from mrMLM 11:12743927), and HAK1 (Os04g0401700, 0 bp, LOD = 5.37). Specifically at EP3 (2:9037997, MAF = 0.0668 with 33 heterozygous carriers and 214 homozygotes for the major allele [no minor-allele homozygotes] across n = 247), Fast3VmrMLM stage-1 single-locus scanning yielded marginal Wald = 35.56 (P = 1.89e-8; compared with single-locus P_PCA = 2.70e-5 and P_LMM = 7.40e-5), whereas jointly conditioning on 29 co-fitted QTNs sharply reduced residual error variance to raise the conditional likelihood ratio (LOD = 122.22, P = 2.04e-124) even as low minor-allele frequency and multi-QTN variance partitioning kept single-QTN PVE at 2.08%. Note that single-locus scans on BAAP returned no Bonferroni-significant variants (min P_LMM = 1.20e-6), so candidate recovery on BAAP rests primarily on these multi-locus QTN frameworks."
    )
    add_figure_block(
        doc,
        [(FIG_DIR / "Figure_5A_BAAP_QQ.png", "(A)", 3.1), (FIG_DIR / "Figure_5B_BAAP_Manhattan.png", "(B)", 3.3)],
        "Figure 5. Rice BAAP Mn1_AWD_Grain validation across shared post-QC inputs (n = 247, 1,983,910 SNPs, 5 PCs). (A) Comparative QQ plot across genome-wide P-value scans; FarmCPUpp (seqQTN=NULL, identical to PCA-GLM λ = 1.111) and BLINK (seqQTN=NULL, monotone base-scan rescale λ = 0.984) are explicitly labeled alongside Naive GLM (8.288), P3D LMM (0.943), and LOCO-LMM (1.022), while QTN-only mrMLM/Fast3VmrMLM are excluded. (B) LOCO-LMM Manhattan plot annotating Os08g0282200 (0 bp) and Norton et al. (2018) Chr4/Chr10 QTL windows."
    )

    add_heading_p(doc, "3.5 3KRG Multi-Locus Concordance and 10,000 × 1,000,000 Scalability Evaluation", 2)
    add_body_p(
        doc,
        "On 3KRG CULT_REPRO (3,024 loaded -> 1,466 post-QC aligned samples × 163,632 SNPs, 2.17% missingness, Horn PA hitting the 50/50 PC cap [PC50 obs = 144.279 > thr = 61.313]; 30.7 min total, 31.73 GB Python RSS), genomic inflation declined from Naive GLM (λ_GC = 24.433, 51,085 Bonferroni hits) through PCA-GLM (1.294) down to P3D LMM (0.972, δ = 1.746) and LOCO-LMM (1.078). "
        "Native LD clumping (P_clump <= 1e-5 window) returned 3 top clumped loci on Chr1, led by two Bonferroni-significant signals (< 3.06e-7): Os01g0899425 (P_LMM = 3.45e-8, 975 bp) and OsBT (Os01g0908200, 0 bp, P_LMM = 6.75e-8, P_LOCO = 4.11e-8; Figure 7B), alongside suggestive SNP 37876212 (P_LMM = 4.08e-6, 5,887 bp from Os01g0873300). "
        f"Notice mrMLM also peaked genome-wide at OsBT (39548506, joint LOD = 11.26, P = 5.94e-13). Across 12 chromosomes, mrMLM (38 QTNs in 17.79 min) and Fast3VmrMLM (svpal = 0.01 auto-selected for n<4,000; 56 QTNs, lead Chr1 39742801 joint LOD = 31.82 and P = {kr3_f3_min_p:.2e}, in 25.45 s standalone / 27.73 s pipeline wrapper and 2.07 GB OS Max RSS) shared 4 identical 0-bp hits and 20 cross-method locus pairs within ±1 Mb (covering 12/38 mrMLM QTNs). "
        "Finally, on the PLINK 1.9 (--dummy) 10,000 × 1,000,000 synthetic cohort (1% missing calls, 3 synthetic random covariates, svpal = 1e-5, 16 threads; Figure 7C), Fast3VmrMLM completed in 943.85 s (15.73 min) using 17,422.98 MB (17.02 GB) OS Max RSS and recovered all 5/5 large-effect planted QTNs (0.6 SD each; joint LOD 614.96–665.89, P < 1e-300 [IEEE-754 float64 underflow], PVE 2.80–3.05% each; Table 4)."
    )
    add_figure_block(
        doc,
        [(FIG_DIR / "Figure_7_Multilocus_and_Scale.png", "", 6.4)],
        "Figure 7. Multi-locus QTN integration and Fast3VmrMLM v3.0 scalability. (A) BAAP 2M mrMLM (21 QTNs, blue) vs. Fast3VmrMLM (30 QTNs, svpal = 0.05, red) joint-model LODs highlighting EP3, HAK1, and Chr10/11 QTNs. (B) 3KRG CULT_REPRO Chr 1 peak (LOCO-LMM λ_GC = 1.078) recovering Os01g0899425 and OsBT (0 bp, P_LOCO = 4.11e-8, mrMLM LOD = 11.26) alongside 4 exact 0-bp and 20 proximate QTN pairs (<= 1 Mb, svpal = 0.01). (C) Wall-clock runtime (log scale) and /usr/bin/time -v OS Max RSS contrasting mrMLM vs. Fast3VmrMLM plus synthetic 10,000 × 1,000,000 recovery (5/5 planted 0.6 SD QTNs)."
    )

    add_styled_table(
        doc,
        "Table 4. Summary of biological findings, inflation calibration, GFF3 candidate annotations, and Fast3VmrMLM scaling across all real and simulated cohorts.",
        ["Cohort (n × Post-QC p)", "PC Control", "λ_GC (Naive / PCA / LMM / LOCO)", "Key Loci / Joint QTNs & GFF3 Distance", "Multi-Locus / Scaling Highlight"],
        [
            ["FT10 Raw (194 × 203,813)", "Horn PA: 42/50", "3.488 / 1.088 / 0.952 / 0.977", "No Bonf. hit; Chr4_486261 (P_LOCO=1.01e-6, q=0.206; AT4G01130 0 bp, ~25 kb CPL3)", "SVP 84.7 kb away (P=7.59e-5; no Bonf. replication)"],
            ["FT10 Box-Cox (194 × 203,813)", "Horn PA: 42/50", "3.071 / 1.113 / 0.948 / 0.967", "Chr3_6216855 (P=5.69e-6; LST8-1 2,051 bp); Chr4_486261", "Sensitivity check (post-transform Shapiro P=1e-4)"],
            ["BAAP 2M (247 × 1,983,910)", "Fixed: 5", "8.288 / 1.111 / 0.943 / 1.022 (BLINK 0.984/FarmCPU 1.111 seqQTN=NULL)", "Os08g0282200 (0 bp); EP3 (4,067 bp, LOD=122.22); HAK1 (0 bp)", "mrMLM 21 (36.4m) vs Fast3 30 QTNs (62.7s, svpal=0.05)"],
            ["3KRG (1,466 × 163,632)", "Horn PA: 50 (cap)", "24.433 / 1.294 / 0.972 / 1.078", "2 Bonf. Chr1: OsBT (0 bp, P_LOCO=4.11e-8), Os01g0899425; 3 clumps", "mrMLM 38 vs Fast3 56 QTNs (25.5s, svpal=0.01, 4 exact)"],
            ["Synthetic 10k × 1M (10,000 × 1M)", "3 random covs (no PCA)", "QTN-level (Fast3VmrMLM v3.0, svpal=1e-5)", "5/5 exact causal QTNs (0.6 SD each; joint LOD 615-666, P<1e-300 [underflow])", "PLINK 1.9 --dummy; 943.85 s (15.73 min), 17.02 GB RSS"],
        ],
        col_widths=[1.35, 0.88, 1.58, 1.84, 1.4], font_pt=8.0
    )

    add_heading_p(doc, "4. Discussion", 1)
    add_heading_p(doc, "4.1 Workflow Integration and Positioning Among GWAS Tools", 2)
    add_body_p(
        doc,
        "Rather than proposing new estimation equations, CustomGWAS contributes end-to-end engineering unification over a single reproducible post-QC data contract. Compared with earlier integrative desktop GUIs such as IPGWAS (Fan and Song, 2012), "
        "CustomGWAS adds Docker containerization, mixed and multi-locus models, and programmatic JSON/PDF audit snapshots; compared with MultiGWAS (Garreta et al., 2021) and H3AGWAS (Brandenburg et al., 2022), CustomGWAS specifically bridges "
        "single-notebook parameter configuration across Python FWL/P3D kernels, patched FarmCPUpp, BLINK, mrMLM, and isolated R 4.3.3 Fast3VmrMLM v3.0 execution (Online Resource S1). Standalone parity scripts (benchmarks/) and verification scripts (reproducibility/) reside cleanly outside the Docker build and runtime notebook path."
    )
    add_heading_p(doc, "4.2 Computational Trade-Offs and n-Dependent Memory Requirements", 2)
    add_body_p(
        doc,
        f"Re-benchmarking inside the 24-vCPU Docker container revealed an explicit three-way trade-off among single-threaded PLINK 1.9, multi-threaded C++ PLINK 2.00a6, GEMMA, and vectorized Python: multi-threaded OpenBLAS matrix projection enables CustomGWAS FWL and P3D kernels to outperform single-threaded PLINK 1.9 ({g2m['CustomGWAS_Time_s']:.2f} s vs. {g2m['PLINK_Time_s']:.2f} s wall time at 2M, trading {g2m['CustomGWAS_CPU_s']:.1f} vs. {g2m['PLINK_CPU_s']:.1f} CPU-s) and per-SNP REML GEMMA ({l500k['CustomGWAS_LMM_Time_s']:.2f} s [{l500k['CustomGWAS_LMM_CPU_s']:.1f} CPU-s] vs. {l500k['GEMMA_Total_Time_s']:.2f} s [{l500k['GEMMA_CPU_s']:.1f} CPU-s] at 500k), "
        f"while multi-threaded SIMD PLINK 2.00a6 remains {g2m['CustomGWAS_Time_s']/g2m['PLINK2_Time_s']:.1f}× faster than dense Python on additive GLM ({g2m['PLINK2_Time_s']:.2f} s, {g2m['PLINK2_RSS_MB']:.1f} MB). "
        f"Practically, in-memory float64 array memory scales with both sample count n and marker count p as roughly 3–4 × (n × p × 8 bytes) across QC, imputation, GRM/LOCO slices, and regression copies: n = 247 × 2M requires ~14–25 GB ({g2m['CustomGWAS_RSS_MB']/1024:.2f} GB standalone GLM; 24.79 GB full pipeline), whereas n = 1,466 × 164k (3KRG) already reached 31.73 GB process RSS (27.17 GB Python heap), and n = 10,000 × 1M requires 80 GB per raw float64 matrix copy (~240–320 GB peak). Users should size RAM by n × p × 8 bytes × 4 (using >= 32–48 GB for 1,500-sample panels), enable FORCE_FLOAT32=True / LOW_RAM_MODE=True on memory-constrained machines, or route 10,000+-sample panels directly through Fast3VmrMLM's BEDMatrix streaming (17.02 GB Max RSS at 10,000 × 1,000,000)."
    )
    add_heading_p(doc, "4.3 Limitations and Scope", 2)
    add_body_p(
        doc,
        f"Several limitations warrant explicit recognition: (1) Single-δ P3D vs. per-SNP REML: while exact against dense GLS at the null covariance (<= {gls_ft['max_abs_delta_neglog10P']:.2e}), P3D fixes δ and diverges from GEMMA per-SNP REML on markers with strong variance leverage (69–74% top-100 overlap despite ρ >= 0.981; max |Δ(-log10 P)| up to 2.62 on FT10). "
        "(2) Data & imputation scope: Table 3's raw-speed LMM comparison uses zero PCs and differs in GRM definition (-gk 1 IBS vs. VanRaden), default R exports use pre-imputation/mean calls unless Beagle 5.5 is enabled, and Phase 1 contrasts 24-vCPU BLAS against both single-threaded PLINK 1.9 and 24-thread PLINK 2.00a6 (where C++ SIMD remains ~23× faster in wall time and ~15× lower in CPU-seconds). "
        "(3) Parameter & prior sensitivity: Horn's parallel analysis depends on RANDOM_SEED and permutation count near tight eigenvalue cutoffs (0.07% margin at FT10 PC42) and caps at 50 PCs by default (3KRG), while Fast3VmrMLM QTN counts depend on stage-1 svpal selection priors, Box–Cox need not achieve strict normality (Shapiro–Wilk P = 0.0001 on FT10), and weakly powered panels can trigger seqQTN = NULL in BLINK/FarmCPUpp (BAAP 2M). "
        "(4) Physical GFF3 & simulation scope: local GFF3 annotation captures coordinate proximity rather than causal validation, our FarmCPUpp Eigen patch under RcppEigen 0.5.0.1-1 is verified locally via stats::lm() checks pending upstream submission, and the 10k × 1M synthetic benchmark planted strong 0.6 SD additive effects to verify computational scaling rather than low-heritability detection power."
    )

    add_heading_p(doc, "5. Statements and Declarations", 1)
    add_body_p(doc, "Funding: This work was supported by the Anusandhan National Research Foundation (ANRF) under the Core Research Grant programme (Sanction Order No. CRG/2023/001238).")
    add_body_p(doc, "Competing Interests: The authors declare that they have no competing interests.")
    add_body_p(doc, "Data Availability: All datasets analyzed are publicly available: Arabidopsis thaliana AtPolyDB FT10 (Atwell et al., 2010), rice BAAP Mn1_AWD_Grain (Norton et al., 2018; 260-accession, 2,000,735-variant BAAP_clean panel), and the 3,000 Rice Genomes / Rice SNP-Seek 404k core SNP panel base_filtered_v0.7_0.8_10kb_1_0.8_50_1 (Alexandrov et al., 2015; Mansueto et al., 2017; Wang et al., 2018) paired with continuous CULT_REPRO culm length (cm) at reproductive stage (IRRI Genebank / Genesys PGR characterization descriptor cult_repro, https://www.genesys-pgr.org; phenotype_3KRG_continuous.csv). Online Resource 1 provides Supplementary Tables S1–S3.")
    add_body_p(doc, "Code Availability: Source code, Docker recipes (environment image customgwas:v1.1-mgg digest sha256:189b4a692738, bind-mounting repository at /work), revision configurations, and reproducibility/verification scripts (benchmarks/ and reproducibility/) are available at https://github.com/the-swanky-shinigami/CustomGWAS (branch mgg-revision, tag v1.1-mgg upon publication; prior preprint release archived at Zenodo https://doi.org/10.5281/zenodo.21488042, with matching v1.1-mgg Zenodo snapshot deposited from the final pushed tag before publication).")

    add_heading_p(doc, "References", 1)
    for ref in [
        "Alexandrov N, Tai S, Wang W, et al (2015) SNP-Seek database of SNPs derived from 3000 rice genomes. Nucleic Acids Res 43:D1023–D1027. https://doi.org/10.1093/nar/gku1039",
        "Atwell S, Huang YS, Vilhjálmsson BJ, et al (2010) Genome-wide association study of 107 phenotypes in Arabidopsis thaliana inbred lines. Nature 465:627–631. https://doi.org/10.1038/nature08800",
        "Bradbury PJ, Zhang Z, Kroon DE, et al (2007) TASSEL: software for association mapping of complex traits in diverse samples. Bioinformatics 23:2633–2635. https://doi.org/10.1093/bioinformatics/btm308",
        "Brandenburg J-T, Clark L, Botha G, et al (2022) H3AGWAS: a portable workflow for genome wide association studies. BMC Bioinformatics 23:498. https://doi.org/10.1186/s12859-022-05034-w",
        "Browning BL, Browning SR (2016) Genotype imputation with millions of reference samples. Am J Hum Genet 98:116–126. https://doi.org/10.1016/j.ajhg.2015.11.020",
        "Fan Y-H, Song Y-Q (2012) IPGWAS: an integrated pipeline for rational quality control and association analysis of genome-wide genetic studies. Biochem Biophys Res Commun 422:363–368.",
        "Garreta L, Cerón-Souza I, Palacio MR, Reyes-Herrera PH (2021) MultiGWAS: an integrative tool for genome wide association studies in tetraploid organisms. Ecol Evol 11:7411–7426. https://doi.org/10.1002/ece3.7572",
        "Grimm DG, Roqueiro D, Salomé PA, et al (2017) easyGWAS: a cloud-based platform for comparing the results of genome-wide association studies. Plant Cell 29:5–19. https://doi.org/10.1105/tpc.16.00551",
        "Horn JL (1965) A rationale and test for the number of factors in factor analysis. Psychometrika 30:179–185. https://doi.org/10.1007/BF02289447",
        "Huang M, Liu X, Zhou Y, et al (2019) BLINK: a package for the next level of genome-wide association studies with both individuals and markers in the millions. GigaScience 8:giy154. https://doi.org/10.1093/gigascience/giy154",
        "Kang HM, Sul JH, Service SK, et al (2010) Variance component model to account for sample structure in genome-wide association studies. Nat Genet 42:348–354. https://doi.org/10.1038/ng.548",
        "Kusmec A, Schnable PS (2018) FarmCPUpp: efficient large-scale genomewide association studies. Plant Direct 2:e00053. https://doi.org/10.1002/pld3.53",
        "Lipka AE, Tian F, Wang Q, et al (2012) GAPIT: genome association and prediction integrated tool. Bioinformatics 28:2397–2399. https://doi.org/10.1093/bioinformatics/bts444",
        "Liu X, Huang M, Fan B, et al (2016) Iterative usage of fixed and random effect models for powerful and efficient genome-wide association studies. PLoS Genet 12:e1005767. https://doi.org/10.1371/journal.pgen.1005767",
        "Mansueto L, Fuentes RR, Borja FN, et al (2017) Rice SNP-seek database update: new SNPs, indels, and queries. Nucleic Acids Res 45:D1075–D1081. https://doi.org/10.1093/nar/gkw1135",
        "Norton GJ, Travis AJ, Douglas A, et al (2018) Genome wide association mapping of grain and straw biomass traits in the rice Bengal and Assam Aus Panel (BAAP) grown under alternate wetting and drying and permanently flooded irrigation. Front Plant Sci 9:1223. https://doi.org/10.3389/fpls.2018.01223",
        "Purcell S, Neale B, Todd-Brown K, et al (2007) PLINK: a tool set for whole-genome association and population-based linkage analyses. Am J Hum Genet 81:559–575. https://doi.org/10.1086/519795",
        "VanRaden PM (2008) Efficient methods to compute genomic predictions. J Dairy Sci 91:4414–4423. https://doi.org/10.3168/jds.2007-0980",
        "Wang J, Zhang Z (2021) GAPIT Version 3: boosting power and accuracy for genomic association and prediction. Genomics Proteomics Bioinformatics 19:629–640. https://doi.org/10.1016/j.gpb.2021.08.005",
        "Wang J-T, Chen Y, Shu G, et al (2025) Fast3VmrMLM: a fast algorithm that integrates genome-wide scanning with machine learning to accelerate gene mining and breeding by design for polygenic traits in large-scale GWAS datasets. Plant Commun 6:101385. https://doi.org/10.1016/j.xplc.2025.101385",
        "Wang S-B, Feng J-Y, Ren W-L, et al (2016) Improving power and accuracy of genome-wide association studies via a multi-locus mixed linear model methodology. Sci Rep 6:19444. https://doi.org/10.1038/srep19444",
        "Wang W, Mauleon R, Hu Z, et al (2018) Genomic variation in 3,010 diverse accessions of Asian cultivated rice. Nature 557:43–49. https://doi.org/10.1038/s41586-018-0063-9",
        "Yin L, Zhang H, Tang Z, et al (2021) rMVP: a memory-efficient, visualization-enhanced, and parallel-accelerated tool for genome-wide association study. Genomics Proteomics Bioinformatics 19:619–628. https://doi.org/10.1016/j.gpb.2020.10.007",
        "Zhou X, Stephens M (2012) Genome-wide efficient mixed-model analysis for association studies. Nat Genet 44:821–824. https://doi.org/10.1038/ng.2310",
    ]:
        add_body_p(doc, ref)

    add_heading_p(doc, "Supplementary Material Captions (Online Resource 1)", 1)
    add_body_p(doc, "Online Resource S1 (Sheet S1): Feature-level comparison of CustomGWAS (v1.1-mgg) against IPGWAS, MultiGWAS, H3AGWAS, GAPIT, TASSEL 5, rMVP, and easyGWAS.")
    add_body_p(doc, "Online Resource S2 (Sheet S2): Validation datasets overview across Arabidopsis FT10 (raw & Box–Cox sensitivity), Rice BAAP 2M, Rice 3KRG CULT_REPRO, and PLINK 1.9 (--dummy) 10,000 × 1,000,000 scalability cohorts.")
    add_body_p(doc, "Online Resource S3 (Sheet S3): Containerized resource benchmarks (/usr/bin/time -v), full-panel parity vs. statsmodels/PLINK/Exact GLS/GEMMA, Fast3VmrMLM scaling, and locked software version manifest.")

    doc.save(CLEAN_DOCX)
    print(f"Saved clean revised manuscript -> {CLEAN_DOCX}")

    if (OUT_DIR / "Cover_Letter.md").exists():
        md_to_docx(OUT_DIR / "Cover_Letter.md", OUT_DIR / "Cover_Letter.docx")
    if (OUT_DIR / "Point_by_Point_Response.md").exists():
        md_to_docx(OUT_DIR / "Point_by_Point_Response.md", OUT_DIR / "Point_by_Point_Response.docx")
    print("Exported Cover_Letter.docx and Point_by_Point_Response.docx")


if __name__ == "__main__":
    main()
