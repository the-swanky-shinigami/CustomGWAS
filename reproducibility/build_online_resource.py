#!/usr/bin/env python3
"""Build synchronized Online_Resource_Revised.xlsx (Sheets S1, S2, S3) directly from archived evidence."""

from __future__ import annotations

import json
from pathlib import Path

import openpyxl
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
MGG_DIR = REPO_ROOT.parent
EVIDENCE_DIR = MGG_DIR / "evidence"
OUT_XLSX = MGG_DIR / "response" / "Online_Resource_Revised.xlsx"


def style_header_row(ws, row_idx: int, max_col: int, fill_hex: str = "1E3A8A") -> None:
    fill = PatternFill("solid", fgColor=fill_hex)
    font = Font(name="Calibri", size=11, bold=True, color="FFFFFF")
    thin = Side(style="thin", color="CBD5E1")
    border = Border(left=thin, right=thin, top=thin, bottom=thin)
    for c in range(1, max_col + 1):
        cell = ws.cell(row_idx, c)
        cell.fill = fill
        cell.font = font
        cell.border = border
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    ws.row_dimensions[row_idx].height = 28


def style_title_banner(ws, row_idx: int, max_col: int, text: str, bg_hex: str = "EFF6FF") -> None:
    ws.merge_cells(start_row=row_idx, start_column=1, end_row=row_idx, end_column=max_col)
    cell = ws.cell(row_idx, 1, text)
    cell.font = Font(name="Calibri", size=11, bold=True, color="0F172A")
    cell.fill = PatternFill("solid", fgColor=bg_hex)
    cell.alignment = Alignment(horizontal="left", vertical="center", wrap_text=True)
    ws.row_dimensions[row_idx].height = 36


def style_data_rows(ws, start_row: int, end_row: int, max_col: int, left_cols: tuple[int, ...] = (1,)) -> None:
    thin = Side(style="thin", color="E2E8F0")
    border = Border(left=thin, right=thin, top=thin, bottom=thin)
    alt_fill = PatternFill("solid", fgColor="F8FAFC")
    for r in range(start_row, end_row + 1):
        max_lines = 1
        for c in range(1, max_col + 1):
            cell = ws.cell(r, c)
            val = "" if cell.value is None else str(cell.value)
            max_lines = max(max_lines, val.count("\n") + 1, (len(val) // 36) + 1)
            cell.font = Font(name="Calibri", size=10.5, bold=(c == 1))
            cell.border = border
            if r % 2 == 1:
                cell.fill = alt_fill
            cell.alignment = Alignment(
                horizontal="left" if c in left_cols else "center",
                vertical="center",
                wrap_text=True,
            )
        ws.row_dimensions[r].height = max(22, min(105, max_lines * 15))


def set_widths(ws, widths: list[int]) -> None:
    for idx, w in enumerate(widths, start=1):
        ws.column_dimensions[get_column_letter(idx)].width = w


def main() -> None:
    OUT_XLSX.parent.mkdir(parents=True, exist_ok=True)
    wb = openpyxl.Workbook()

    ft_raw = json.loads((EVIDENCE_DIR / "FT10_rev" / "config_snapshot.json").read_text())
    ft_box = json.loads((EVIDENCE_DIR / "FT10_boxcox_sensitivity" / "config_snapshot.json").read_text())
    baap_cfg = json.loads((EVIDENCE_DIR / "BAAP_rev" / "config_snapshot.json").read_text())
    kr3_cfg = json.loads((EVIDENCE_DIR / "3KRG_rev" / "config_snapshot.json").read_text())
    p_ft = json.loads((EVIDENCE_DIR / "parity" / "FT10" / "parity_summary.json").read_text())["results"]
    gls_ft = json.loads((EVIDENCE_DIR / "parity" / "FT10" / "gls_null_cov_check.json").read_text())
    p_baap = json.loads((EVIDENCE_DIR / "parity" / "BAAP" / "parity_summary.json").read_text())["results"]
    gls_baap = json.loads((EVIDENCE_DIR / "parity" / "BAAP" / "gls_null_cov_check.json").read_text())
    fwl_check = json.loads((EVIDENCE_DIR / "benchmarks" / "fwl_vs_sm_ols_check.json").read_text())
    glm_df = pd.read_csv(EVIDENCE_DIR / "benchmarks" / "glm_benchmark_summary.csv")
    lmm_df = pd.read_csv(EVIDENCE_DIR / "benchmarks" / "lmm_benchmark_summary.csv")
    fast3_rss = json.loads((EVIDENCE_DIR / "sim_10k_1M" / "fast3_real_datasets_rss.json").read_text())
    sim_sum = json.loads((EVIDENCE_DIR / "sim_10k_1M" / "scale_sim_summary.json").read_text())
    baap_f3_df = pd.read_csv(
        EVIDENCE_DIR / "BAAP_rev" / "BAAP_rev_20261211_124311_fast3vmrmlm_fast3vmrmlm_results.csv",
        float_precision="round_trip",
    )
    kr3_f3_df = pd.read_csv(
        EVIDENCE_DIR / "3KRG_rev" / "3KRG_rev_20261211_152536_fast3vmrmlm_fast3vmrmlm_results.csv",
        float_precision="round_trip",
    )
    baap_f3_min_p = float(baap_f3_df["p"].min())
    kr3_f3_min_p = float(kr3_f3_df["p"].min())
    baap_f3_bonf = int((baap_f3_df["p"] < 2.5e-8).sum())
    kr3_f3_bonf = int((kr3_f3_df["p"] < 3.1e-7).sum())

    # SHEET S1
    ws1 = wb.active
    ws1.title = "S1"
    s1_cols = [
        "Feature / Capability",
        "CustomGWAS (v1.1-mgg)",
        "IPGWAS (Fan & Song, 2012)",
        "MultiGWAS (Garreta et al., 2021)",
        "H3AGWAS (Brandenburg et al., 2022)",
        "GAPIT (Wang & Zhang, 2021)",
        "TASSEL 5 (Bradbury et al., 2007)",
        "rMVP (Yin et al., 2021)",
        "easyGWAS (Grimm et al., 2017)",
    ]
    style_title_banner(
        ws1, 1, len(s1_cols),
        "Supplementary Table S1. Feature-level comparison of CustomGWAS (v1.1-mgg) against earlier and contemporary GWAS workflows and packages (including IPGWAS, MultiGWAS, H3AGWAS, GAPIT, TASSEL 5, rMVP, and easyGWAS)."
    )
    ws1.append(s1_cols)
    style_header_row(ws1, 2, len(s1_cols))

    s1_rows = [
        ("Primary Execution Model", "Containerized Python + R Jupyter notebook (+ CLI runner)", "Desktop Perl/Tk GUI wrapping PLINK", "Containerized R/Java GUI + CLI for tetraploids & diploids", "Nextflow portable HPC workflow + Docker/Singularity", "R statistical package", "Java desktop GUI + CLI", "R statistical package (OpenMP C++)", "Hosted web portal (online server)"),
        ("Docker / Cross-OS Containerization", "Yes (Ubuntu 24.04 aarch64/x86_64 Docker)", "No (legacy Perl/Tk binaries)", "Yes (Docker image available)", "Yes (Docker / Singularity)", "No (manual R install)", "No (desktop Java GUI / CLI; third-party containers only)", "No (manual R/C++ build)", "Server-hosted (external infrastructure)"),
        ("Single-Control Interactive Notebook", "Yes (GWAS_Pipeline_v3.ipynb)", "No (GUI tabs)", "No (GUI / YAML CLI)", "No (Nextflow CLI config)", "No (R scripts)", "No (Java GUI / pipeline)", "No (R scripts)", "Web UI"),
        ("Integrated Pre-Association QC + Order", "Yes (Sample CR/Het -> SNP CR/HWE/MAF -> Skewness + Beagle 5.5)", "Yes (PLINK QC + strand/merging)", "Partial (basic PLINK/GWASpoly filters)", "Yes (Nextflow QC sub-workflow)", "Minimal", "Partial", "Partial", "Partial (pre-computed or basic QC)"),
        ("Automated Structure & Kinship", "Horn parallel analysis / fixed PCs + VanRaden GRM", "PLINK IBS/PCA", "STRUCTURE / PCA + kinship", "PLINK / GCTA / GEMMA", "PCA + VanRaden / Loiselle", "PCA / MDS + Centered IBS", "PCA + VanRaden GRM", "EMMAX / FaST-LMM kinship"),
        ("Linear & Mixed-Model Kernels", "Naive GLM (FWL), PCA-GLM (FWL), Single-δ P3D LMM, LOCO-LMM, Stepwise MLM", "PLINK --assoc / --linear / --logistic", "GAPIT GLM/MLM, GWASpoly, SHEsisPlus", "PLINK, GEMMA, BOLT-LMM, SAIGE, Regenie", "GLM, MLM, CMLM, ECMLM, SUPER", "GLM, MLM, CMLM", "GLM, MLM", "EMMAX, FaST-LMM"),
        ("Iterative Multi-Locus MLMs (R/Native)", "FarmCPUpp v1.2.0 (patched QuickLM.cpp), BLINK v0.1.0", "No", "GWASpoly multi-dosage", "Optional external wrappers", "FarmCPU, BLINK, MLMM", "No", "FarmCPU", "No"),
        ("Variance-Component Multi-Locus QTN Models", "mrMLM v5.0.1 & Fast3VmrMLM v3.0 (isolated R 4.3.3)", "No", "No", "No", "No", "No", "No", "No"),
        ("Shared Post-QC Multi-Model Comparison", "Yes (unified postqc PLINK/map/PCs/covar bundle shared across Python + 4 R bridges)", "No (single backend per step)", "Yes (4 tetraploid tools on unified inputs)", "Yes (parallel workflow outputs)", "Yes (across GAPIT models)", "GLM + MLM only", "Yes (3 models)", "Limited"),
        ("Post-GWAS Clumping, Gene Distance & PRS", "Native r² LD clumping, local GFF3 (0 bp+) or Ensembl REST, Holdout PRS", "Manhattan / QQ / haplotype blocks", "Venn summaries & Manhattan plots", "Clumping, finemapping, PRS modules", "Manhattan/QQ & GAPIT tables", "Manhattan/QQ & LD plots", "Manhattan/QQ plots", "Interactive portal plots & Ensembl gene lookup"),
        ("Audit Provenance & Parameter Snapshots", "Yes (config_snapshot.json, git SHA, tool versions, lambdas)", "Log file", "Config YAML + output folder", "Nextflow trace/timeline", "Session logs", "Text logs", "Session logs", "Web run history"),
    ]
    for row in s1_rows:
        ws1.append(list(row))
    style_data_rows(ws1, 3, 2 + len(s1_rows), len(s1_cols), left_cols=tuple(range(1, len(s1_cols) + 1)))
    set_widths(ws1, [28, 32, 24, 24, 24, 22, 24, 22, 22])
    ws1.freeze_panes = "B3"

    # SHEET S2
    ws2 = wb.create_sheet("S2")
    s2_cols = [
        "Aspect / Parameter",
        "Arabidopsis FT10 (Raw — Primary)",
        "Arabidopsis FT10 (Box–Cox — Sensitivity)",
        "Rice BAAP (Mn1_AWD_Grain)",
        "Rice 3KRG (CULT_REPRO)",
        "Synthetic 10k × 1M (Scalability)",
    ]
    style_title_banner(
        ws2, 1, len(s2_cols),
        "Supplementary Table S2. Overview of validation datasets, exact executed QC order/thresholds, structure control, genomic inflation (λ_GC), detected loci/QTNs, and runtime/memory metrics."
    )
    ws2.append(s2_cols)
    style_header_row(ws2, 2, len(s2_cols))

    ft_raw_lam = ft_raw["lambda_values"]
    ft_box_lam = ft_box["lambda_values"]
    baap_lam = baap_cfg["lambda_values"]
    kr3_lam = kr3_cfg["lambda_values"]

    s2_rows = [
        ("Source & Species", "AtPolyDB (call method 75; Atwell et al., 2010); A. thaliana", "Same AtPolyDB cohort; A. thaliana", "Bengal & Assam Aus Panel (BAAP_clean; Norton et al., 2018); O. sativa", "Rice SNP-Seek 404k core (base_filtered_v0.7_0.8_10kb_1_0.8_50_1; Alexandrov et al., 2015; Mansueto et al., 2017; Wang et al., 2018) + IRRI Genebank / Genesys PGR descriptor cult_repro; O. sativa", "PLINK 1.9 (--dummy 10000 1000000 0.01); polygenic additive simulation"),
        ("Trait & Normality Diagnostic", "FT10 (days to flowering at 10 °C); Shapiro–Wilk P < 1e-4 (skewed)", "Box–Cox FT10 sensitivity; post-transform Shapiro–Wilk P = 1e-4 (remained skewed)", "Mn1_AWD_Grain (grain Mn mass, Mymensingh AWD); Shapiro–Wilk P = 0.6525 (normal)", "CULT_REPRO: culm length (cm) at reproductive stage (IRRI Genebank descriptor cult_repro; n=1,507 IRIS_313 accessions, 137 integers 27–202 cm, mean 110.36, median 112 cm; Shapiro–Wilk P < 1e-4; distinct from 1–9 CUST_REPRO culm strength)", "Simulated continuous trait (y ~ N(0,1) + 5 planted QTNs @ 0.6 SD each)"),
        ("Input Genotype Matrix", "1,307 samples × 214,051 SNPs (PLINK)", "1,307 samples × 214,051 SNPs (PLINK)", "260 samples × 2,000,735 SNPs (BAAP_clean PLINK)", "3,024 samples × 404,388 SNPs (PLINK)", "10,000 samples × 1,000,000 SNPs (1% missing calls)"),
        ("Sample QC Order & Drops", "Intersect pheno (n=194); CR >= 0.95 (0 dropped); Het filter off", "Identical to Raw FT10", "Intersect pheno (n=247); CR >= 0.90 (0 dropped); Het filter off", "CR >= 0.90 (83 of 3,024 dropped pre-align); 1,466 aligned", "Pre-filtered synthetic matrix (0 dropped)"),
        ("SNP QC Order & Drops", "CR >= 0.95 (0) -> HWE off -> MAF >= 0.05 (10,238 dropped)", "Identical to Raw FT10", "CR >= 0.90 (0) -> HWE off -> MAF >= 0.05 (16,825 dropped)", "CR >= 0.90 (69,776) -> HWE off -> MAF >= 0.05 (170,980 dropped)", "1,000,000 simulated SNPs (0 dropped)"),
        ("Post-QC Analyzed Matrix", f"{ft_raw['n_samples_final']} samples × {ft_raw['n_snps_final']:,} SNPs", f"{ft_box['n_samples_final']} samples × {ft_box['n_snps_final']:,} SNPs", f"{baap_cfg['n_samples_final']} samples × {baap_cfg['n_snps_final']:,} SNPs", f"{kr3_cfg['n_samples_final']:,} samples × {kr3_cfg['n_snps_final']:,} SNPs", f"{sim_sum['n_samples']:,} samples × {sim_sum['n_snps']:,} SNPs"),
        ("Imputation Mode", "Mean imputation (Python); pre-imputation PLINK export", "Identical to Raw FT10", "Mean imputation (Python); pre-imputation PLINK export", "Mean imputation (2.17% missing); pre-imputation PLINK export", "Native Fast3VmrMLM BEDMatrix handling (1% missing)"),
        ("LD Pruning & PC Selection", f"LD prune r² > 0.5 (101,653 SNPs); Horn PA (seed=42, 50 perms, 95th pct, 0.07% margin at PC42) -> {ft_raw['num_pcs_used']} PCs", f"Horn PA -> {ft_box['num_pcs_used']} PCs", f"LD prune r² > 0.5 (252,900 SNPs); Fixed NUM_PCS = {baap_cfg['num_pcs_used']} (Norton et al.)", f"LD prune r² > 0.5 (71,384 SNPs); Horn PA hit upper cap ({kr3_cfg['num_pcs_used']}/50 PCs)", "3 simulated random covariates (N(0, 0.02^2); no PCA)"),
        ("Kinship & Single-δ REML", f"VanRaden GRM (n=194); LMM δ = {ft_raw['model_diagnostics']['lmm']['deltas']['all']['delta']:.4f}", f"LMM δ = {ft_box['model_diagnostics']['lmm']['deltas']['all']['delta']:.4f}", f"VanRaden GRM (n=247); LMM δ = {baap_cfg['model_diagnostics']['lmm']['deltas']['all']['delta']:.4f}", f"VanRaden GRM (n=1,466); LMM δ = {kr3_cfg['model_diagnostics']['lmm']['deltas']['all']['delta']:.4f}", "Fast3VmrMLM internal kinship compression"),
        ("Models Executed & Stage-1 Prior", "Naive GLM, PCA-GLM, P3D LMM, LOCO-LMM", "Naive GLM, PCA-GLM, P3D LMM, LOCO-LMM", "Naive GLM, PCA-GLM, P3D LMM, LOCO-LMM, BLINK (seqQTN=NULL), FarmCPUpp (seqQTN=NULL), mrMLM, Fast3VmrMLM (svpal=0.05)", "Naive GLM, PCA-GLM, P3D LMM, LOCO-LMM, mrMLM, Fast3VmrMLM (svpal=0.01)", "Fast3VmrMLM v3.0 (svpal=1e-5 explicit, 16 threads)"),
        ("Genomic Inflation (λ_GC)", f"Naive={ft_raw_lam['Naive GLM']:.3f}; PCA={ft_raw_lam['PCA-GLM']:.3f}; LMM={ft_raw_lam['LMM']:.3f}; LOCO={ft_raw_lam['LOCO-LMM']:.3f}", f"Naive={ft_box_lam['Naive GLM']:.3f}; PCA={ft_box_lam['PCA-GLM']:.3f}; LMM={ft_box_lam['LMM']:.3f}; LOCO={ft_box_lam['LOCO-LMM']:.3f}", f"Naive={baap_lam['Naive GLM']:.3f}; PCA={baap_lam['PCA-GLM']:.3f}; LMM={baap_lam['LMM']:.3f}; LOCO={baap_lam['LOCO-LMM']:.3f}; BLINK(base)={baap_lam['BLINK']:.3f}; FarmCPU(≡PCA)={baap_lam['FARMCPU']:.3f}", f"Naive={kr3_lam['Naive GLM']:.3f}; PCA={kr3_lam['PCA-GLM']:.3f}; LMM={kr3_lam['LMM']:.3f}; LOCO={kr3_lam['LOCO-LMM']:.3f}", "QTN-level detection (λ_GC excluded)"),
        ("Key Loci / Joint QTNs (GFF3 Dist)", "No Bonferroni hit (q=0.206 lead): Chr4_486261 (P=1.01e-6, AT4G01130 0 bp; ~25.0 kb CPL3, ~214.8 kb FRI); Chr2_9494980 ~84.7 kb from SVP (P=7.59e-5)", "2 suggestive LOCO clumps (q=0.705): Chr3_6216855 (P=5.69e-6, AT3G03625 621 bp / LST8-1 2,051 bp) & Chr4_486261 (P=6.91e-6)", f"LMM lead 8:11078180 (P=1.20e-6) / LOCO 8:11078164 (P=1.63e-6, Os08g0282200 0 bp); BLINK/FarmCPU seqQTN=NULL (base PCA scan); mrMLM 21 QTNs (10:10324902 LOD=9.04); Fast3 30 QTNs (EP3 4,067 bp MAF=0.0668 stage-1 P=1.89e-8 -> joint LOD=122.22, P={baap_f3_min_p:.2e}; HAK1 0 bp LOD=5.37)", f"3 top clumped LMM loci (2 Bonf.: Os01g0899425 P=3.45e-8 975 bp, OsBT P_LMM=6.75e-8 / P_LOCO=4.11e-8 0 bp; plus suggestive 37876212 P=4.08e-6 5,887 bp); mrMLM 38 vs Fast3 56 QTNs (min P={kr3_f3_min_p:.2e}, 4 exact 0-bp, 20 pairs <=1 Mb)", f"{sim_sum['planted_qtns_exact_recovered']}/5 planted QTNs exact recovery (snp100000..snp900000, joint LOD 614.96–665.89, P<1e-300 [float64 underflow], PVE 2.80–3.05% each)"),
        ("Wall Time & Peak RSS", f"{ft_raw['elapsed_seconds']:.1f} s (7.1 min) | {ft_raw['peak_rss_bytes']/1024**3:.2f} GB", f"{ft_box['elapsed_seconds']:.1f} s (7.1 min) | {ft_box['peak_rss_bytes']/1024**3:.2f} GB", f"{baap_cfg['elapsed_seconds']:.1f} s (105.5 min) | {baap_cfg['peak_rss_bytes']/1024**3:.2f} GB", f"{kr3_cfg['elapsed_seconds']:.1f} s (30.7 min) | {kr3_cfg['peak_rss_bytes']/1024**3:.2f} GB", f"Fast3VmrMLM: {sim_sum['fast3_wall_seconds']:.2f} s (15.73 min) | {sim_sum['fast3_peak_rss_gb']:.3f} GB (/usr/bin/time -v)"),
    ]
    for row in s2_rows:
        ws2.append(list(row))
    style_data_rows(ws2, 3, 2 + len(s2_rows), len(s2_cols), left_cols=(1, 2, 3, 4, 5, 6))
    set_widths(ws2, [24, 34, 34, 38, 38, 34])
    ws2.freeze_panes = "B3"

    # SHEET S3
    ws3 = wb.create_sheet("S3")
    max_c3 = 9
    style_title_banner(
        ws3, 1, max_c3,
        "Supplementary Table S3. Computational benchmarking (/usr/bin/time -v Max RSS and wall time inside customgwas:v1.1-mgg, 24 vCPU host), full-panel parity vs. PLINK/Exact GLS/GEMMA, Fast3VmrMLM scaling, and container package versions."
    )

    r = 3
    style_title_banner(ws3, r, max_c3, "S3A. Standalone Phase 1 (GLM vs. PLINK 1.9 --threads 1 & PLINK 2.00a6 --glm 24T) and Phase 2 (P3D LMM vs. GEMMA 0.98.5 -gk 1 + -lmm 1, 0 PCs) Benchmarks on Pre-QC BAAP_clean Subsets (n = 247)", "E2E8F0")
    r += 1
    h3a = ["Phase", "Dataset (Pre-QC)", "SNPs", "Native Wall (s) & CPU-s", "Native Max RSS (MB)", "CustomGWAS Wall (s) & CPU-s", "CustomGWAS Max RSS (MB)", "R² (-log10 P) / Spearman ρ", "Speed Ratio / Max |Δ(-log10 P)|"]
    for ci, val in enumerate(h3a, 1):
        ws3.cell(r, ci, val)
    style_header_row(ws3, r, max_c3)
    r += 1
    s3a_start = r
    for _, row in glm_df.iterrows():
        c_t, p1_t = float(row["CustomGWAS_Time_s"]), float(row["PLINK_Time_s"])
        cw_vs_p1 = f"{c_t/p1_t:.2f}× slower than PLINK 1.9" if c_t >= p1_t else f"{p1_t/c_t:.2f}× faster than PLINK 1.9"
        vals = [
            "Phase 1: Naive GLM (vs PLINK 1.9)", row["Dataset"], int(row["SNPs"]),
            f"PLINK 1.9 (1T): {p1_t:.3f} s ({row['PLINK_CPU_s']:.2f} CPU-s)", f"{row['PLINK_RSS_MB']:.2f}",
            f"{c_t:.3f} s ({row['CustomGWAS_CPU_s']:.2f} CPU-s)", f"{row['CustomGWAS_RSS_MB']:.2f}",
            f"R²={row['R2_neglog10P']:.10f} | ρ={row['Spearman_rho']:.9f}",
            f"{cw_vs_p1} | max |Δ|={row['Max_abs_delta_neglog10P']:.2e}",
        ]
        for ci, v in enumerate(vals, 1):
            ws3.cell(r, ci, v)
        r += 1
    for _, row in glm_df.iterrows():
        c_t, p1_t, p2_t = float(row["CustomGWAS_Time_s"]), float(row["PLINK_Time_s"]), float(row["PLINK2_Time_s"])
        vals = [
            "Phase 1: Naive GLM (vs PLINK 2.00a6)", row["Dataset"], int(row["SNPs"]),
            f"PLINK 2 (24T --glm): {p2_t:.3f} s ({row['PLINK2_CPU_s']:.2f} CPU-s)", f"{row['PLINK2_RSS_MB']:.2f}",
            f"{c_t:.3f} s ({row['CustomGWAS_CPU_s']:.2f} CPU-s)", f"{row['CustomGWAS_RSS_MB']:.2f}",
            f"R²={row['PLINK2_R2_neglog10P']:.14f}",
            f"PLINK 2 {p1_t/p2_t:.1f}× faster than PLINK 1.9; CustomGWAS {c_t/p2_t:.1f}× slower than PLINK 2 | max |Δ|={row['PLINK2_Max_abs_delta_neglog10P']:.2e}",
        ]
        for ci, v in enumerate(vals, 1):
            ws3.cell(r, ci, v)
        r += 1
    for _, row in lmm_df.iterrows():
        speedup = float(row["GEMMA_Total_Time_s"]) / float(row["CustomGWAS_LMM_Time_s"])
        vals = [
            "Phase 2: LMM (0 PCs)", row["Dataset"], int(row["SNPs"]),
            f"GEMMA (-gk 1 + -lmm 1): {row['GEMMA_Total_Time_s']:.3f} s ({row['GEMMA_CPU_s']:.2f} CPU-s)",
            f"{row['GEMMA_Peak_RSS_MB']:.2f}",
            f"{row['CustomGWAS_LMM_Time_s']:.3f} s ({row['CustomGWAS_LMM_CPU_s']:.2f} CPU-s)", f"{row['CustomGWAS_LMM_RSS_MB']:.2f}",
            f"R²={row['R2_neglog10P']:.4f} | ρ={row['Spearman_rho']:.4f}",
            f"{speedup:.2f}× faster than GEMMA ({row['Dataset']}) | max |Δ|={row['Max_abs_delta_neglog10P']:.3f}",
        ]
        for ci, v in enumerate(vals, 1):
            ws3.cell(r, ci, v)
        r += 1
    style_data_rows(ws3, s3a_start, r - 1, max_c3, left_cols=(1, 2, 4, 8, 9))

    r += 1
    style_title_banner(ws3, r, max_c3, "S3B. Full-Panel Post-QC Parity Checks (FT10 203,813 SNPs, BAAP 1,983,910 SNPs), FWL-vs-statsmodels (1,000 SNPs), and Exact GLS at Null Covariance", "E2E8F0")
    r += 1
    h3b = ["Cohort", "Comparison", "Matched SNPs", "Reference λ_GC", "CustomGWAS λ_GC", "R² (-log10 P)", "Spearman ρ", "Median / p99 |Δ(-log10 P)|", "Max |Δ(-log10 P)| / Top-100"]
    for ci, val in enumerate(h3b, 1):
        ws3.cell(r, ci, val)
    style_header_row(ws3, r, max_c3)
    r += 1
    s3b_start = r
    parity_rows = [
        ("BAAP 1k subset", "FWL OLS vs. statsmodels.OLS (float64)", fwl_check["n_snps"], "—", "—", "1.0000000000", "1.000000000", f"max |ΔP| = {fwl_check['max_abs_delta_p']:.2e}", f"max |Δ| = {fwl_check['max_abs_delta_neglog10P']:.2e}"),
        ("FT10 (n=194)", "Naive GLM vs. PLINK --linear", p_ft["plink_naive"]["n_matched"], f"{p_ft['plink_naive']['lambda_ref']:.4f}", f"{p_ft['plink_naive']['lambda_test']:.4f}", f"{p_ft['plink_naive']['r2_neglog10P']:.10f}", f"{p_ft['plink_naive']['spearman_rho']:.9f}", f"{p_ft['plink_naive']['median_abs_delta_neglog10P']:.2e} / {p_ft['plink_naive']['p99_abs_delta_neglog10P']:.2e}", f"{p_ft['plink_naive']['max_abs_delta_neglog10P']:.2e} / {p_ft['plink_naive']['top100_overlap']}/100"),
        ("FT10 (n=194)", "PCA-GLM vs. PLINK --linear --covar", p_ft["plink_pca"]["n_matched"], f"{p_ft['plink_pca']['lambda_ref']:.4f}", f"{p_ft['plink_pca']['lambda_test']:.4f}", f"{p_ft['plink_pca']['r2_neglog10P']:.10f}", f"{p_ft['plink_pca']['spearman_rho']:.9f}", f"{p_ft['plink_pca']['median_abs_delta_neglog10P']:.2e} / {p_ft['plink_pca']['p99_abs_delta_neglog10P']:.2e}", f"{p_ft['plink_pca']['max_abs_delta_neglog10P']:.2e} / {p_ft['plink_pca']['top100_overlap']}/100"),
        ("FT10 subset", f"P3D LMM vs. Exact GLS (null V, δ={gls_ft['delta_null']:.4f})", gls_ft["n_tested"], "—", f"{p_ft['gemma_matched_K_and_PCs']['lambda_test']:.4f}", "1.0000000000", "1.000000000", f"{gls_ft['median_abs_delta_neglog10P']:.2e} / —", f"{gls_ft['max_abs_delta_neglog10P']:.2e} / exact"),
        ("FT10 (n=194)", "P3D LMM vs. GEMMA -lmm 1 (per-SNP REML, matched K+PCs)", p_ft["gemma_matched_K_and_PCs"]["n_matched"], f"{p_ft['gemma_matched_K_and_PCs']['lambda_ref']:.4f}", f"{p_ft['gemma_matched_K_and_PCs']['lambda_test']:.4f}", f"{p_ft['gemma_matched_K_and_PCs']['r2_neglog10P']:.6f}", f"{p_ft['gemma_matched_K_and_PCs']['spearman_rho']:.6f}", f"{p_ft['gemma_matched_K_and_PCs']['median_abs_delta_neglog10P']:.5f} / {p_ft['gemma_matched_K_and_PCs']['p99_abs_delta_neglog10P']:.4f}", f"{p_ft['gemma_matched_K_and_PCs']['max_abs_delta_neglog10P']:.4f} / {p_ft['gemma_matched_K_and_PCs']['top100_overlap']}/100"),
        ("FT10 (n=194)", "P3D LMM vs. GEMMA -lmm 1 (unmatched IBS -gk 1)", p_ft["gemma_unmatched_IBS"]["n_matched"], f"{p_ft['gemma_unmatched_IBS']['lambda_ref']:.4f}", f"{p_ft['gemma_unmatched_IBS']['lambda_test']:.4f}", f"{p_ft['gemma_unmatched_IBS']['r2_neglog10P']:.6f}", f"{p_ft['gemma_unmatched_IBS']['spearman_rho']:.6f}", f"{p_ft['gemma_unmatched_IBS']['median_abs_delta_neglog10P']:.5f} / {p_ft['gemma_unmatched_IBS']['p99_abs_delta_neglog10P']:.4f}", f"{p_ft['gemma_unmatched_IBS']['max_abs_delta_neglog10P']:.4f} / {p_ft['gemma_unmatched_IBS']['top100_overlap']}/100"),
        ("BAAP 2M (n=247)", "Naive GLM vs. PLINK --linear", p_baap["plink_naive"]["n_matched"], f"{p_baap['plink_naive']['lambda_ref']:.4f}", f"{p_baap['plink_naive']['lambda_test']:.4f}", f"{p_baap['plink_naive']['r2_neglog10P']:.10f}", f"{p_baap['plink_naive']['spearman_rho']:.9f}", f"{p_baap['plink_naive']['median_abs_delta_neglog10P']:.2e} / {p_baap['plink_naive']['p99_abs_delta_neglog10P']:.2e}", f"{p_baap['plink_naive']['max_abs_delta_neglog10P']:.2e} / {p_baap['plink_naive']['top100_overlap']}/100"),
        ("BAAP 2M (n=247)", "PCA-GLM vs. PLINK --linear --covar", p_baap["plink_pca"]["n_matched"], f"{p_baap['plink_pca']['lambda_ref']:.4f}", f"{p_baap['plink_pca']['lambda_test']:.4f}", f"{p_baap['plink_pca']['r2_neglog10P']:.10f}", f"{p_baap['plink_pca']['spearman_rho']:.9f}", f"{p_baap['plink_pca']['median_abs_delta_neglog10P']:.2e} / {p_baap['plink_pca']['p99_abs_delta_neglog10P']:.2e}", f"{p_baap['plink_pca']['max_abs_delta_neglog10P']:.2e} / {p_baap['plink_pca']['top100_overlap']}/100"),
        ("BAAP subset", f"P3D LMM vs. Exact GLS (null V, δ={gls_baap['delta_null']:.4f})", gls_baap["n_tested"], "—", f"{p_baap['gemma_matched_K_and_PCs']['lambda_test']:.4f}", "1.0000000000", "1.000000000", f"{gls_baap['median_abs_delta_neglog10P']:.2e} / —", f"{gls_baap['max_abs_delta_neglog10P']:.2e} / exact"),
        ("BAAP 2M (n=247)", "P3D LMM vs. GEMMA -lmm 1 (per-SNP REML, matched K+PCs)", p_baap["gemma_matched_K_and_PCs"]["n_matched"], f"{p_baap['gemma_matched_K_and_PCs']['lambda_ref']:.4f}", f"{p_baap['gemma_matched_K_and_PCs']['lambda_test']:.4f}", f"{p_baap['gemma_matched_K_and_PCs']['r2_neglog10P']:.6f}", f"{p_baap['gemma_matched_K_and_PCs']['spearman_rho']:.6f}", f"{p_baap['gemma_matched_K_and_PCs']['median_abs_delta_neglog10P']:.5f} / {p_baap['gemma_matched_K_and_PCs']['p99_abs_delta_neglog10P']:.4f}", f"{p_baap['gemma_matched_K_and_PCs']['max_abs_delta_neglog10P']:.4f} / {p_baap['gemma_matched_K_and_PCs']['top100_overlap']}/100"),
        ("BAAP 2M (n=247)", "P3D LMM vs. GEMMA -lmm 1 (unmatched IBS -gk 1)", p_baap["gemma_unmatched_IBS"]["n_matched"], f"{p_baap['gemma_unmatched_IBS']['lambda_ref']:.4f}", f"{p_baap['gemma_unmatched_IBS']['lambda_test']:.4f}", f"{p_baap['gemma_unmatched_IBS']['r2_neglog10P']:.6f}", f"{p_baap['gemma_unmatched_IBS']['spearman_rho']:.6f}", f"{p_baap['gemma_unmatched_IBS']['median_abs_delta_neglog10P']:.5f} / {p_baap['gemma_unmatched_IBS']['p99_abs_delta_neglog10P']:.4f}", f"{p_baap['gemma_unmatched_IBS']['max_abs_delta_neglog10P']:.4f} / {p_baap['gemma_unmatched_IBS']['top100_overlap']}/100"),
    ]
    for vals in parity_rows:
        for ci, v in enumerate(vals, 1):
            ws3.cell(r, ci, v)
        r += 1
    style_data_rows(ws3, s3b_start, r - 1, max_c3, left_cols=(1, 2, 8, 9))

    r += 1
    style_title_banner(ws3, r, max_c3, "S3C. Multi-Locus Fast3VmrMLM v3.0 Scaling vs. mrMLM & 10,000 × 1,000,000 Synthetic Evaluation", "E2E8F0")
    r += 1
    h3c = ["Dataset", "Samples × SNPs", "mrMLM Time / QTNs", "Fast3VmrMLM Wall Time (s)", "Fast3VmrMLM OS Max RSS", "Fast3VmrMLM QTNs", "Exact / Window Overlap", "Top Joint-Model QTN Finding", "Stage-1 Prior (svpal) & Notes"]
    for ci, val in enumerate(h3c, 1):
        ws3.cell(r, ci, val)
    style_header_row(ws3, r, max_c3)
    r += 1
    s3c_start = r
    baap_mr_s = next(x["seconds"] for x in baap_cfg["external_model_status"] if x["model"] == "MRMLM")
    kr3_mr_s = next(x["seconds"] for x in kr3_cfg["external_model_status"] if x["model"] == "MRMLM")
    s3c_rows = [
        ("BAAP 2M", "247 × 1,983,910", f"{baap_mr_s:.1f} s (36.37 min) / 21 QTNs", f"{fast3_rss['BAAP_2M']['fast3_wall_seconds']:.2f} s", f"{fast3_rss['BAAP_2M']['fast3_peak_rss_mb']:.1f} MB (1.54 GB)", f"{fast3_rss['BAAP_2M']['qtns']} ({baap_f3_bonf} < 2.5e-8; min P={baap_f3_min_p:.2e})", "0 exact / 2 pairs <= 1 Mb (426.8 kb Chr11)", f"EP3 (2:9037997, joint LOD=122.22, P={baap_f3_min_p:.2e}, PVE=2.08%), HAK1 (0 bp)", "svpal = 0.05 (run_blink.R auto tier n < 1,000; 4,122 stage-1 candidates)"),
        ("3KRG (CULT_REPRO)", "1,466 × 163,632", f"{kr3_mr_s:.1f} s (17.79 min) / 38 QTNs", f"{fast3_rss['3KRG']['fast3_wall_seconds']:.2f} s (27.73 s wrapper)", f"{fast3_rss['3KRG']['fast3_peak_rss_mb']:.1f} MB (2.07 GB)", f"{fast3_rss['3KRG']['qtns']} ({kr3_f3_bonf} < 3.1e-7; min P={kr3_f3_min_p:.2e})", "4 exact 0-bp / 20 pairs <= 1 Mb (12/38 mrMLM)", f"Chr1 39.74 Mb (joint LOD=31.82, P={kr3_f3_min_p:.2e}); mrMLM OsBT (LOD=11.26)", "svpal = 0.01 (run_blink.R auto tier n < 4,000); 2.17% missing calls"),
        ("Synthetic 10k × 1M", "10,000 × 1,000,000", "Not run (dense RAM limit)", f"{sim_sum['fast3_wall_seconds']:.2f} s (15.73 min)", f"{sim_sum['fast3_peak_rss_mb']:.2f} MB ({sim_sum['fast3_peak_rss_gb']:.3f} GB)", f"{sim_sum['qtns_detected']} QTNs (P<1e-300, float64 underflow)", f"{sim_sum['planted_qtns_exact_recovered']}/5 planted QTNs exact", "snp100000..snp900000 (joint LOD 614.96–665.89, PVE 2.80–3.05%)", "svpal = 1e-5 explicit; PLINK 1.9 --dummy; 3 random covariates (0.6 SD planted)"),
    ]
    for vals in s3c_rows:
        for ci, v in enumerate(vals, 1):
            ws3.cell(r, ci, v)
        r += 1
    style_data_rows(ws3, s3c_start, r - 1, max_c3, left_cols=tuple(range(1, max_c3 + 1)))

    r += 1
    style_title_banner(ws3, r, max_c3, "S3D. Locked Containerized Software, Compiler & Package Version Manifest (customgwas:v1.1-mgg, Ubuntu 24.04 aarch64)", "E2E8F0")
    r += 1
    h3d = ["Layer / Runtime", "Tool / Package", "Exact Version", "Source / Role", "Verification / Notes", "", "", "", ""]
    ws3.cell(r, 1, h3d[0])
    ws3.cell(r, 2, h3d[1])
    ws3.cell(r, 3, h3d[2])
    ws3.cell(r, 4, h3d[3])
    ws3.cell(r, 5, h3d[4])
    ws3.merge_cells(start_row=r, start_column=5, end_row=r, end_column=max_c3)
    style_header_row(ws3, r, max_c3)
    r += 1
    s3d_start = r
    ver_rows = [
        ("Container OS", "Ubuntu 24.04 (rocker/r2u:24.04)", "aarch64 Linux kernel 7.0.14", "Base ARM64 runtime (24 vCPU host)", "Pinned dependencies & SHA provenance in config_snapshot.json"),
        ("CLI GWAS Tools", "PLINK 1.9 / PLINK 2", "v1.9.3-dev (8 Dec 2026) / v2.00a6 (23 Nov 2023)", "LD pruning, binary I/O, parity & PLINK 1.9 --dummy", "Parity verified against FWL OLS across FT10 & BAAP 2M"),
        ("CLI GWAS Tools", "GEMMA", "0.98.5 (2021-08-25)", "Exact per-SNP REML reference (-gk 1 / -k, -lmm 1)", "29,648 (BAAP) / 40,446 (FT10) unique l_remle across first 50k SNPs"),
        ("Java / Imputation", "OpenJDK / Beagle 5.5", "17.0.21.1 / beagle.27Feb25.75f.jar", "Optional haplotype genotype imputation", f"JAR SHA-256: {ft_raw['tools']['beagle_jar_sha256'][:16]}..."),
        ("Python Stack", "Python / NumPy / pandas / SciPy", "3.12.3 / 1.26.4 / 2.3.3 / 1.17.1", "Core FWL GLM, P3D LMM/LOCO, VanRaden GRM", "pandas<3.0 pinned for pandas-plink 2.3.2; statsmodels 0.15.0, scikit-learn 1.10.0"),
        ("Base R Ecosystem", "R / BLINK / FarmCPUpp / mrMLM", "R 4.6.2 / BLINK 0.1.0 / FarmCPUpp 1.2.0 / mrMLM 5.0.1", "Multi-locus GWAS R bridge (run_blink.R)", "FarmCPUpp QuickLM.cpp Eigen indexing patched & gated <=1e-10 vs stats::lm()"),
        ("Fast3VmrMLM Env", "R / Fast3VmrMLM / BEDMatrix", "R 4.3.3 / Fast3VmrMLM 3.0 / BEDMatrix 2.0.4", "Isolated /opt/fast3-env native architecture", "Also includes pgenlibr 0.7.1, data.table 1.17.8, MASS 7.3.60.0.1, openxlsx 4.2.8"),
    ]
    for c1, c2, c3, c4, c5 in ver_rows:
        ws3.cell(r, 1, c1)
        ws3.cell(r, 2, c2)
        ws3.cell(r, 3, c3)
        ws3.cell(r, 4, c4)
        ws3.cell(r, 5, c5)
        ws3.merge_cells(start_row=r, start_column=5, end_row=r, end_column=max_c3)
        r += 1
    style_data_rows(ws3, s3d_start, r - 1, max_c3, left_cols=(1, 2, 3, 4, 5))

    set_widths(ws3, [20, 26, 20, 24, 20, 22, 20, 28, 30])
    ws3.freeze_panes = "A3"

    wb.save(OUT_XLSX)
    print(f"Successfully wrote synchronized Online Resource workbook -> {OUT_XLSX}")


if __name__ == "__main__":
    main()
