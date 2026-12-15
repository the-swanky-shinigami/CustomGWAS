# Reproducibility & Verification Suite (`CustomGWAS v1.1-mgg`)

This directory stores standalone verification, figure-generation, supplementary-workbook, manuscript-assembly, and release-gate scripts used to substantiate every claim in the *Molecular Genetics and Genomics* major revision (`Submission ID: 71dad307-35f3-402b-913a-7e2f6982ba2d`).

Notice that `reproducibility/` is excluded from the runtime Docker image (via `.dockerignore`) and never imported by `GWAS_Pipeline_v3.ipynb` or `run_gwas_cli.py`, keeping the user-facing analytical pipeline uncluttered.

## Script-to-Evidence Map

| Script | Verified Evidence Produced / Checked | Notes |
|---|---|---|
| `reproducibility/fwl_vs_statsmodels.py` | `../evidence/benchmarks/fwl_vs_sm_ols_check.json` | Verifies FWL OLS kernel (`gwas_models.run_gwas_naive`) vs `statsmodels.OLS` across 1,000 BAAP SNPs ($\max \|\Delta P\| = 3.01 \times 10^{-14}$ on macOS Accelerate BLAS; Linux OpenBLAS agrees within ~1e-15). |
| `reproducibility/gls_null_cov_check.py` | `../evidence/parity/{FT10,BAAP}/gls_null_cov_check.json` | Verifies P3D LMM vs independent dense Exact GLS under identical null covariance $V = K + \delta I$ ($\max \|\Delta(-\log_{10} P)\| = 2.01 \times 10^{-9}$ on FT10 `n=1,100`; $7.58 \times 10^{-10}$ on BAAP `n=1,092`). |
| `reproducibility/measure_fast3_rss.py` | `../evidence/sim_10k_1M/fast3_real_datasets_rss.json` | Profiles `Fast3VmrMLM v3.0` standalone runtime & OS Max RSS under GNU `/usr/bin/time -v` with explicit `--svpal` (`0.05` BAAP, `0.01` 3KRG). |
| `../benchmarks/generate_benchmark.py` | `../evidence/benchmarks/glm_benchmark_summary.csv` | Phase 1 GLM (`PLINK 1.9 --threads 1`, `PLINK 2.00a6 --glm 24T`, vs 24-vCPU BLAS `gwas_models.run_gwas_naive`), recording wall time, CPU-seconds, and Max RSS on `BAAP_clean` subsets. |
| `../benchmarks/generate_benchmark_phase2.py` | `../evidence/benchmarks/lmm_benchmark_summary.csv` | Phase 2 LMM (`GEMMA 0.98.5 -gk 1 + -lmm 1` vs `gwas_models.run_gwas_lmm`, 0 PCs), recording wall time, CPU-seconds, and Max RSS on `BAAP 50k`/`500k`. |
| `../benchmarks/run_parity_and_scale.py` | `../evidence/parity/*/parity_summary.json`, `../evidence/sim_10k_1M/scale_sim_summary.json` | Matched full-panel `PLINK`/`GEMMA` parity (`--mode parity`) and `PLINK 1.9 --dummy` $10{,}000 \times 1\text{M}$ scaling (`--mode scale-sim`, 3 random covariates, `--svpal 1e-5`). |
| `reproducibility/make_figures.py` | `../evidence/figures/Figure_{1,4,5,6,7}*.png` | Regenerates Figures 1, 4A/B, 5A/B, 6A/B, and 7 from archived CSV/JSON outputs (Figures 2 & 3 come from `../benchmarks/plot_benchmarks.py`). |
| `reproducibility/build_online_resource.py` | `../response/Online_Resource_Revised.xlsx` | Generates Supplementary Tables `S1`, `S2`, and `S3` programmatically from `../evidence/`. |
| `reproducibility/build_manuscript.py` | `../response/CustomGWAS_Revised_MGG.docx`, `Cover_Letter.docx`, `Point_by_Point_Response.docx` | Builds clean revised manuscript and exports response DOCX deliverables. |
| `reproducibility/final_gate_audit.py` | Pre-submission audit assertion | Runs `py_compile` across all `.py` files, verifies zero stale numbers/wording, checks all 11 figures & 8 deliverables, and verifies clean git tag state. |

## Archive Reconciliation Note

- `../evidence/{BAAP_rev,3KRG_rev}/*_qtn_results.csv` were rebuilt cleanly from their raw `*_fast3vmrmlm_fast3vmrmlm_results.csv` & `*_mrmlm_mrmlm_results.csv` outputs (`float_precision="round_trip"`) so no fixed-decimal `p_value = 0.0` truncation remains (`BAAP min = 2.04e-124`, `3KRG min = 1.50e-32`), matching `run_blink.R` (`write_gwas_csv`) + `GWAS_Pipeline_v3.ipynb` (`float_precision='round_trip'`).
- The large frozen `2026-12-11` campaign files `*_gwas_results.csv` and `*_Summary_Report.{md,pdf}` are preserved untouched; future pipeline runs write scientific notation automatically via `write_gwas_csv()`.
