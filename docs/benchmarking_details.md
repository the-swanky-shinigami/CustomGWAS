# CustomGWAS Benchmarking & Numerical Parity Details

All standalone benchmarks were executed inside the reproducible ARM64 Ubuntu 24.04 Docker container (`customgwas:v1.1-mgg`, `aarch64`, 24 vCPU host, `/dev/shm = 32 GB`) using unified GNU `/usr/bin/time -v` instrumentation (Peak Resident Set Size and wall-clock execution time) on the Bengal and Assam Aus Panel (BAAP pre-QC `BAAP_clean` subsets, $n = 247$ *Oryza sativa* accessions, `Mn1_AWD_Grain`) and a PLINK 1.9 (`--dummy`) synthetic cohort ($n = 10{,}000$, $1{,}000{,}000$ SNPs). Re-timing both native C++ baselines and CustomGWAS inside the same container replaced earlier host macOS timings (e.g., PLINK `8.41 s` → `15.80 s` at 2M).

---

## 1. Phase 1: Naive GLM Benchmark (CustomGWAS vs. PLINK v1.9.3-dev)

### Methodology
* **PLINK 1.9 (`plink --linear`)**: Executed via `PLINK v1.9.3-dev 64-bit` using single-threaded streaming binary decoding (`--threads 1`).
* **CustomGWAS (`gwas_models.run_gwas_naive` / `scan_glm_fwl`)**: Executed using the shipped vectorized Frisch-Waugh-Lovell (FWL) Ordinary Least Squares kernel over in-memory dense `float64` matrices using default multi-threaded OpenBLAS NumPy BLAS operations (up to 24 container vCPUs). Internal FWL equivalence against `statsmodels.OLS` (`reproducibility/fwl_vs_statsmodels.py`) was verified across 1,000 BAAP SNPs (`max |ΔP| = 3.01 × 10⁻¹⁴`, `max |Δ(-log10 P)| = 7.99 × 10⁻¹⁴`; host macOS Accelerate BLAS vs. Linux OpenBLAS agrees within ~1e-15).

### Quantitative Comparison (`BAAP_clean` Pre-QC Subsets, $n = 247$)

| SNP Subset | Variant Count | PLINK 1.9 (`--threads 1`) Time | PLINK 1.9 Max RSS | CustomGWAS (24-vCPU BLAS) Time | CustomGWAS Max RSS | $R^2$ ($-\log_{10} P$) | Median $\|\Delta(-\log_{10} P)\|$ | Max $\|\Delta(-\log_{10} P)\|$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **BAAP 50k** | 50,377 | 0.408 s | 17.78 MB | 1.161 s | 641.93 MB | 0.9999999996 | $2.45 \times 10^{-5}$ | $2.15 \times 10^{-4}$ |
| **BAAP 500k** | 501,230 | 4.007 s | 43.78 MB | 3.557 s | 3,986.29 MB | 0.9999999996 | $2.46 \times 10^{-5}$ | $2.17 \times 10^{-4}$ |
| **BAAP 2M** | 2,000,735 | 15.800 s | 129.78 MB | 11.146 s | 13,806.89 MB | 0.9999999996 | $2.46 \times 10^{-5}$ | $2.17 \times 10^{-4}$ |

### Analytical Inferences (GLM Speed-Memory Trade-off)
1. **Multi-Core Vectorized BLAS vs. Streaming C++ Decoding**: Once variant count reaches 500k, multi-threaded dense BLAS matrix projection in CustomGWAS (`3.557 s`) overtakes single-threaded PLINK 1.9 streaming (`4.007 s`) and completes 2M SNPs `1.42×` faster (`11.146 s` vs. `15.800 s`).
2. **Printed-Precision Agreement**: Across 2M SNPs, `CustomGWAS` matches `PLINK --linear` within PLINK's four-significant-digit text precision ($\max |\Delta(-\log_{10} P)| = 2.17 \times 10^{-4}$), while bit-packed decoding keeps PLINK Max RSS at `129.78 MB` compared with `13,806.89 MB` (`13.48 GB`, `~106.4×` more RAM) in Python `float64` arrays.

---

## 2. Phase 2: Linear Mixed Model Benchmark (CustomGWAS P3D LMM vs. GEMMA 0.98.5)

### Methodology
* **GEMMA 0.98.5**: Raw-speed benchmark (`benchmarks/generate_benchmark_phase2.py`) comprising centered-IBS GRM construction (`gemma -gk 1`) followed by exact per-SNP REML Wald association testing (`gemma -lmm 1`, optimizing $\lambda$ at each SNP via Brent/Newton iteration, with zero fixed PCs).
* **CustomGWAS (`run_gwas_lmm`)**: Spectral eigendecomposition of the VanRaden GRM (with zero PCs to match the raw-speed harness) plus single-$\delta$ bounded 1-D REML under the null model ($\delta = \sigma_e^2/\sigma_g^2$), followed by P3D GLS projection across all SNPs. Full matched-GRM (`postqc_GRM.txt`) + matched-PC comparisons are evaluated separately in `benchmarks/run_parity_and_scale.py`.

### Quantitative Comparison (`BAAP_clean` Pre-QC Subsets, $n = 247$, Zero PCs)

| SNP Subset | Variant Count | GEMMA (`-gk 1` + `-lmm 1`) Total Time | GEMMA Max RSS | CustomGWAS P3D LMM Time | CustomGWAS Max RSS | Speedup | $R^2$ ($-\log_{10} P$) | Max $\|\Delta(-\log_{10} P)\|$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **BAAP 50k** | 50,377 | 7.433 s (0.323 + 7.111) | 160.72 MB | 3.069 s | 692.83 MB | `2.42×` faster | 0.9541 | 1.780 |
| **BAAP 500k** | 501,230 | 73.284 s (2.799 + 70.485) | 383.82 MB | 20.121 s | 4,776.98 MB | `3.64×` faster | 0.9471 | 2.785 |

### Analytical Inferences (Single-$\delta$ P3D vs. Exact Per-SNP REML)
1. **Algorithmic Complexity Advantage**: Holding $\delta$ fixed from the null model avoids per-SNP REML optimization, running `2.42×` faster on 50k SNPs (`3.069 s` vs. `7.433 s`) and `3.64×` faster on 500k SNPs (`20.121 s` vs. `73.284 s`), while trading `12.45×` higher Peak RSS (`4,776.98 MB` = `4.67 GB` vs. `383.82 MB`).
2. **Linear-Algebra Exactness vs. Between-Method Agreement**: Against an independent dense Exact GLS solver evaluated at the same null covariance $V = K + \delta I$ (`reproducibility/gls_null_cov_check.py`), CustomGWAS P3D LMM matches exact GLS to floating-point precision ($\max |\Delta(-\log_{10} P)| = 2.01 \times 10^{-9}$ on *FT10* [`n = 1,100` SNPs] and $7.58 \times 10^{-10}$ on BAAP [`n = 1,092` SNPs]). Against `GEMMA -lmm 1` with **matched** VanRaden GRM and aligned PCs across full post-QC scans, between-method agreement reaches $R^2 = 0.9754$ / $\rho = 0.9810$ (*FT10*) and $R^2 = 0.9842$ / $\rho = 0.9890$ (BAAP 2M), reflecting single-$\delta$ P3D vs. per-SNP REML (`l_remle`) optimization.

---

## 3. Multi-Locus `Fast3VmrMLM v3.0` Scalability (`BAAP 2M`, `3KRG`, & Synthetic $10{,}000 \times 1\text{M}$)

| Dataset | Samples ($n$) | Post-QC / Input SNPs | Stage-1 Prior (`svpal`) | `mrMLM` Time / QTNs | `Fast3VmrMLM` Wall Time / OS Max RSS / QTNs |
|---|---:|---:|---:|---:|---:|
| **BAAP 2M** (*O. sativa*) | 247 | 1,983,910 | `0.05` ($n < 1{,}000$ auto) | 36.37 min / 21 QTNs | 62.66 s / 1,581.0 MB (`1.54 GB`) / 30 joint-model QTNs |
| **3KRG** (`CULT_REPRO`) | 1,466 | 163,632 | `0.01` ($n < 4{,}000$ auto) | 17.79 min / 38 QTNs | 25.45 s / 2,119.6 MB (`2.07 GB`) / 56 joint-model QTNs |
| **Synthetic $10\text{k} \times 1\text{M}$** (`plink --dummy`) | 10,000 | 1,000,000 | `1e-5` (explicit) | — | 943.85 s (`15.73 min`) / 17,422.98 MB (`17.02 GB`) / **5/5** planted QTNs (`0.6 SD` effect each; joint LOD `614.96–665.89`) |
