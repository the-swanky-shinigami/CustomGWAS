# CustomGWAS Benchmarking & Numerical Parity Details

All standalone benchmarks were executed inside the reproducible ARM64 Ubuntu 24.04 Docker container (`customgwas:v1.1-mgg`, `sha256:189b4a692738`, `aarch64`, 24 vCPU host, `/dev/shm = 32 GB`, bind-mounting repository at `/work`) using unified GNU `/usr/bin/time -v` instrumentation (Peak Resident Set Size, wall-clock seconds, and User+Sys CPU-seconds) on the Bengal and Assam Aus Panel (BAAP pre-QC `BAAP_clean` subsets, $n = 247$ *Oryza sativa* accessions, `Mn1_AWD_Grain`) and a PLINK 1.9 (`--dummy`) synthetic cohort ($n = 10{,}000$, $1{,}000{,}000$ SNPs). Crucially, v1.1 replaced v1.0.0's per-SNP `statsmodels.OLS` and mixed-model `for` loops with vectorized chunked FWL projection and shared null-$\delta$ P3D factorization (`gwas_models.py`), explaining the multi-fold speedup alongside 24-vCPU container re-timing (since both kernel implementation and hardware changed, all speed comparisons are strictly within-revision across tools timed together in one container).

---

## 1. Phase 1: Naive GLM Benchmark (CustomGWAS vs. PLINK v1.9.3-dev & PLINK v2.00a6)

### Methodology
* **PLINK 1.9 (`plink --linear`)**: Executed via `PLINK v1.9.3-dev 64-bit` using single-threaded streaming binary decoding (`--threads 1`; matching the parity/QC tool version).
* **PLINK 2.00a6 (`plink2 --glm`)**: Executed via multi-threaded `PLINK v2.00a6 64-bit` (`--glm allow-no-covars omit-ref --threads 24`) inside the exact same container to measure modern C++ SIMD performance.
* **CustomGWAS (`gwas_models.run_gwas_naive` / `scan_glm_fwl`)**: Executed using the shipped vectorized Frisch-Waugh-Lovell (FWL) Ordinary Least Squares kernel over in-memory dense `float64` matrices using default multi-threaded OpenBLAS NumPy BLAS operations (up to 24 container vCPUs). Internal FWL equivalence against `statsmodels.OLS` (`reproducibility/fwl_vs_statsmodels.py`) was verified across 1,000 BAAP SNPs (`max |ΔP| = 3.01 × 10⁻¹⁴`, `max |Δ(-log10 P)| = 7.99 × 10⁻¹⁴`; host macOS Accelerate BLAS vs. Linux OpenBLAS agrees within ~1e-15).

### Quantitative Comparison (`BAAP_clean` Pre-QC Subsets, $n = 247$)

| SNP Subset | Variant Count | PLINK 1.9 (`1T`) Wall / CPU-s / RSS | PLINK 2.00a6 (`24T --glm`) Wall / CPU-s / RSS | CustomGWAS (`24-vCPU BLAS`) Wall / CPU-s / RSS | $R^2$ vs. PLINK 1.9 / PLINK 2 | Max $\|\Delta(-\log_{10} P)\|$ vs. PLINK 1.9 / PLINK 2 |
|---|---:|---:|---:|---:|---:|---:|
| **BAAP 50k** | 50,377 | 0.458 s / 2.42 s / 17.79 MB | 0.029 s / 0.57 s / 32.23 MB | 1.423 s / 8.32 s / 641.37 MB | 0.9999999996 / 0.99999999999998 | $2.15 \times 10^{-4}$ / $2.13 \times 10^{-6}$ |
| **BAAP 500k** | 501,230 | 4.338 s / 6.05 s / 43.79 MB | 0.158 s / 2.19 s / 73.71 MB | 4.139 s / 18.41 s / 3,987.37 MB | 0.9999999996 / 0.99999999999985 | $2.17 \times 10^{-4}$ / $2.18 \times 10^{-6}$ |
| **BAAP 2M** | 2,000,735 | 17.031 s / 18.01 s / 129.78 MB | 0.563 s / 3.19 s / 155.72 MB | 13.124 s / 47.97 s / 13,934.77 MB | 0.9999999996 / 0.99999999999986 | $2.17 \times 10^{-4}$ / $2.20 \times 10^{-6}$ |

### Analytical Inferences (GLM Speed-CPU-Memory Trade-off)
1. **Multi-Core Vectorized BLAS vs. Streaming 1T C++ and 24T PLINK 2 SIMD**: At 500k–2M SNPs, 24-vCPU OpenBLAS projection finishes 2M SNPs `1.30×` faster in wall time than single-threaded `PLINK 1.9` (`13.124 s` vs. `17.031 s`), but consumes `2.66×` more total CPU-seconds (`47.97` vs. `18.01 CPU-s`) and `107.4×` more RAM (`13.61 GB` vs. `129.78 MB`). Multi-threaded `PLINK 2.00a6 --glm` (`0.563 s`, `3.19 CPU-s`, `155.72 MB`) outperforms Python/OpenBLAS by `23.3×` wall time (`15.0×` CPU-s) at 2M.
2. **Printed-Precision Hierarchy**: Against 6-digit `PLINK 2.00a6`, `CustomGWAS FWL` matches to $R^2 = 0.99999999999986$ ($\max |\Delta(-\log_{10} P)| = 2.20 \times 10^{-6}$), confirming that the $2.17 \times 10^{-4}$ bound against `PLINK 1.9` is purely 4-significant-digit text rounding.

---

## 2. Phase 2: Linear Mixed Model Benchmark (CustomGWAS P3D LMM vs. GEMMA 0.98.5)

### Methodology
* **GEMMA 0.98.5**: Raw-speed benchmark (`benchmarks/generate_benchmark_phase2.py`) comprising centered-IBS GRM construction (`gemma -gk 1`) followed by exact per-SNP REML Wald association testing (`gemma -lmm 1`, optimizing $\lambda$ at each SNP via Brent/Newton iteration, with zero fixed PCs).
* **CustomGWAS (`run_gwas_lmm`)**: Spectral eigendecomposition of the VanRaden GRM (with zero PCs to match the raw-speed harness) plus single-$\delta$ bounded 1-D REML under the null model ($\delta = \sigma_e^2/\sigma_g^2$), followed by P3D GLS projection across all SNPs. Full matched-GRM (`postqc_GRM.txt`) + matched-PC comparisons are evaluated separately in `benchmarks/run_parity_and_scale.py`.

### Quantitative Comparison (`BAAP_clean` Pre-QC Subsets, $n = 247$, Zero PCs)

| SNP Subset | Variant Count | GEMMA (`-gk 1` + `-lmm 1`) Wall / CPU-s | GEMMA Max RSS | CustomGWAS P3D LMM Wall / CPU-s | CustomGWAS Max RSS | Speedup | $R^2$ ($-\log_{10} P$) | Max $\|\Delta(-\log_{10} P)\|$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **BAAP 50k** | 50,377 | 8.085 s (0.347 + 7.737) / 21.69 CPU-s | 160.31 MB | 3.340 s / 16.09 CPU-s | 697.48 MB | `2.42×` faster | 0.9541 | 1.780 |
| **BAAP 500k** | 501,230 | 78.945 s (2.948 + 75.997) / 159.15 CPU-s | 383.81 MB | 20.893 s / 100.30 CPU-s | 4,776.90 MB | `3.78×` faster | 0.9471 | 2.785 |

### Analytical Inferences (Single-$\delta$ P3D vs. Exact Per-SNP REML)
1. **Algorithmic Complexity Advantage**: Holding $\delta$ fixed from the null model avoids per-SNP REML optimization, reducing **both** wall time (`2.42×` at 50k, `3.78×` at 500k) and total CPU-seconds (`100.30` vs. `159.15 CPU-s` at 500k), while trading `12.45×` higher Peak RSS (`4,776.90 MB` = `4.66 GB` vs. `383.81 MB`).
2. **Linear-Algebra Exactness vs. Between-Method Agreement**: Against an independent dense Exact GLS solver evaluated at the same null covariance $V = K + \delta I$ (`reproducibility/gls_null_cov_check.py`), CustomGWAS P3D LMM matches exact GLS to floating-point precision ($\max |\Delta(-\log_{10} P)| = 2.01 \times 10^{-9}$ on *FT10* [`n = 1,100` SNPs] and $7.58 \times 10^{-10}$ on BAAP [`n = 1,092` SNPs]). Against `GEMMA -lmm 1` with **matched** VanRaden GRM and aligned PCs across full post-QC scans, between-method agreement reaches $R^2 = 0.9754$ / $\rho = 0.9810$ (*FT10*) and $R^2 = 0.9842$ / $\rho = 0.9890$ (BAAP 2M), reflecting single-$\delta$ P3D vs. per-SNP REML (`l_remle`) optimization.

---

## 3. Multi-Locus `Fast3VmrMLM v3.0` Scalability (`BAAP 2M`, `3KRG`, & Synthetic $10{,}000 \times 1\text{M}$)

| Dataset | Samples ($n$) | Post-QC / Input SNPs | Stage-1 Prior (`svpal`) | `mrMLM` Time / QTNs | `Fast3VmrMLM` Wall Time / OS Max RSS / QTNs |
|---|---:|---:|---:|---:|---:|
| **BAAP 2M** (*O. sativa*) | 247 | 1,983,910 | `0.05` ($n < 1{,}000$ auto) | 36.37 min / 21 QTNs | 62.66 s / 1,581.0 MB (`1.54 GB`) / 30 joint-model QTNs |
| **3KRG** (`CULT_REPRO`) | 1,466 | 163,632 | `0.01` ($n < 4{,}000$ auto) | 17.79 min / 38 QTNs | 25.45 s / 2,119.6 MB (`2.07 GB`) / 56 joint-model QTNs |
| **Synthetic $10\text{k} \times 1\text{M}$** (`plink --dummy`) | 10,000 | 1,000,000 | `1e-5` (explicit) | — | 943.85 s (`15.73 min`) / 17,422.98 MB (`17.02 GB`) / **5/5** planted QTNs (`0.6 SD` effect each; joint LOD `614.96–665.89`) |
