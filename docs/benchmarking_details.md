# CustomGWAS Benchmarking & Numerical Parity Details

All standalone benchmarks were executed inside the reproducible ARM64 Ubuntu 24.04 Docker container (`customgwas:v1.1-mgg`, `aarch64`, `/dev/shm=32 GB`) using identical GNU `time` instrumentation (`/usr/bin/time -v` Peak Resident Set Size and wall-clock execution time) on the Bengal and Assam Aus Panel (BAAP, $n = 247$ *Oryza sativa* accessions, `Mn1_AWD_Grain`) and a large synthetic cohort ($n = 10{,}000$, $1{,}000{,}000$ SNPs).

---

## 1. Phase 1: Naive GLM Benchmark (CustomGWAS vs. PLINK v1.9.3-dev)

### Methodology
* **PLINK 1.9 (`plink --linear`)**: Executed via `PLINK v1.9.3-dev 64-bit` using single-threaded streaming binary decoding (`--threads 1`).
* **CustomGWAS (`scan_glm_fwl`)**: Executed using the production Python module (`gwas_models.py`) implementing vectorized Frisch-Waugh-Lovell (FWL) Ordinary Least Squares regression over in-memory dense matrices. Internal FWL equivalence against `statsmodels.OLS` was independently verified across 1,000 BAAP SNPs (`max |ΔP| = 2.94 × 10⁻¹⁴`, `max |Δ(-log10 P)| = 9.41 × 10⁻¹⁴`).

### Quantitative Comparison

| SNP Subset | Variant Count | PLINK 1.9 Wall Time | PLINK 1.9 Max RSS | CustomGWAS Wall Time | CustomGWAS Max RSS | $R^2$ ($-\log_{10} P$) | Median $\|\Delta(-\log_{10} P)\|$ | Max $\|\Delta(-\log_{10} P)\|$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **BAAP 50k** | 50,377 | 0.408 s | 17.78 MB | 1.161 s | 641.93 MB | 0.9999999996 | $2.45 \times 10^{-5}$ | $2.15 \times 10^{-4}$ |
| **BAAP 500k** | 501,230 | 4.007 s | 43.78 MB | 3.557 s | 3,986.29 MB | 0.9999999996 | $2.46 \times 10^{-5}$ | $2.17 \times 10^{-4}$ |
| **BAAP 2M** | 2,000,735 | 15.800 s | 129.78 MB | 11.146 s | 13,806.89 MB | 0.9999999996 | $2.46 \times 10^{-5}$ | $2.17 \times 10^{-4}$ |

### Analytical Inferences (GLM Speed-Memory Trade-off)
1. **Vectorized BLAS Speedup at Scale**: Because Python interpreter startup is fixed, CustomGWAS's multi-core vectorized BLAS projection overtakes single-threaded PLINK 1.9 wall-clock speed once variant count reaches 500k (`3.557 s` vs. `4.007 s`) and finishes 2M SNPs `1.42×` faster (`11.146 s` vs. `15.800 s`).
2. **Memory Footprint Trade-off**: Streaming bit-packed genotypes enables PLINK 1.9 to run BAAP 2M in `129.78 MB`, whereas Python dense `float64` arrays require `13,806.89 MB` (`~106.4×` more RAM).

---

## 2. Phase 2: Linear Mixed Model Benchmark (CustomGWAS P3D LMM vs. GEMMA 0.98.5)

### Methodology
* **GEMMA 0.98.5**: Two-step workflow comprising standardized GRM construction (`gemma -gk 2`, equivalent to VanRaden covariance scaling) followed by exact per-SNP REML Wald association testing (`gemma -lmm 1`).
* **CustomGWAS (`run_lmm_p3d`)**: Spectral eigendecomposition of the VanRaden GRM plus single-$\delta$ bounded 1-D REML under the null model ($\delta = \sigma_e^2/\sigma_g^2 = 2.499554$ on BAAP 2M), followed by Population Parameters Previously Determined (P3D / EMMAX-style) GLS projection across all SNPs.

### Quantitative Comparison

| SNP Subset | Variant Count | GEMMA (`-gk` + `-lmm 1`) Total Time | GEMMA Max RSS | CustomGWAS LMM Time | CustomGWAS Max RSS | $R^2$ ($-\log_{10} P$) | Median $\|\Delta(-\log_{10} P)\|$ | Max $\|\Delta(-\log_{10} P)\|$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **BAAP 50k** | 50,377 | 7.433 s (0.323 + 7.111) | 160.72 MB | 3.069 s | 692.83 MB | 0.9541 | 0.02275 | 1.780 |
| **BAAP 500k** | 501,230 | 73.284 s (2.799 + 70.485) | 383.82 MB | 20.121 s | 4,776.98 MB | 0.9471 | 0.02202 | 2.785 |

### Analytical Inferences (P3D vs. Exact Per-SNP REML)
1. **Algorithmic Complexity Advantage**: Holding $\delta$ fixed from the null model reduces LMM scanning to rotated matrix-vector products, running `3.64×` faster than GEMMA's per-SNP REML optimization on 500k SNPs (`20.121 s` vs. `73.284 s`) while requiring `12.45×` more RAM (`4,776.98 MB` vs. `383.82 MB`).
2. **Exact Mathematical Parity vs. GEMMA Approximation Gap**: Against an independent exact GLS solver evaluated at the same null covariance $V = K + \delta I$, CustomGWAS P3D LMM matches exact GLS to floating-point precision (`max |Δ(-log10 P)| = 3.23 × 10⁻⁹` on *FT10* [`n = 1,120` SNPs] and `1.07 × 10⁻⁹` on BAAP 2M [`n = 1,092` SNPs]). The residual difference relative to GEMMA `-lmm 1` on matched GRM + PCs across full genome scans (*FT10*: $R^2 = 0.9754$, $\text{median } |\Delta| = 0.0276$, $\text{max } |\Delta| = 2.619$; BAAP 2M: $R^2 = 0.9842$, $\text{median } |\Delta| = 0.0246$, $\text{max } |\Delta| = 1.341$) directly quantifies P3D null-$\delta$ approximation versus per-SNP REML.

---

## 3. Multi-Locus QTN Scalability (`Fast3VmrMLM` vs. `mrMLM` & Synthetic $10{,}000 \times 1\text{M}$ Cohort)

| Dataset | Samples ($n$) | Variants ($p$) | `mrMLM` Time / QTNs | `Fast3VmrMLM` Wall Time / OS Max RSS / QTNs |
|---|---:|---:|---:|---:|
| **BAAP 2M** (*O. sativa*) | 247 | 1,983,910 | 36.37 min / 21 QTNs | 62.66 s / 1,581.0 MB / 30 QTNs |
| **3KRG** (`CULT_REPRO`) | 1,466 | 163,632 | 17.79 min / 38 QTNs | 25.45 s / 2,119.6 MB / 56 QTNs |
| **Synthetic $10\text{k} \times 1\text{M}$** (`16` threads, `svpal=1e-5`) | 10,000 | 1,000,000 | — | 943.85 s (15.73 min) / 17,422.98 MB (17.02 GB) / **5/5** planted QTNs exact (`LOD` 614.96–665.89) |
