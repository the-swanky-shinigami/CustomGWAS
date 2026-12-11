# 🧬 CustomGWAS Pipeline: Comprehensive Feature List & Process Flow

This document details every feature, tool, and methodological step executed by the CustomGWAS pipeline, from the underlying Docker architecture to the final generated PDF reports.

---

## 1. 🐳 Architecture & Containerization
The pipeline is fully containerized to guarantee 100% reproducibility across Linux, macOS, and Windows.

*   **Base Image**: `rocker/r2u:24.04` (Ubuntu 24.04 with optimized R binaries).
*   **System Dependencies**: Automatically provisions `Python 3.10+`, `R`, `Java 17 JRE` (for Beagle), `bcftools`, and C++ compilers.
*   **PLINK Integration**: Compiles `PLINK v1.90` from source (`chrchang/plink-ng`) alongside `PLINK 2` and `GEMMA 0.98.5` in the system `$PATH`.
*   **Python Environment**: An isolated virtual environment containing heavy analytical libraries (`numpy`, `pandas`, `statsmodels`, `scipy`, `pandas-plink`, `plotly`).
*   **R Environment**: Pre-installed CRAN/GitHub multi-locus GWAS packages (`FarmCPUpp`, `BLINK`, `mrMLM`, `MASS`) in base R plus an isolated native-architecture `R 4.3.3` environment provisioning `Fast3VmrMLM v3.0`.
*   **Jupyter Interface**: Exposes a Jupyter Notebook server on port `8888` mapped directly to your local workspace volume (`GWAS_Pipeline_v3.ipynb` serves as the single user-facing control center for all configuration flags).

---

## 2. ⚙️ Pipeline Configuration & Initialization
*   **Granular Parameter Control**: A single configuration cell controls over 40 variables defining inputs, QC thresholds, models, and outputs.
*   **Memory Management**: 
    *   `MAX_MEMORY_GB` and `LOW_RAM_MODE`: Constantly monitors RAM via `psutil`. Automatically triggers `gc.collect()`, deletes intermediate matrices, or falls back to disk-backed Dask arrays when memory spikes.
    *   `FORCE_FLOAT32`: Option to halve memory footprint for massive matrices by using 32-bit floats.
*   **Reproducibility**: Enforces a global `RANDOM_SEED` for all stochastic processes (PCA, cross-validation, missing value imputation).
*   **Automated Workspace Logging**: Creates an isolated, timestamped output directory (e.g., `runs/GWAS_20260520_143000/`) and writes a verbose `.log` trace of every step.

---

## 3. 📥 Data Ingestion & Alignment
*   **Multi-Format Parsing**:
    *   **CSV**: Handles raw text matrices. Uses chunk-based reading for files >50MB to prevent Out-Of-Memory (OOM) crashes.
    *   **PLINK Binary** (`.bed/.bim/.fam`): Loaded efficiently using `pandas-plink`.
    *   **VCF**: Parses Variant Call Format files dynamically.
*   **Phenotype Ingestion**: Loads the trait file, maps sample IDs, and supports both continuous and binary trait parsing.
*   **Covariate Ingestion**: Optional loading of environmental/experimental covariates. Automatically encodes categorical text to numerics and imputes missing covariates via median replacement.
*   **Strict Alignment & Covariate Guard**: The pipeline intersects Genotype and Phenotype samples and requires complete sample coverage across any provided covariate file (raising an explicit error rather than zero-filling missing covariate rows).

---

## 4. 🧹 Quality Control (QC) & Transformation
The pipeline executes a rigorous set of genomic and statistical filters.

### A. Sample-Level QC
*   **Sample Call-Rate**: Drops individual samples missing > X% of their genotype calls (e.g., removing poor sequencing runs).
*   **Heterozygosity Filtering**: Calculates heterozygosity per sample and removes biological outliers residing ± $N$ standard deviations from the population mean (often indicating sample contamination).

### B. SNP-Level QC
*   **SNP Call-Rate**: Drops variants missing > X% of data across all samples.
*   **Minor Allele Frequency (MAF)**: Removes ultra-rare variants (e.g., < 5% frequency) that lack statistical power.
*   **Hardy-Weinberg Equilibrium (HWE)**: Calculates the exact HWE p-value per SNP and filters variants violating equilibrium expectations (often indicating genotyping errors).

### C. Missing Genotype Imputation
*   **Python Native Imputation**: Blazing fast `mean`, `median`, or `KNN` column-wise mathematical imputation.
*   **Beagle Haplotype Imputation**: Bridges to the `Java`-based Beagle 5.5 software (`beagle.27Feb25.75f.jar`) for haplotype-based imputation.

### D. Phenotype Transformation
*   **Distribution Analysis**: Evaluates the phenotype for severe skewness or non-normality.
*   **Auto-Transformation**: If enabled, applies Logarithmic or Box-Cox transformations to force the trait into a normal distribution, preventing linear model violations.

---

## 5. 🧬 Population Structure & Kinship
*   **LD Pruning**: Executes a sliding window algorithm (defined by window size, step size, and $r^2$ threshold) to strip highly correlated, redundant SNPs out of the matrix before structure analysis.
*   **Principal Component Analysis (PCA)**: 
    *   Calculates PCs on the LD-pruned dataset to capture broad geographic or sub-population stratification.
    *   *Auto-Select Mode*: Uses Horn's Parallel Analysis to automatically detect the statistically significant number of PCs to retain.
*   **Kinship Matrix (GRM)**: Computes a VanRaden Genomic Relationship Matrix ($n \times n$) to quantify cryptic relatedness and polygenic background sharing between all samples.

---

## 6. 🧮 Association Testing (The Models)
The pipeline runs the dataset through up to 9 distinct mathematical models (5 native Python models + 4 integrated R multi-locus models):

1.  **Naive GLM**: Vectorized Frisch-Waugh-Lovell (FWL) Ordinary Least Squares (or logistic regression for binary traits).
2.  **PCA-GLM**: Vectorized FWL regression incorporating Principal Components (plus optional covariates) to correct broad population stratification.
3.  **LMM (EMMAX / P3D-style)**: Linear Mixed Model incorporating PCs (plus optional covariates) as fixed effects and a VanRaden Genomic Relationship Matrix ($K$) as a random effect, estimating $\delta = \sigma_e^2/\sigma_g^2$ once on the null model via bounded 1-D REML before scanning.
4.  **LOCO-LMM**: Leave-One-Chromosome-Out P3D LMM. Rebuilds $K$ and re-estimates $\delta$ per chromosome using all SNPs *outside* the tested chromosome to prevent proximal contamination.
5.  **Stepwise MLM**: Conditioned multi-locus scan adding LD-filtered cofactors via shared FWL OLS.

### Multi-Locus R Bridges (Post-QC Export + PCs/Map)
*The pipeline exports the post-QC matrix (`postqc.bed/.bim/.fam`), genomic coordinates (`postqc_map.tsv`), phenotypes, and covariates/PCs (`postqc_covar.txt`) to disk and calls official R implementations:*
6.  **FarmCPU** (`FarmCPUpp::farmcpu`) with matched PCs/covariates (`CV`).
7.  **BLINK** (`BLINK::Blink`) with matched PCs/covariates (`CV`).
8.  **mrMLM** (`mrMLM::FASTmrMLM`) with `psmatrix` covariates, reporting QTN-level Empirical Bayes detections from `result2`.
9.  **Fast3VmrMLM** (`Fast3VmrMLM v3.0`) reading PLINK `postqc.*` and PCs directly via `BEDMatrix` and reporting QTN-level detections.

---

## 7. 🔬 Post-GWAS Analytics
*   **Genomic Inflation ($\lambda_{GC}$)**: Calculates the median chi-square test statistic for every genome-wide scan model (QTN-level models `mrMLM` and `Fast3VmrMLM` are excluded from $\lambda_{GC}$).
*   **Calibration Diagnostic**: Reports the genome-wide model whose $\lambda_{GC}$ is closest to `1.0` as an inflation diagnostic alongside QQ comparison plots.
*   **Significance Thresholds**: Computes the strict Bonferroni threshold and the Benjamini-Hochberg False Discovery Rate (FDR).
*   **LD-Clumping**: Native Python sliding-window $r^2$ clumping collapsing significant SNPs into independent "Top Loci" (with distance-based fallback).
*   **Biological Annotation**: Annotates lead SNPs with the **nearest gene and distance in bp** using local GFF3/GFF3.gz files (e.g., Rice IRGSP-1.0, Arabidopsis TAIR10/Araport11, or user-supplied GFF3) or Ensembl REST (`overlap/region`), controlled directly via `ANNOTATION_SOURCE` and `GFF3_PATH`.
*   **Polygenic Risk Scoring (PRS)**: Uses Clump-and-Threshold methodology to weight SNPs (using PCA or effect sizes) and evaluates predictive accuracy on a randomized holdout sample split.

---

## 8. 📊 Visualization & Output Generation
*   **Master Dataframes**: Exports a unified `gwas_results.csv` containing every SNP, its p-value, and effect size across *every* model run.
*   **Interactive HTML Plotly Graphs**:
    *   **Manhattan Plots**: Interactive plots where hovering over points reveals SNP IDs and p-values.
    *   **Volcano Plots**: Effect size vs. significance.
    *   **LD Heatmaps**: Interactive visualizations of linkage between top hits.
*   **Automated Summary Report Generation**: 
    *   Uses `gwas_analytics.py` and `matplotlib` to compile a professional **PDF and Markdown** report.
    *   *Report Contents*: Configuration summary, QC drop statistics, Phenotype distribution histograms, PCA variance-explained scree plots, Kinship heatmaps, QQ-plots for all models, $\lambda_{GC}$ comparison tables, and Top Loci tables.
