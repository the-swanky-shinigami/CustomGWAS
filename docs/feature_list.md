# 🧬 CustomGWAS Pipeline: Comprehensive Feature List & Process Flow

This document details every feature, tool, and methodological step executed by the CustomGWAS pipeline, from the underlying Docker architecture to the final generated PDF reports.

---

## 1. 🐳 Architecture & Containerization
The pipeline is fully containerized to guarantee 100% reproducibility across Linux, macOS, and Windows.

*   **Base Image**: `rocker/r2u:24.04` (Ubuntu 24.04 with optimized R binaries).
*   **System Dependencies**: Automatically provisions `Python 3.10+`, `R`, `Java 17 JRE` (for Beagle), `bcftools`, and C++ compilers.
*   **PLINK Integration**: Pre-installs raw C++ `PLINK 1.9 / 2.0` binaries in the system `$PATH`.
*   **Python Environment**: An isolated virtual environment containing heavy analytical libraries (`numpy`, `pandas`, `statsmodels`, `scipy`, `pandas-plink`, `plotly`).
*   **R Environment**: Pre-compiled installations of advanced multi-locus GWAS packages (`FarmCPUpp`, `BLINK`, `mrMLM`, `MASS`).
*   **Jupyter Interface**: Exposes a Jupyter Notebook server on port `8888` mapped directly to your local workspace volume.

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
*   **Strict Intersect Alignment**: The pipeline mathematically intersects the Genotype, Phenotype, and Covariate datasets, instantly dropping any sample that doesn't perfectly exist across all provided files.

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
*   **Beagle Haplotype Imputation**: Bridges to the `Java`-based Beagle 5.4 software for advanced probabilistic imputation based on linkage disequilibrium (LD).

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
The pipeline runs the dataset through up to 8 distinct mathematical models in a single pass.

### Native Python Implementations (In-Memory Matrix Algebra)
1.  **Naive GLM**: Fast Ordinary Least Squares ($Y = X\beta + \epsilon$). Highly prone to inflation; acts as a baseline.
2.  **PCA-GLM**: Multiple linear regression incorporating the calculated PCs as fixed effects ($Y = X\beta + P\alpha + \epsilon$).
3.  **LMM (EMMAX)**: A Linear Mixed Model incorporating PCs as fixed effects and the Kinship matrix as a random effect. Uses the computationally efficient P3D algorithm to evaluate variance components once.
4.  **LOCO-LMM**: Leave-One-Chromosome-Out LMM. Builds a unique Kinship matrix per chromosome (excluding the chromosome being tested) to prevent "proximal contamination."
5.  **Stepwise MLM**: Runs a primary scan, isolates top significant hits, and iteratively adds them as fixed covariates in subsequent scans to uncover masked secondary peaks.

### Multi-Locus R Bridges (Calling Native R Packages)
*The pipeline dumps QC'd data to temporary files and calls these official R algorithms, guaranteeing no mathematical deviations from published literature.*
6.  **FarmCPU**: Iteratively segments the genome into bins, optimizing pseudo-QTNs using alternating Fixed and Random effect models.
7.  **BLINK**: Replaces FarmCPU's bins with LD-information and uses Bayesian Information Criterion (BIC) for faster, more powerful model selection.
8.  **mrMLM**: Multi-Locus Random-SNP-effect Mixed Linear Model using an Empirical Bayes methodology for exact multi-locus effect estimation.

---

## 7. 🔬 Post-GWAS Analytics
*   **Genomic Inflation ($\lambda_{GC}$)**: Calculates the median chi-square test statistic for every executed model.
*   **Model Recommendation Engine**: Automatically analyzes the $\lambda_{GC}$ array and highlights the model closest to `1.0` (perfect calibration, no false inflation).
*   **Significance Thresholds**: Computes the strict Bonferroni threshold and the Benjamini-Hochberg False Discovery Rate (FDR).
*   **LD-Clumping**: Parses thousands of significant SNPs and collapses them into independent "Top Loci" based on a specified physical window (kb) and $r^2$ linkage threshold.
*   **Biological Annotation**: Automatically queries the `MyGene.info` REST API (or local GFF3 files for non-human species) to annotate the nearest genes mapping to the clumped Top Loci.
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
