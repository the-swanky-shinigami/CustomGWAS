# CustomGWAS Pipeline

[![DOI](https://img.shields.io/badge/DOI-10.21203%2Frs.3.rs--10466317%2Fv1-blue.svg)](https://doi.org/10.21203/rs.3.rs-10466317/v1)
[![Preprint](https://img.shields.io/badge/Preprint-Research_Square-brightgreen.svg)](https://www.researchsquare.com/article/rs-10466317/v1)

CustomGWAS Pipeline is an end-to-end GWAS (Genome-Wide Association Study) workflow implemented as an interactive Python Jupyter notebook. It provides scalable genotype ingestion, robust quality control, multi-model association testing, post-GWAS follow-up, and reproducible reporting.

This pipeline wraps high-performance libraries (like `pandas-plink`) and mathematically rigorous linear models in a user-friendly, transparent environment, effectively abstracting away the typical boilerplate code of GWAS while allowing researchers complete control over their parameters.

## Core Files
- `GWAS_Pipeline_v3.ipynb`: The primary executable notebook and single user-facing configuration control center.
- `gwas_models.py`: Canonical statistical kernels (FWL vectorized OLS, single-$\delta$ P3D LMM/LOCO-LMM, VanRaden GRM builder, Horn's parallel analysis, and PLINK/GEMMA post-QC exporter).
- `gwas_analytics.py`: Local GFF3 / Ensembl REST nearest-gene + bp-distance annotation and multi-page PDF/Markdown reporting.
- `interactive_plots.py`: Interactive Plotly graphs (Volcano plots, Manhattan plots, LD Heatmaps, Locus-Zoom, LD-clumping) saved as HTML artifacts.
- `r_blink_wrapper.py` & `run_blink.R`: External bridge scripts executing `BLINK`, `FarmCPUpp`, `mrMLM` (`FASTmrMLM`), and `Fast3VmrMLM` on the aligned post-QC matrix and PCs.
- `run_gwas_cli.py`: Optional headless runner executing `GWAS_Pipeline_v3.ipynb` non-interactively with YAML/JSON overrides.

---

## 🚀 Feature Coverage

### 1. Genotype Ingestion & Preprocessing
- **Multi-format Support**: Seamlessly ingest CSV, `.bed/.bim/.fam` PLINK triplets, or VCF genotypes.
- **Auto-conversion**: Includes an ultra-optimized CSV-to-PLINK conversion block for massive raw text datasets.
- **Alignment**: Automatically intersects and aligns genotype samples, phenotype records, and user-provided covariates.

### 2. Quality Control (QC)
- Sample and SNP call-rate filtering.
- Heterozygosity outlier filtering.
- Minor Allele Frequency (MAF) filtering.
- Hardy-Weinberg Equilibrium (HWE) testing and filtering.
- **Imputation**: Support for Mean, Median, KNN, or external Beagle imputation.
- **Phenotype transformation**: Detects skewness and gracefully applies log/Box-Cox transformations if enabled.

### 3. Population Structure & Kinship Correction
- **PCA**: Automatic LD-pruning and PC computation with Horn's permutation-based parallel analysis (`PC_SELECTION_METHOD = 'parallel_analysis'`) or scree elbow (`'elbow'`).
- **Kinship Matrix**: VanRaden allele-frequency-scaled genomic relationship matrix calculation for mixed models (`build_grm`), optionally exported (`EXPORT_POSTQC_PLINK=True`).

### 4. Association Testing Models
The pipeline calculates associations across nested single-locus models and multi-locus R methods:
- **Naive GLM**: Vectorized Frisch-Waugh-Lovell OLS (or logistic regression for binary traits).
- **PCA-GLM**: Vectorized FWL regression incorporating principal components and covariates.
- **LMM (EMMAX / P3D-style)**: Single-variance-component linear mixed model estimating $\delta = \sigma_e^2/\sigma_g^2$ once from the null model via bounded 1-D REML with a VanRaden GRM.
- **LOCO-LMM**: Leave-One-Chromosome-Out P3D LMM rebuilding the GRM and re-estimating $\delta$ per chromosome.
- **Stepwise MLM**: Cofactor-conditioned multi-locus scan.
- **Multi-locus R Models**: Unified integration on post-QC inputs with aligned PCs and real genomic coordinates for `BLINK`, `FarmCPU`/`FarmCPUpp`, `mrMLM` (`FASTmrMLM`), and `Fast3VmrMLM` (`v3.0`, QTN-level).

### 5. Post-GWAS Analytics
- **Calibration Diagnostic ($\lambda_{GC}$)**: Evaluates the genomic inflation factor ($\lambda_{GC}$) across genome-wide scan models (excluding QTN-level `mrMLM`/`Fast3VmrMLM`) alongside comparative QQ plots.
- **False Discovery Control**: Bonferroni and Benjamini-Hochberg FDR ($q$-value) thresholds.
- **Clumping**: Native Python LD-based clumping ($r^2$ + physical window) to collapse significant SNPs into independent Top Loci.
- **Annotation**: Local GFF3/GFF3.gz nearest-gene + exact bp-distance annotation (with Ensembl REST fallback when no local GFF3 is configured).
- **Polygenic Risk Scoring (PRS)**: Clump-and-threshold PRS evaluation with automatic holdout scoring.

---

## 🛠️ Installation & Usage

### Option 1: Docker (Highly Recommended)
Docker abstracts away the underlying operating system. Running this pipeline in Docker guarantees 100% feature parity across **Windows**, **macOS**, and **Linux** systems without manually managing R versions, Python environments, Java installations, or PLINK binaries.

1. Ensure [Docker Desktop](https://www.docker.com/products/docker-desktop) is installed and running on your system.
2. Clone or transfer the directory to your target machine.
3. Open a terminal in the directory and run:
   ```bash
   # Run this ONLY the first time or if you change the Dockerfile/requirements.txt
   docker compose build 
   
   # Run this to start the environment (you can just run this next time you open it)
   docker compose up
   ```
4. Open the Jupyter link provided in the terminal (e.g., `http://127.0.0.1:8888/...`).

> If prompted for a password to connect to the kernel, use "customgwas"

**Caveat - Docker Memory Constraints:** 
For exceptionally large datasets (e.g. Rice 3KRG, containing over 3000 samples and millions of SNPs), Docker's default memory limits (usually 2-8 GB) will trigger `OOM (Out Of Memory)` Kernel crashes or `DLASCL` math errors. 
- **Solution**: Open Docker Desktop Settings -> Resources, and increase your Memory Limit to at least 16GB (or 32GB+ for massive arrays), and increase Swap. 

### Option 2: Native Host (Python Virtual Environment)
If you prefer running natively, you must have Python 3.10+, R, Java, and PLINK installed on your host OS.

1. Install system dependencies:
   - [PLINK 1.9](https://www.cog-genomics.org/plink/1.9/) (must be accessible in `$PATH` or in the working directory).
   - [Java](https://www.java.com/en/) (required if Beagle imputation is enabled).
   - [R](https://www.r-project.org/) and `Rscript` (required for BLINK, FarmCPU, mrMLM).
2. Install Python dependencies:
   ```bash
   python3 -m venv .venv
   source .venv/bin/activate  # On Windows: .venv\Scripts\activate
   pip install -r requirements.txt
   ```
3. Install R dependencies:
   ```R
   install.packages(c("MASS", "mrMLM", "BLINK", "FarmCPUpp"))
   ```
4. Run `jupyter notebook` and open `GWAS_Pipeline_v3.ipynb`.

---

## 📁 Transferring the Pipeline
If you wish to move this tool to another computer and run it via Docker, simply copy the entire root directory, or at a minimum, ensure the following files are preserved:

**Required Files for Docker Execution**:
- `Dockerfile`
- `docker-compose.yml`
- `requirements.txt`
- `docker/install_r_packages.R`
- `docker/entrypoint.sh`

**Required Files for Pipeline Execution**:
- `GWAS_Pipeline_v3.ipynb` (main notebook & single configuration control center)
- `gwas_models.py`
- `gwas_analytics.py`
- `interactive_plots.py`
- `r_blink_wrapper.py` & `run_blink.R`
- `run_gwas_cli.py` (optional headless CLI runner for `GWAS_Pipeline_v3.ipynb`)
- `beagle.27Feb25.75f.jar` (if Beagle imputation is enabled)
- Local `.gff3` / `.gff3.gz` annotation files (optional, or live Ensembl REST fallback)
- Your `runs/` directory (if you wish to keep past logs/results)
- Your input datasets (`.csv`, `.bed/.bim/.fam`, `.vcf`)

*(Note: There are absolutely no OS-specific complications when using Docker. The pipeline will operate identically on Windows, Linux, and macOS. The wrapper scripts intelligently map execution paths automatically).*

---

## 📝 Outputs and Reporting

All outputs for a single execution are isolated within timestamped directories under `runs/` (e.g. `runs/GWAS_v3_output_20260428_112911`). 

Inside, you will find:
1. `*_gwas_results.csv`: The master table containing p-values and effect sizes across completed genome-wide scan models.
2. `*_qtn_results.csv`: Multi-locus QTN detections (`LOD`, effect, `PVE%`) when `mrMLM` or `Fast3VmrMLM` are enabled.
3. `*_top_loci_*.csv`: LD-clumped significant hits annotated with nearest genes and bp distances.
4. `*_Summary_Report.md` / `*.pdf`: Auto-generated summary report covering configuration, QC, model comparison, plots, QTN detections, and tool versions.
5. `*.html`: Interactive Manhattan, Volcano, LD Heatmap, and Locus-Zoom plots.
6. `config_snapshot.json` & `*_pipeline.log`: Full parameter, Git commit, and software/package version provenance (plus `postqc.*` & `postqc_GRM.txt` when `EXPORT_POSTQC_PLINK=True`).

## Included Sample Data

To help you get started, this repository includes sample datasets:

   * ```Sample_Genotype_Data.csv```: A sample genotype file containing SNP data for a number of individuals.

   * ```Sample_Phenotype_Data.csv```: A corresponding phenotype file with trait values for the same individuals.

These files can be configured in the notebook, so you can run the pipeline out-of-the-box to see how it works.

## How to Cite

If you use CustomGWAS in your research, please cite our preprint:

> Saumya Dwivedi, Adithya V, Rajesh R. et al. CustomGWAS: A Standardized End-to-End Framework for Reproducible Genome-Wide Association Studies, 14 September 2026, PREPRINT (Version 1) available at Research Square [https://doi.org/10.21203/rs.3.rs-10466317/v1]

### BibTeX

```bibtex
@article{Dwivedi2026CustomGWAS,
  author    = {Dwivedi, Saumya and Adithya, V. and Rajesh, R. and Manickavelu, Alagu},
  title     = {CustomGWAS: A Standardized End-to-End Framework for Reproducible Genome-Wide Association Studies},
  journal   = {Research Square (Preprint)},
  year      = {2026},
  doi       = {10.21203/rs.3.rs-10466317/v1},
  url       = {[https://doi.org/10.21203/rs.3.rs-10466317/v1](https://doi.org/10.21203/rs.3.rs-10466317/v1)}
}
```

## How to Contribute

We actively welcome contributions from the community, whether it's new features, bug fixes, or enhancements. Researchers and developers are encouraged to fork the repository, suggest modifications, and submit pull requests to help make CustomGWAS even more robust and accessible for all users.

## Authors and Contributors (ORCIDs)

Saumya Dwivedi: 0009-0007-5524-9582

Dr. Adithya V.: 0000-0001-8977-1984

Dr. Rajesh R.: 0000-0001-8648-1041

Dr. Alagu Manickavelu: 0000-0003-2875-2290


Corresponding Author: Alagu Manickavelu
Email:  amanicks@cukerala.ac.in

