# CustomGWAS Pipeline (`v1.1-mgg`)

[![DOI](https://img.shields.io/badge/DOI-10.21203%2Frs.3.rs--10466317%2Fv1-blue.svg)](https://doi.org/10.21203/rs.3.rs-10466317/v1)
[![Preprint](https://img.shields.io/badge/Preprint-Research_Square-brightgreen.svg)](https://www.researchsquare.com/article/rs-10466317/v1)

CustomGWAS is a containerized, end-to-end Genome-Wide Association Study (GWAS) framework designed around a single Jupyter notebook (`GWAS_Pipeline_v3.ipynb`) as the user-facing configuration control center, paired with an optional headless CLI runner (`run_gwas_cli.py`) for batch/YAML execution.

It unifies multi-format genotype ingestion (`CSV`, PLINK `.bed/.bim/.fam`, `VCF`), deterministic quality control, population structure & VanRaden kinship calculation, fast vectorized Python GLM/P3D-LMM/LOCO-LMM kernels, external R multi-locus models (`BLINK`, `FarmCPUpp`, `mrMLM`, `Fast3VmrMLM v3.0`), nearest-gene annotation (`local GFF3` / Ensembl REST), Polygenic Risk Scoring (PRS), interactive Plotly dashboards, and automated PDF/Markdown reporting.

---

## Repository Branches

- **`main`**: Lean end-user release containing only the runtime pipeline, Docker environment, sample datasets, and documentation needed to install and run CustomGWAS on your own datasets.
- **`mgg-revision` (`tag v1.1-mgg`)**: Manuscript revision & reviewer verification branch adding `revision_configs/`, `benchmarks/`, `reproducibility/`, and `docs/` (`excluded` from runtime Docker images via `.dockerignore`).

---

## Quickstart with Docker (Recommended)

Docker isolates `Python 3.12`, `PLINK 1.9`, `PLINK 2.00a6`, `GEMMA 0.98.5`, `OpenJDK 17` (`Beagle 5.5`), base `R 4.6.2` (`BLINK`, `FarmCPUpp`, `mrMLM`), and `/opt/fast3-env` `R 4.3.3` (`Fast3VmrMLM v3.0`) consistently across macOS, Linux, and Windows.

### 1. Prerequisites
- Install [Docker Desktop](https://www.docker.com/products/docker-desktop) (or Docker Engine + Compose v2).
- Allocate adequate RAM in **Docker Desktop -> Settings -> Resources** (`>= 16 GB` recommended; see [Memory Sizing Guide](#memory-sizing-guide)). `docker-compose.yml` sets `shm_size: "32gb"` and mounts the repository folder into `/work`.

### 2. Build & Start JupyterLab
```bash
git clone https://github.com/the-swanky-shinigami/CustomGWAS.git
cd CustomGWAS
docker compose build      # Run once (or after modifying Dockerfile/requirements.txt)
docker compose up -d
```

Open **`http://127.0.0.1:8888/?token=customgwas`** in your browser (default `JUPYTER_TOKEN` is `customgwas`; override via `JUPYTER_TOKEN=your_secret docker compose up -d`), open **`GWAS_Pipeline_v3.ipynb`**, review Cell 3 (`# --- USER CONFIGURATION START ---`), and run all cells.

### 3. Run the Built-in Sample Dataset Out-of-the-Box
`GWAS_Pipeline_v3.ipynb` ships with clean cleared cell outputs and defaults pointing to the included 100-sample toy dataset (`Sample_Genotype_Data.csv` and `Sample_Phenotype_Data.csv`, trait `Trait_Name`):
- **In JupyterLab:** Open `GWAS_Pipeline_v3.ipynb` and click **Run -> Run All Cells**.
- **Via headless CLI (keeps `GWAS_Pipeline_v3.ipynb` clean and writes all outputs inside `runs/`):**
  ```bash
  docker compose run --rm customgwas python run_gwas_cli.py
  ```

---

## Running Your Own Data (Notebook or Headless CLI)

Place your genotype, phenotype, optional covariate, and optional `.gff3`/`.gff3.gz` annotation files inside the repository folder (for example in a local `data/` directory, which is `.gitignore`d) so they are visible inside `/work` in the container.

### Option A: Interactive Notebook (`GWAS_Pipeline_v3.ipynb`)
Edit Cell 3 (`# --- USER CONFIGURATION START ---` ... `# --- USER CONFIGURATION END ---`) and run all cells. You do **not** need to edit any external Python or R file.

### Option B: Headless CLI / YAML (`run_gwas_cli.py`)
`run_gwas_cli.py` parses Cell 3 directly as its parameter defaults, validates overrides, and executes the notebook non-interactively while saving the executed `.ipynb` and `config_snapshot.json` inside `runs/<OUTPUT_PREFIX>_<timestamp>/`:

```bash
# 1. Generate a YAML template matching all notebook parameters
docker compose run --rm customgwas python run_gwas_cli.py --template --out my_config.yaml

# 2. Preview resolved config without running
docker compose run --rm customgwas python run_gwas_cli.py --config my_config.yaml --dry-run

# 3. Execute from YAML config
docker compose run --rm customgwas python run_gwas_cli.py --config my_config.yaml --timeout 21600

# 4. Quick one-off overrides directly from CLI flags
docker compose run --rm customgwas python run_gwas_cli.py \
  --geno data/my_panel --format plink \
  --pheno data/my_pheno.csv --trait-name Yield --species rice \
  --maf 0.05 --label Yield_Run1
```

Available quick CLI flags: `--geno`, `--pheno`, `--format {csv,plink,vcf}`, `--species`, `--trait-type {continuous,binary}`, `--trait-name`, `--label`, `--maf`, `--pcs` (fixes `NUM_PCS` and sets `AUTO_SELECT_PCS=False`), `--timeout` (default `14400` s), `--dry-run`, `--template`, `--out`.

---

## Configuration Guide (Cell 3 in `GWAS_Pipeline_v3.ipynb`)

### Input Formats & Alignment
| Parameter | Purpose | Options / Notes |
|---|---|---|
| `GENO_PATH`, `GENO_FORMAT` | Genotype input path & format | `'csv'` (CSV matrix with `Sample` ID column), `'plink'` (`.bed/.bim/.fam` prefix without extension), `'vcf'` (`.vcf` / `.vcf.gz`). Large CSVs (`> LARGE_FILE_THRESHOLD_MB`) auto-convert for scalable loading. |
| `PHENO_PATH`, `TRAIT_NAME` | Phenotype CSV & target column | CSV with `Sample` ID column + numeric continuous or binary trait column. |
| `TRAIT_TYPE` | Trait model family | `'continuous'` (FWL OLS / LMM / multi-locus) or `'binary'` (logistic regression / binary workflows). |
| `COVARIATE_PATH`, `COVARIATE_COLUMNS` | Optional fixed covariates | CSV indexed by sample ID (`None` to skip). All retained GWAS samples must be present (missing covariate rows raise an explicit error rather than silent zero-filling). |

### Quality Control, Imputation & Population Structure
- **Deterministic filter order:** sample–phenotype intersection -> sample call-rate (`SAMPLE_CALLRATE_THRESHOLD`) -> optional heterozygosity outlier filter (`HET_RATE_FILTER`, `HET_RATE_N_SD`) -> SNP call-rate (`SNP_CALLRATE_THRESHOLD`) -> optional HWE (`RUN_HWE_FILTER`, `HWE_P_THRESHOLD`) -> minor allele frequency (`MAF_THRESHOLD`) -> missing-genotype imputation (`IMPUTATION_METHOD` in `'mean'`, `'median'`, `'knn'`, or `RUN_BEAGLE_IMPUTATION=True` via `beagle.27Feb25.75f.jar`) -> LD pruning (`LD_PRUNE_BEFORE_PCA`, window `50`, step `10`, $r^2 = 0.5$) -> PCA -> VanRaden GRM.
- **PC Selection (`AUTO_SELECT_PCS`, `PC_SELECTION_METHOD`):** `'parallel_analysis'` selects significant PCs via Horn's permutation test (`PARALLEL_ANALYSIS_PERMS=50`, `95th` percentile); `'elbow'` uses scree curvature; set `AUTO_SELECT_PCS=False` to use fixed `NUM_PCS`.
- **Post-QC Binary Export (`EXPORT_POSTQC_PLINK`, `POSTQC_EXPORT_MODE`):** Automatically enabled whenever any external R model runs; exports aligned `postqc.bed/.bim/.fam`, `postqc_pheno.txt`, `postqc_pcs.txt`, `postqc_covar.txt`, and `postqc_GRM.txt` (`'pre_imputation'` preserves missing calls; `'beagle_hardcall'` / `'imputed_rounded'` exports hard calls).

### Association Models (`RUN_*`)
| Flag | Method | Implementation |
|---|---|---|
| `RUN_NAIVE_GLM` | Unadjusted GLM | Vectorized Frisch–Waugh–Lovell OLS / Logit (`gwas_models.py`) |
| `RUN_PCA_GLM` | PC-adjusted GLM | Vectorized FWL regression adjusting for PCs + covariates |
| `RUN_LMM` | Single-$\delta$ P3D / EMMAX-style LMM | VanRaden GRM spectral decomposition + 1-D null REML ($\delta = \sigma_e^2/\sigma_g^2$) |
| `RUN_LOCO_LMM` | Leave-One-Chromosome-Out P3D LMM | Rebuilds GRM & re-estimates null $\delta$ excluding each tested chromosome |
| `RUN_MLM_STEPWISE` | Stepwise cofactor scan | Forward LD-pruned cofactor conditioning via FWL OLS |
| `RUN_BLINK` | `BLINK v0.1.0` | External R bridge on `postqc` + aligned PCs (`run_blink.R`) |
| `RUN_FARMCPU` | `FarmCPUpp v1.2.0` | External R bridge (`CV` fixed effects + patched `QuickLM.cpp`) |
| `RUN_MRMLM` | `mrMLM::FASTmrMLM v5.0.1` | Empirical Bayes multi-locus QTN detection (`result2`) |
| `RUN_FAST3VMRMLM` | `Fast3VmrMLM v3.0` | Native `R 4.3.3` QTN detection on PLINK binary (`FAST3VMRMLM_STAGE1_ALPHA` auto `svpal` or explicit float) |

Set `N_THREADS` to control OpenBLAS/R thread allocation during association scans and external R runners.

### Annotation & Post-GWAS
- **`ANNOTATION_SOURCE` & `GFF3_PATH`:** `'auto'` checks `data/` for a matching local `.gff3`/`.gff3.gz` (e.g., Rice `IRGSP-1.0` or Arabidopsis `TAIR10`) and falls back to Ensembl REST; `'gff3'` enforces offline local GFF3 nearest-gene + exact bp-distance annotation; `'ensembl'` queries Ensembl REST directly.
- **`CLUMP_*` / `RUN_PRS` / `RUN_LOCUS_ZOOM` / `RUN_COJO`:** LD clumping (`CLUMP_R2_THRESHOLD`, `CLUMP_WINDOW_KB`, `CLUMP_P_THRESHOLD`), holdout Polygenic Risk Scoring, LocusZoom panels, and conditional secondary analysis.

### Memory Sizing Guide
Dense single-locus Python arrays use double precision (`float64`), requiring roughly **`3–4 × (n × p × 8 bytes)`** peak RAM across loading, QC/imputation, and scanning (e.g., `~32 GB` at $n = 1{,}466, p = 163{,}632$; `~13.6 GB` at $n = 247, p = 2\text{M}$). For tighter RAM budgets:
- Set **`FORCE_FLOAT32 = True`** to halve matrix memory, and/or **`LOW_RAM_MODE = True`**.
- For very large panels ($n \ge 5{,}000, p \ge 1\text{M}$) on workstation RAM budgets, enable **`RUN_FAST3VMRMLM = True`** (reads `postqc.bed` lazily via `BEDMatrix`, scaling `10,000 × 1,000,000` in ~`17.0 GB` RAM) and selectively disable dense full-panel LMM/LOCO if needed.

---

## Native Host Installation (Alternative to Docker)

Docker is strongly recommended because `PLINK 1.9` source compilation, patched `FarmCPUpp`, and the isolated `R 4.3.3` ABI for `Fast3VmrMLM` are pre-configured. If running natively on Linux/macOS:
1. Install system tools on `$PATH`: `PLINK 1.9` (`plink`), `OpenJDK 17+` (`java`, for Beagle), and `R` / `Rscript` (`>= 4.3`). Optionally install `PLINK 2` and `GEMMA`.
2. Create a Python virtual environment and install dependencies:
   ```bash
   python3 -m venv .venv
   source .venv/bin/activate
   pip install -r requirements.txt
   ```
3. Install R dependencies using [docker/install_r_packages.R](docker/install_r_packages.R) (which applies the `FarmCPUpp` `RcppEigen 0.5.0.1-1` `QuickLM.cpp` fix and installs `BLINK` and `mrMLM`), and follow [Dockerfile](Dockerfile) lines 72–91 if adding `Fast3VmrMLM v3.0`.
4. Launch `jupyter lab GWAS_Pipeline_v3.ipynb` or execute `python run_gwas_cli.py`.

---

## Outputs Structure (`runs/`)

Each execution creates an isolated directory `runs/<OUTPUT_PREFIX>_<YYYYMMDD_HHMMSS>/` containing:
- `*_gwas_results.csv`: Merged per-SNP p-values and effect sizes across genome-wide scan models.
- `*_qtn_results.csv`: Joint-model QTN detections (`LOD`, effect, `p_value`, `PVE%`) from `mrMLM` / `Fast3VmrMLM`.
- `*_top_loci_*.csv`: LD-clumped lead loci annotated with nearest gene ID/symbol and distance (bp).
- `*_Summary_Report.pdf` & `*_Summary_Report.md`: Complete QC, structure, inflation ($\lambda_{GC}$), Manhattan/QQ figures, top loci, and software provenance report.
- `*.html`: Interactive Plotly Manhattan, Volcano, LD Heatmap, and LocusZoom visualizations.
- `config_snapshot.json`, `*_pipeline.log`, executed `.ipynb` (via CLI), and optional `postqc.*` / `postqc_GRM.txt` exports.

---

## Repository Files Overview

### Core Runtime Files
- `GWAS_Pipeline_v3.ipynb`: Primary user notebook & single configuration source of truth (shipped with cleared outputs and sample defaults).
- `gwas_models.py`: Shared vectorized FWL GLM, single-$\delta$ P3D LMM/LOCO-LMM, VanRaden GRM builder, Horn's parallel analysis, and PLINK/GEMMA post-QC exporter.
- `gwas_analytics.py`: Local GFF3 / Ensembl REST nearest-gene + bp-distance annotation and automated PDF/Markdown reporting.
- `interactive_plots.py`: Interactive HTML Plotly visualizations & LD clumping helpers.
- `r_blink_wrapper.py` & `run_blink.R`: Standardized post-QC bridge invoking R `BLINK`, `FarmCPUpp`, `mrMLM`, and `Fast3VmrMLM`.
- `run_gwas_cli.py`: Optional non-interactive notebook executor supporting `--template`, `--config`, `--dry-run`, and CLI overrides.
- `Dockerfile`, `docker-compose.yml`, `requirements.txt`, `docker/entrypoint.sh`, `docker/install_r_packages.R`: Reproducible container recipe.
- `Sample_Genotype_Data.csv`, `Sample_Phenotype_Data.csv`, `beagle.27Feb25.75f.jar`: Out-of-the-box test dataset and Beagle 5.5 JAR.

### Manuscript Revision & Reviewer Verification (`mgg-revision` branch)
- [`reproducibility/README.md`](reproducibility/README.md): Script-to-evidence map covering `fwl_vs_statsmodels.py`, `gls_null_cov_check.py`, `measure_fast3_rss.py`, figure regeneration (`make_figures.py`), supplementary table generation (`build_online_resource.py`), manuscript assembly (`build_manuscript.py`), and `final_gate_audit.py`.
- `benchmarks/`: Containerized `/usr/bin/time -v` Phase 1 GLM (`PLINK 1.9`, `PLINK 2.00a6`, `CustomGWAS`), Phase 2 LMM (`GEMMA 0.98.5`, `CustomGWAS`), full-panel parity (`--mode parity`), and $10{,}000 \times 1\text{M}$ synthetic scaling (`--mode scale-sim`).
- `revision_configs/`: YAML configurations reproducing `FT10` (raw & Box–Cox), `BAAP 2M`, and `3KRG` (`CULT_REPRO`).
- [`docs/feature_list.md`](docs/feature_list.md) & [`docs/benchmarking_details.md`](docs/benchmarking_details.md): Detailed feature reference and containerized benchmark logs.

---

## Citation

If you use CustomGWAS in your research, please cite:

> Saumya Dwivedi, Adithya V, Rajesh R. et al. *CustomGWAS: A Standardized End-to-End Framework for Reproducible Genome-Wide Association Studies*, Research Square Preprint (2026), DOI: [`10.21203/rs.3.rs-10466317/v1`](https://doi.org/10.21203/rs.3.rs-10466317/v1).

```bibtex
@article{Dwivedi2026CustomGWAS,
  author    = {Dwivedi, Saumya and Adithya, V. and Rajesh, R. and Manickavelu, Alagu},
  title     = {CustomGWAS: A Standardized End-to-End Framework for Reproducible Genome-Wide Association Studies},
  journal   = {Research Square (Preprint)},
  year      = {2026},
  doi       = {10.21203/rs.3.rs-10466317/v1},
  url       = {https://doi.org/10.21203/rs.3.rs-10466317/v1}
}
```

## Authors & Contact
- **Saumya Dwivedi** (`0009-0007-5524-9582`)
- **Dr. Adithya V.** (`0000-0001-8977-1984`)
- **Dr. Rajesh R.** (`0000-0001-8648-1041`)
- **Prof. Manickavelu Alagu** (`0000-0003-2875-2290`, Corresponding Author — `amanicks@cukerala.ac.in`)

Licensed under the [MIT License](LICENSE).
