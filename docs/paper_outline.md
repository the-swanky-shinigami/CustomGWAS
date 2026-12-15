# Publication Pitch & Outline: CustomGWAS Pipeline v3

## 1. Publication Potential & Pitch
**Potential**: High. There is a strong, ongoing demand in the genomics and bioinformatics community for accessible, reproducible, and scalable software tools. While tools like PLINK, GAPIT, and mrMLM exist, they often require steep learning curves, command-line expertise, or fragmented workflows.
**The Pitch**: "CustomGWAS Pipeline v3 is a scalable, end-to-end Jupyter-based framework that democratizes Genome-Wide Association Studies (GWAS). It abstracts away the complex boilerplate of combining Python, R, and Java-based tools (PLINK, Beagle, FarmCPU, BLINK) into a single, interactive, memory-efficient environment. It features automated Quality Control (QC), multi-model associations, and presentation-ready interactive reporting, making rigorous statistical genetics accessible to both bioinformaticians and bench biologists."

## 2. Target Journals
1. **Bioinformatics (Oxford Academic)**: Submit as an *Application Note* (2-page strict limit). Highly prestigious; focuses on utility and novel implementations.
2. **BMC Bioinformatics**: Submit as a *Software Article*. Great for detailed descriptions of the pipeline, architecture, and benchmarking.
3. **GigaScience or GigaByte**: Focuses on reproducible research and large data handling. 
4. **PLOS Computational Biology**: If you can demonstrate a novel biological finding using the tool (Software category).

---

## 3. Paper Outline

### Title Ideas
*   *CustomGWAS: An interactive and scalable end-to-end Python framework for multi-model Genome-Wide Association Studies*
*   *Democratizing GWAS: A comprehensive Jupyter-based pipeline for automated quality control, multi-locus association, and interactive reporting*

### Abstract (approx. 250 words)
*   **Background**: GWAS requires navigating disjointed command-line tools (PLINK, Beagle, R packages) which creates a barrier to entry and hinders reproducibility.
*   **Results**: We introduce CustomGWAS Pipeline v3, an automated Jupyter Notebook workflow that seamlessly integrates CSV/VCF/PLINK data ingestion, rigorous QC, and 9 different association models (including LMM, FarmCPU, BLINK).
*   **Conclusions**: The pipeline provides automated artifact generation, polygenic risk scoring (PRS), and interactive visualizations, enabling researchers to conduct robust GWAS with minimal coding expertise.

### 1. Introduction
*   Brief history of GWAS and the current bottleneck: fragmented tools (R vs. Python vs. CLI).
*   The reproducibility crisis in computational biology.
*   The need for interactive, unified workflows that do not sacrifice computational scalability.
*   *Objective*: Introduce CustomGWAS as a solution that combines the speed of PLINK/C++ with the interactivity of Python/Jupyter and the statistical rigor of R-based multi-locus models.

### 2. Implementation & Architecture
*   **Data Ingestion & Memory Management**: Describe the low-RAM modes, chunked CSV reading, and seamless VCF/PLINK binary integrations.
*   **Automated Quality Control**: Explain the sample and SNP-level QC steps (HWE, MAF, missingness, heterozygosity, LD pruning).
*   **Association Models**: Briefly list the integrated models: Naive GLM, PCA-GLM, LMM, LOCO-LMM, FarmCPU, BLINK, mrMLM. Explain how Python dynamically bridges to R and Java (Beagle) under the hood.
*   **Containerization**: Highlight the Docker implementation ensuring 100% cross-platform reproducibility.

### 3. Key Features & Post-GWAS Analytics
*   **Interactive Visualizations**: Manhattan plots, Volcano plots, LD Heatmaps (mention Plotly/HTML generation).
*   **Automated Reporting**: Explain the PDF/Markdown summary report generation.
*   **Advanced Analytics**: Polygenic Risk Scoring (PRS), LD-clumping, and biological database annotation (MyGene).

### 4. Case Study & Benchmarking (Crucial for Acceptance)

*   **Benchmarking (Phase 1 & 2): CustomGWAS vs C++ Natives**
    *   *Phase 1 (Naive GLM vs PLINK 1.9 & PLINK 2.00a6)*: Replacing `v1.0.0`'s per-SNP `statsmodels` loops with 24-vCPU OpenBLAS FWL projection runs pre-QC `BAAP_clean` 2M SNPs (`2,000,735`) faster than single-threaded `PLINK 1.9 --threads 1` (`13.12 s` [`47.97 CPU-s`] vs. `17.03 s` [`18.01 CPU-s`]) at `13.61 GB` vs. `129.78 MB` Max RSS, while multi-threaded `PLINK 2.00a6 --glm` (`0.56 s`, `3.19 CPU-s`, `155.72 MB`) outperforms Python/BLAS and agrees at 6-digit precision (`R² = 0.99999999999986`).
    *   *Phase 2 (P3D Mixed Model vs GEMMA 0.98.5)*: Replacing `v1.0.0`'s per-SNP loop with CustomGWAS single-$\delta$ P3D LMM (0 PCs, VanRaden GRM) runs `3.78×` faster in wall time (`20.89 s` vs. `78.95 s`) and `1.59×` faster in CPU-seconds (`100.30` vs. `159.15 CPU-s`) than per-SNP REML GEMMA (`-gk 1` + `-lmm 1`, 0 PCs) on 500k SNPs, using `4.66 GB` vs. `383.81 MB` Max RSS, and matches exact GLS at the null covariance to `max |Δ(-log10 P)| <= 2.01e-9`.
    *   *The Pitch*: Explicitly quantify the three-way speed/CPU/RAM trade-off alongside end-to-end orchestration, exact GLS/FWL/PLINK2 verification checks, and `Fast3VmrMLM` scaling to $10{,}000 \times 1\text{M}$ (`943.85 s`, `17.02 GB`).
    *   *Methodological Note for Multi-Locus Models*: For multi-locus models (`BLINK`, `mrMLM`, `Fast3VmrMLM`) plus build-time patched `FarmCPUpp v1.2.0` (`QuickLM.cpp` Eigen matrix-indexing fix), CustomGWAS exports post-QC PLINK binaries, real coordinates, and aligned PCs/covariates and executes R via `Rscript`.

*   **Pipeline Evaluation on Public GWAS Resources**
    *   To verify numerical correctness and multi-species reproducibility, the pipeline was evaluated across three real datasets and one synthetic 10M-cell cohort:
    *   **Arabidopsis thaliana (AtPolyDB `FT10` Calibration & Proximity Audit)**: 194 accessions, 203,813 post-QC SNPs, 42 Horn-PA PCs (`λ_GC`: Naive `3.488` → PCA `1.088` → LMM `0.952` → LOCO-LMM `0.977`). Calibrates cleanly without reproducing legacy Bonferroni `SVP`/`CPL3` claims (lead suggestive `Chr4_486261`, `P = 1.01e-6`, `q = 0.206`, `AT4G01130` `0 bp` [`~25 kb CPL3`]; `SVP` `84.7 kb` away at `7.59e-5`), plus Box–Cox sensitivity recovering `Chr3_6216855` near `LST8-1`.
    *   **Rice (`BAAP` `Mn1_AWD_Grain`)**: 247 accessions, 1,983,910 post-QC SNPs, 5 PCs. `BLINK` and `FarmCPUpp` returned `seqQTN = NULL` (no pseudo-QTN exceeded threshold); `LMM`/`LOCO-LMM` identify `Os08g0282200` (`0 bp`), while `mrMLM` (`21` QTNs) and `Fast3VmrMLM` (`30` QTNs, `62.66 s`, `svpal = 0.05`) capture `10:10324902`, `EP3` (`4,067 bp`, stage-1 `P = 1.89e-8` -> joint `LOD = 122.22`, `P = 2.04e-124`, `MAF = 0.0668`), and `HAK1` (`0 bp`).
    *   **Rice (`3KRG` `CULT_REPRO` Positive Biological Recovery)**: 1,466 accessions, 163,632 post-QC SNPs (`λ_GC`: Naive `24.433` → LMM `0.972`). Recovers Bonferroni-significant `OsBT` (`Os01g0908200`, `0 bp`, `P_LOCO = 4.11e-8`) across LMM, LOCO-LMM, `mrMLM` (`LOD = 11.26`), and `Fast3VmrMLM`.

### 5. Conclusion
*   Summary of the tool's impact on making GWAS more accessible and reproducible.
*   Future directions (e.g., adding deep learning models, cloud deployment).

### 6. Availability and Requirements
*   **Project name**: CustomGWAS Pipeline v3
*   **Project home page**: [Your GitHub URL]
*   **Operating system(s)**: Platform independent (Docker), Linux/macOS/Windows
*   **Programming language**: Python, R, bash
*   **License**: [e.g., MIT, GPLv3]

---

### Appendix: Supplementary Methods (Model Methodologies)

#### 1. Naive GLM (Ordinary Least Squares)
*   **Math**: $Y = X\beta + \epsilon$
*   **Process**: A simple univariate linear regression testing each SNP ($X$) independently against the phenotype ($Y$). 
*   **Deviation**: None. The pipeline implements a highly optimized, vectorized FWL (Frisch-Waugh-Lovell) theorem matrix operation in Python, producing mathematically identical p-values to PLINK's `--linear` flag but executing entirely in-memory.

#### 2. PCA-GLM (Population Structure Correction)
*   **Math**: $Y = X\beta + P\alpha + \epsilon$
*   **Process**: Incorporates Principal Components ($P$) derived from an LD-pruned genotype matrix as fixed covariates to control for broad population stratification.
*   **Deviation**: None. Identical to running PLINK with `--covar` containing PCA eigenvectors.

#### 3. LMM (Single-$\delta$ P3D / EMMAX-Style)
*   **Math**: $Y = X\beta + P\alpha + Zu + \epsilon$, where $u \sim N(0, K\sigma_g^2)$ and $\epsilon \sim N(0, I\sigma_e^2)$
*   **Process**: Controls for both fixed population structure ($P$) and random polygenic relatedness using a VanRaden Genomic Relationship Matrix ($K$).
*   **Implementation**: Estimates $\delta = \sigma_e^2/\sigma_g^2$ once on the null model via bounded 1-D REML (`run_lmm_p3d`), rotates data into the eigenbasis of $K$, and scans SNPs via generalized least squares. Matches exact GLS at the null covariance ($\max |\Delta(-\log_{10} P)| \le 3.23 \times 10^{-9}$) while differing from per-SNP REML (`GEMMA -lmm 1`) where SNPs exhibit large variance-component shifts.

#### 4. LOCO-LMM (Leave-One-Chromosome-Out P3D LMM)
*   **Process**: Identical to P3D LMM, except when testing chromosome $c$, the VanRaden GRM $K_{-c}$ is reconstructed using all post-QC SNPs outside chromosome $c$ and $\delta_{-c}$ is re-estimated under that chromosome's null model.
*   **Implementation**: Eliminates proximal contamination while reusing eigendecomposition per chromosome.

#### 5. Stepwise MLM
*   **Process**: A multi-stage approach. First, a standard LMM is run. The top significant SNPs are then added iteratively as fixed covariates in subsequent scans to discover secondary associated loci that were masked by the primary peaks.
*   **Deviation**: Pipeline specific. CustomGWAS implements an automated forward-selection loop in Python based on standard step-wise inclusion logic. 

#### 6. FarmCPU (Fixed and random model Circuit Probability Unification)
*   **Math/Process**: Iteratively utilizes a Fixed Effect Model (FEM) to test SNPs and a Random Effect Model (REM) to optimize a set of "pseudo-quantitative trait nucleotides (QTNs)". It divides the genome into bins to avoid overfitting.
*   **Implementation**: Bridges post-QC binaries/maps and matched PCs/covariates to `FarmCPUpp::farmcpu` with a build-time `QuickLM.cpp` Eigen row-assignment patch (gated against `stats::lm()` at `<= 1e-10`).

#### 7. BLINK (Bayesian-information and Linkage-disequilibrium Iteratively Nested Keyway)
*   **Process**: An evolution of FarmCPU. It eliminates the genome-binning approach of FarmCPU and replaces it with Linkage Disequilibrium (LD) information, using Bayesian Information Criterion (BIC) to select the optimal model. Faster and often more statistically powerful than FarmCPU.
*   **Implementation**: Bridges to the official `BLINK v0.1.0` R package in an isolated temporary working directory.

#### 8. mrMLM (Multi-locus Random-SNP-effect Mixed Linear Model)
*   **Process**: A two-stage framework. Stage 1 selects potentially associated SNPs using a random-effect mixed model. Stage 2 includes all selected SNPs in a multi-locus model, estimating their true effects using an Empirical Bayes approach.
*   **Implementation**: Bridges post-QC genotypes and `psmatrix` covariates to the official `mrMLM` R package and retains QTN-level detections (`result2`) without genome-wide $\lambda_{GC}$ distortion.

#### 9. Fast3VmrMLM (`Fast3VmrMLM v3.0`)
*   **Process**: Three-variance-component compressed mixed linear model reading PLINK binary `.bed/.bim/.fam` directly via `BEDMatrix` and reporting multi-locus QTNs (`LOD`, effect, `PVE%`).
*   **Implementation**: Executed inside an isolated native-architecture `R 4.3.3` environment (`/opt/fast3-env/bin/Rscript`) integrated cleanly into `GWAS_Pipeline_v3.ipynb` and `run_blink.R`.
