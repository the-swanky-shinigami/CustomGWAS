#!/usr/bin/env Rscript
# Runner for BLINK, FarmCPUpp/FarmCPU, mrMLM (FASTmrMLM), and Fast3VmrMLM.
# Captures R session/package versions, preserves real coordinates from --map,
# aligns PCs/covariates strictly, and parses multi-locus QTN outputs accurately.

options(scipen = 999)

# Preserve integer coordinates while allowing scientific notation on ultra-small P-values
# so downstream pandas read_csv parsers never underflow fixed-decimal strings to 0.0.
write_gwas_csv <- function(df, path) {
  df_out <- df
  if ("pos" %in% names(df_out)) {
    p_int <- suppressWarnings(as.integer(df_out$pos))
    df_out$pos <- ifelse(is.na(p_int), as.character(df_out$pos), sprintf("%d", p_int))
  }
  old_scipen <- getOption("scipen")
  on.exit(options(scipen = old_scipen), add = TRUE)
  options(scipen = 0)
  write.csv(df_out, file = path, row.names = FALSE)
}

args <- commandArgs(trailingOnly = TRUE)
parse_args <- function(args) {
  out <- list()
  i <- 1
  while (i <= length(args)) {
    a <- args[i]
    if (grepl('^--', a)) {
      key <- sub('^--', '', a)
      if (i < length(args) && !grepl('^--', args[i + 1])) {
        out[[key]] <- args[i + 1]
        i <- i + 2
      } else {
        out[[key]] <- TRUE
        i <- i + 1
      }
    } else {
      i <- i + 1
    }
  }
  return(out)
}

opts <- parse_args(args)
geno_csv <- opts$geno_csv
geno_bed <- opts$geno_bed
pheno <- opts$pheno
covar <- opts$covar
map_file <- opts$map
out_pref <- ifelse(!is.null(opts$out), opts$out, 'blink_out')
trait <- ifelse(!is.null(opts$trait), opts$trait, '')
chunk_size <- as.integer(ifelse(!is.null(opts$chunk_size), opts$chunk_size, 2000))
method <- tolower(ifelse(!is.null(opts$method), opts$method, 'blink'))
threads <- max(1L, as.integer(ifelse(!is.null(opts$threads), opts$threads, 1L)))
strict_native <- !is.null(opts$strict_native) && as.character(opts$strict_native) %in% c('1', 'TRUE', 'True', 'true')
fast3_pheno <- opts$fast3_pheno
fast3_pcs <- opts$fast3_pcs
svpal_arg <- opts$svpal
svrad_arg <- ifelse(!is.null(opts$svrad), as.numeric(opts$svrad), 20000)
svmlod_arg <- ifelse(!is.null(opts$svmlod), as.numeric(opts$svmlod), 3.0)

# Stage B1: Capture exact R version, package versions, and sessionInfo()
pkg_check <- c(
  'mrMLM', 'BLINK', 'blink', 'FarmCPUpp', 'FarmCPU', 'Fast3VmrMLM',
  'data.table', 'optparse', 'bigmemory', 'MASS', 'BEDMatrix', 'pgenlibr', 'openxlsx'
)
pkg_ver_lines <- vapply(pkg_check, function(p) {
  ver <- tryCatch(as.character(packageVersion(p)), error = function(e) 'NA')
  sprintf('%-15s %s', paste0(p, ':'), ver)
}, character(1))

sess_out_path <- paste0(out_pref, '_r_sessioninfo.txt')
sess_dir <- dirname(sess_out_path)
if (!dir.exists(sess_dir)) dir.create(sess_dir, recursive = TRUE, showWarnings = FALSE)
sess_header <- c(
  sprintf('R.version.string: %s', R.version.string),
  sprintf('Platform: %s', R.version$platform),
  sprintf('Method: %s', method),
  sprintf('Threads: %d', threads),
  sprintf('Timestamp: %s', format(Sys.time(), '%Y-%m-%d %H:%M:%S %Z')),
  'Package Versions:',
  paste0('  ', pkg_ver_lines),
  '',
  '--- sessionInfo() ---',
  capture.output(sessionInfo())
)
writeLines(sess_header, con = sess_out_path)
cat(sprintf('run_blink.R starting: method=%s threads=%d strict_native=%s\n', method, threads, strict_native))
cat(sprintf('  %s\n', R.version.string))
cat(sprintf('  R session file: %s\n', sess_out_path))
for (ln in pkg_ver_lines) {
  if (!grepl('NA$', ln)) cat(sprintf('  %s\n', ln))
}

suppressMessages({
  require(data.table)
  require(MASS)
})

pick_col <- function(df, candidates) {
  nm <- names(df)
  nml <- tolower(nm)
  for (cn in candidates) {
    hit <- which(nml == tolower(cn))
    if (length(hit) > 0) return(nm[hit[1]])
  }
  return(NULL)
}

align_covariates <- function(covar_path, target_samples) {
  if (is.null(covar_path) || !nzchar(covar_path)) return(NULL)
  if (!file.exists(covar_path)) stop(sprintf('Covariate file not found: %s', covar_path))
  cov_df <- data.table::fread(covar_path, data.table = FALSE)
  if (ncol(cov_df) < 2) stop(sprintf('Covariate file must have >=2 columns: %s', covar_path))
  cnames <- names(cov_df)
  if (ncol(cov_df) >= 3 && all(c('FID', 'IID') %in% cnames[1:2])) {
    cov_ids <- as.character(cov_df[[2]])
    cov_vals_df <- cov_df[, 3:ncol(cov_df), drop = FALSE]
  } else {
    cov_ids <- as.character(cov_df[[1]])
    cov_vals_df <- cov_df[, 2:ncol(cov_df), drop = FALSE]
  }
  idx <- match(target_samples, cov_ids)
  if (anyNA(idx)) {
    n_miss <- sum(is.na(idx))
    stop(sprintf('Covariate file %s missing %d/%d aligned sample IDs', covar_path, n_miss, length(target_samples)))
  }
  cov_sub <- cov_vals_df[idx, , drop = FALSE]
  cov_mat <- as.matrix(cov_sub)
  suppressWarnings(storage.mode(cov_mat) <- 'numeric')
  if (anyNA(cov_mat)) {
    stop(sprintf('Covariate matrix from %s contains non-finite/NA values after alignment', covar_path))
  }
  # Drop zero-variance covariates to avoid singular X'X
  if (ncol(cov_mat) > 0) {
    sds <- apply(cov_mat, 2, sd)
    keep_c <- which(is.finite(sds) & sds > 1e-12)
    if (length(keep_c) < ncol(cov_mat)) {
      warning(sprintf('Dropped %d constant/zero-variance covariate column(s)', ncol(cov_mat) - length(keep_c)))
      cov_mat <- cov_mat[, keep_c, drop = FALSE]
    }
  }
  cat(sprintf('covariates: %d columns aligned for %d samples\n', ncol(cov_mat), nrow(cov_mat)))
  return(cov_mat)
}

norm_chrom_int <- function(vals) {
  s <- as.character(vals)
  s <- sub('^chr', '', s, ignore.case = TRUE)
  s[toupper(s) == 'X'] <- '23'
  s[toupper(s) == 'Y'] <- '24'
  s[toupper(s) %in% c('MT', 'M')] <- '25'
  out <- suppressWarnings(as.integer(s))
  out[!is.finite(out)] <- 1L
  return(out)
}

parse_map_coords <- function(snp_cols, map_path = NULL, is_plink_raw = FALSE) {
  clean_snps <- snp_cols
  map_df <- NULL
  if (!is.null(map_path) && nzchar(map_path) && file.exists(map_path)) {
    map_df <- data.table::fread(map_path, data.table = FALSE)
    c_snp <- pick_col(map_df, c('SNP', 'SNP_ID', 'rs#', 'marker'))
    c_chr <- pick_col(map_df, c('chrom', 'chr', 'Chromosome'))
    c_pos <- pick_col(map_df, c('pos', 'bp', 'Position'))
    if (!is.null(c_snp) && !is.null(c_chr) && !is.null(c_pos)) {
      map_snps <- as.character(map_df[[c_snp]])
      exact_hits <- match(snp_cols, map_snps)
      if (all(!is.na(exact_hits))) {
        clean_snps <- snp_cols
        hits <- exact_hits
      } else if (is_plink_raw) {
        # PLINK --recodeA appends _<counted_allele> to BIM SNP IDs
        stripped <- sub('_[^_]+$', '', snp_cols)
        strip_hits <- match(stripped, map_snps)
        if (all(!is.na(strip_hits))) {
          clean_snps <- stripped
          hits <- strip_hits
        } else {
          hits <- ifelse(!is.na(exact_hits), exact_hits, strip_hits)
          clean_snps <- ifelse(!is.na(exact_hits), snp_cols, stripped)
        }
      } else {
        hits <- exact_hits
      }
      if (any(!is.na(hits))) {
        matched_n <- sum(!is.na(hits))
        cat(sprintf('Map coordinates matched via %s: %d/%d SNPs\n', map_path, matched_n, length(snp_cols)))
        chr_out <- rep(1L, length(snp_cols))
        pos_out <- seq_along(snp_cols)
        ok <- which(!is.na(hits))
        chr_out[ok] <- norm_chrom_int(map_df[[c_chr]][hits[ok]])
        pos_out[ok] <- suppressWarnings(as.integer(map_df[[c_pos]][hits[ok]]))
        bad_pos <- which(!is.finite(pos_out))
        if (length(bad_pos) > 0) pos_out[bad_pos] <- bad_pos
        return(data.frame(SNP = clean_snps, Chromosome = chr_out, Position = pos_out, stringsAsFactors = FALSE))
      }
    }
  }

  # Fallback coordinate parser supporting chr:pos, chr_pos, chr-pos, CHR1_POS
  if (is_plink_raw) {
    clean_snps <- sub('_[ACGTNacgtn*0-9]+$', '', snp_cols)
  }
  chr_guess <- rep(1L, length(clean_snps))
  pos_guess <- seq_along(clean_snps)
  for (i in seq_along(clean_snps)) {
    s <- clean_snps[i]
    m <- regexec('^(?:chr)?([0-9]+|[XYMxy]+|MT)[:_-]([0-9]+)', s, ignore.case = TRUE)
    mm <- regmatches(s, m)[[1]]
    if (length(mm) == 3) {
      chr_guess[i] <- norm_chrom_int(mm[2])
      pos_guess[i] <- suppressWarnings(as.integer(mm[3]))
    }
  }
  chr_guess[!is.finite(chr_guess)] <- 1L
  bad_p <- which(!is.finite(pos_guess))
  if (length(bad_p) > 0) pos_guess[bad_p] <- bad_p
  return(data.frame(SNP = clean_snps, Chromosome = chr_guess, Position = pos_guess, stringsAsFactors = FALSE))
}

detect_blink_namespace <- function() {
  for (ns in c('BLINK', 'blink')) {
    if (requireNamespace(ns, quietly = TRUE)) {
      ex <- tryCatch(getNamespaceExports(ns), error = function(e) character(0))
      if (any(c('BLINK', 'Blink', 'blink') %in% ex)) return(ns)
    }
  }
  return(NULL)
}

pick_blink_fun <- function(ns) {
  ex <- tryCatch(getNamespaceExports(ns), error = function(e) character(0))
  for (fn in c('BLINK', 'Blink', 'blink')) {
    if (fn %in% ex && exists(fn, where = asNamespace(ns), mode = 'function')) return(fn)
  }
  return(NULL)
}

make_blink_with_farmcpu_shim <- function(blink_fun, blink_ns) {
  shim_env <- new.env(parent = asNamespace(blink_ns))
  shim_env$FarmCPU.Prior <- function(GM, P, Prior = NULL, kinship.algorithm = 'FaST-LMM') {
    n <- nrow(GM)
    if (!is.null(Prior)) {
      prior_num <- suppressWarnings(as.numeric(Prior))
      if (length(prior_num) == n) {
        prior_num[!is.finite(prior_num)] <- 1
        return(prior_num)
      }
    }
    p_num <- suppressWarnings(as.numeric(P))
    if (length(p_num) == 1 && is.finite(p_num)) return(rep(p_num, n))
    if (length(p_num) >= n) {
      p_num <- p_num[seq_len(n)]
      p_num[!is.finite(p_num)] <- 1
      return(p_num)
    }
    rep(1, n)
  }
  shim_env$FarmCPU.LM <- function(y, GDP, w = NULL, orientation = 'col') {
    if (exists('Blink.LM', where = asNamespace(blink_ns), mode = 'function')) {
      y_num <- suppressWarnings(as.numeric(y))
      GDP_mat <- as.matrix(GDP)
      suppressWarnings(storage.mode(GDP_mat) <- 'numeric')
      w_mat <- NULL
      if (!is.null(w)) {
        w_mat <- as.matrix(w)
        suppressWarnings(storage.mode(w_mat) <- 'numeric')
      }
      return(get('Blink.LM', envir = asNamespace(blink_ns))(y = y_num, GDP = GDP_mat, w = w_mat, orientation = orientation))
    }
    stop('Blink.LM is unavailable for FarmCPU.LM compatibility shim')
  }
  shim_env$GAPIT.Power <- function(...) NULL
  shim_env$GAPIT.Report <- function(...) NULL
  environment(blink_fun) <- shim_env
  blink_fun
}

# ==============================================================================
# Fast3VmrMLM direct PLINK binary path (G3)
# ==============================================================================
if (method == 'fast3vmrmlm') {
  if (is.null(geno_bed) || !nzchar(geno_bed)) {
    stop('Fast3VmrMLM requires PLINK binary prefix via --geno_bed (enable EXPORT_POSTQC_PLINK=True in notebook)')
  }
  if (!requireNamespace('Fast3VmrMLM', quietly = TRUE)) {
    stop('Fast3VmrMLM package is not installed in this R environment.')
  }
  suppressMessages({
    library(Fast3VmrMLM)
    library(openxlsx)
  })

  fam_df <- data.table::fread(paste0(geno_bed, '.fam'), header = FALSE, data.table = FALSE)
  fam_ids <- as.character(fam_df[[2]])
  n_obs <- length(fam_ids)

  # Resolve Fast3VmrMLM phenotype CSV (<Phenotype>, trait_col)
  phe_path_use <- fast3_pheno
  if (is.null(phe_path_use) || !nzchar(phe_path_use) || !file.exists(phe_path_use)) {
    ph <- data.table::fread(pheno, data.table = FALSE)
    id_col <- if ('IID' %in% names(ph)) 'IID' else names(ph)[1]
    t_col <- if (trait != '' && trait %in% names(ph)) trait else names(ph)[ncol(ph)]
    idx_m <- match(fam_ids, as.character(ph[[id_col]]))
    if (anyNA(idx_m)) stop('Phenotype file missing samples present in .fam for Fast3VmrMLM')
    phe_out <- data.frame('<Phenotype>' = fam_ids, val = suppressWarnings(as.numeric(ph[[t_col]][idx_m])), check.names = FALSE)
    names(phe_out)[2] <- t_col
    phe_path_use <- paste0(out_pref, '_fast3_phe.csv')
    data.table::fwrite(phe_out, phe_path_use)
  }

  # Resolve Fast3VmrMLM PS/PCs CSV (<pca>, pc_1..pc_k)
  ps_path_use <- fast3_pcs
  n_covs_f3 <- 0L
  if ((is.null(ps_path_use) || !nzchar(ps_path_use) || !file.exists(ps_path_use)) &&
      !is.null(covar) && nzchar(covar) && file.exists(covar)) {
    cov_mat <- align_covariates(covar, fam_ids)
    if (!is.null(cov_mat) && ncol(cov_mat) > 0) {
      ps_df <- as.data.frame(cov_mat)
      names(ps_df) <- paste0('pc_', seq_len(ncol(ps_df)))
      ps_df <- cbind('<pca>' = fam_ids, ps_df, check.names = FALSE)
      ps_path_use <- paste0(out_pref, '_fast3_ps.csv')
      data.table::fwrite(ps_df, ps_path_use)
      n_covs_f3 <- ncol(cov_mat)
    }
  } else if (!is.null(ps_path_use) && nzchar(ps_path_use) && file.exists(ps_path_use)) {
    ps_tmp <- data.table::fread(ps_path_use, data.table = FALSE)
    n_covs_f3 <- max(0L, ncol(ps_tmp) - 1L)
  } else {
    ps_path_use <- NULL
  }
  cat(sprintf('Fast3VmrMLM inputs: samples=%d, covariates=%d, bed=%s\n', n_obs, n_covs_f3, geno_bed))

  if (!is.null(svpal_arg) && nzchar(svpal_arg)) {
    svpal_use <- as.numeric(svpal_arg)
  } else if (n_obs < 1000L) {
    svpal_use <- 0.05
  } else if (n_obs < 4000L) {
    svpal_use <- 0.01
  } else if (n_obs < 20000L) {
    svpal_use <- 0.005
  } else {
    svpal_use <- 1e-5
  }

  f3_workdir <- paste0(out_pref, '_fast3_work')
  if (!dir.exists(f3_workdir)) dir.create(f3_workdir, recursive = TRUE, showWarnings = FALSE)
  cat(sprintf('Calling Fast3VmrMLM(svpal=%.4g, svrad=%.0f, svmlod=%.2f, nThreads=%d)\n',
              svpal_use, svrad_arg, svmlod_arg, threads))

  Fast3VmrMLM::Fast3VmrMLM(
    fileGen = geno_bed,
    filePhe = phe_path_use,
    filePS = ps_path_use,
    fileOut = paste0(f3_workdir, '/'),
    PopStrType = 'PC',
    population = 'nature',
    trait = 1,
    nThreads = threads,
    svpal = svpal_use,
    svrad = svrad_arg,
    svmlod = svmlod_arg,
    genoType = 'SNP',
    DrawPlot = FALSE
  )

  # Locate result workbook and optional midresult CSV
  xlsx_files <- list.files(f3_workdir, pattern = '_result\\.xlsx$', full.names = TRUE, recursive = TRUE)
  mid_files <- list.files(f3_workdir, pattern = '_midresult\\.csv$', full.names = TRUE, recursive = TRUE)
  if (length(mid_files) > 0) {
    file.copy(mid_files[1], paste0(out_pref, '_fast3vmrmlm_stage1_midresult.csv'), overwrite = TRUE)
  }

  qtn_out <- data.frame(
    SNP = character(0), chrom = character(0), pos = integer(0),
    effect = numeric(0), add = numeric(0), dom = numeric(0),
    lod = numeric(0), p = numeric(0), pve_pct = numeric(0),
    se = numeric(0), stringsAsFactors = FALSE
  )
  if (length(xlsx_files) > 0) {
    sheets <- openxlsx::getSheetNames(xlsx_files[1])
    if (length(sheets) > 0) {
      qdf <- tryCatch(openxlsx::read.xlsx(xlsx_files[1], sheet = sheets[1]), error = function(e) data.frame())
      if (is.data.frame(qdf) && nrow(qdf) > 0) {
        c_snp <- pick_col(qdf, c('Marker', 'RS#', 'SNP'))
        c_chr <- pick_col(qdf, c('Chromosome', 'chr', 'chrom'))
        c_pos <- pick_col(qdf, c('Position.(bp)', 'Position..bp.', 'Position', 'pos'))
        c_lod <- pick_col(qdf, c('LOD', 'LOD.score'))
        c_add <- pick_col(qdf, c('add', 'Add', 'effect'))
        c_dom <- pick_col(qdf, c('dom', 'Dom'))
        c_p   <- pick_col(qdf, c('P-value', 'P.value', 'pval', 'p'))
        c_pve <- pick_col(qdf, c('PVE1(%)', 'PVE1...', 'PVE2(%)', 'PVE2...', 'PVE'))
        if (!is.null(c_snp)) {
          add_v <- if (!is.null(c_add)) suppressWarnings(as.numeric(qdf[[c_add]])) else rep(NA_real_, nrow(qdf))
          dom_v <- if (!is.null(c_dom)) suppressWarnings(as.numeric(qdf[[c_dom]])) else rep(NA_real_, nrow(qdf))
          eff_v <- ifelse(is.finite(add_v) & ( !is.finite(dom_v) | abs(add_v) >= abs(dom_v) ), add_v, dom_v)
          qtn_out <- data.frame(
            SNP = as.character(qdf[[c_snp]]),
            chrom = if (!is.null(c_chr)) as.character(qdf[[c_chr]]) else NA_character_,
            pos = if (!is.null(c_pos)) suppressWarnings(as.integer(qdf[[c_pos]])) else NA_integer_,
            effect = eff_v,
            add = add_v,
            dom = dom_v,
            lod = if (!is.null(c_lod)) suppressWarnings(as.numeric(qdf[[c_lod]])) else NA_real_,
            p = if (!is.null(c_p)) suppressWarnings(as.numeric(qdf[[c_p]])) else NA_real_,
            pve_pct = if (!is.null(c_pve)) suppressWarnings(as.numeric(qdf[[c_pve]])) else NA_real_,
            se = NA_real_,
            stringsAsFactors = FALSE
          )
          qtn_out <- qtn_out[!is.na(qtn_out$SNP) & nzchar(qtn_out$SNP), , drop = FALSE]
        }
      }
    }
  }

  qtn_csv <- paste0(out_pref, '_fast3vmrmlm_qtn_results.csv')
  res_csv <- paste0(out_pref, '_fast3vmrmlm_results.csv')
  write_gwas_csv(qtn_out, qtn_csv)
  res_std <- data.frame(
    SNP = qtn_out$SNP, chrom = qtn_out$chrom, pos = qtn_out$pos,
    beta = qtn_out$effect, se = qtn_out$se, p = qtn_out$p,
    lod = qtn_out$lod, pve_pct = qtn_out$pve_pct,
    stringsAsFactors = FALSE
  )
  write_gwas_csv(res_std, res_csv)
  cat(sprintf('FAST3VMRMLM finished: %d QTNs detected -> %s\n', nrow(res_std), res_csv))
  quit(status = 0)
}

# ==============================================================================
# BLINK / FarmCPUpp / mrMLM path
# ==============================================================================
if (is.null(geno_csv) || is.null(pheno)) {
  stop('Required arguments missing: --geno_csv and --pheno')
}

ph <- tryCatch({
  data.table::fread(pheno, data.table = FALSE)
}, error = function(e) stop('Could not read phenotype file: ', e$message))
if (ncol(ph) < 2) stop('Phenotype file must contain sample ID and trait column')

sample_id_col <- if (ncol(ph) >= 3 && all(c('FID', 'IID') %in% names(ph)[1:2])) 'IID' else names(ph)[1]
trait_col <- if (trait != '') trait else names(ph)[ncol(ph)]
if (!(trait_col %in% names(ph))) stop(sprintf("Trait column '%s' not found in phenotype file %s", trait_col, pheno))
Y <- ph[[trait_col]]
PHENO_SAMPLES <- as.character(ph[[sample_id_col]])

geno_dt <- tryCatch({
  data.table::fread(geno_csv, data.table = FALSE)
}, error = function(e) stop('Could not read genotype file: ', e$message))

col_names <- names(geno_dt)
is_plink_raw <- FALSE
start_idx <- 1
if (length(col_names) >= 7 && all(c('FID', 'IID') %in% col_names[1:2])) {
  is_plink_raw <- TRUE
  start_idx <- 7
}
ids_geno <- if (is_plink_raw) as.character(geno_dt[[2]]) else as.character(geno_dt[[1]])

keep_idx <- match(PHENO_SAMPLES, ids_geno)
keep_rows <- which(!is.na(keep_idx))
if (length(keep_rows) == 0) stop('No overlapping sample IDs between phenotype and genotype')
if (length(keep_rows) < length(PHENO_SAMPLES)) {
  warning(sprintf('%d phenotype samples not found in genotype file; aligned to %d overlapping samples',
                  length(PHENO_SAMPLES) - length(keep_rows), length(keep_rows)))
}

PHENO_SAMPLES <- PHENO_SAMPLES[keep_rows]
Y <- Y[keep_rows]

geno_sub <- geno_dt[keep_idx[keep_rows], start_idx:ncol(geno_dt), drop = FALSE]
rownames(geno_sub) <- PHENO_SAMPLES
raw_snp_cols <- colnames(geno_sub)
geno_map <- parse_map_coords(raw_snp_cols, map_path = map_file, is_plink_raw = is_plink_raw)
colnames(geno_sub) <- geno_map$SNP
geno_mat <- as.matrix(geno_sub)
rm(geno_dt, geno_sub); invisible(gc())

Ynum <- suppressWarnings(as.numeric(Y))
keep_trait <- which(!is.na(Ynum))
if (length(keep_trait) == 0) stop('No non-missing trait values after alignment')
PHENO_SAMPLES <- PHENO_SAMPLES[keep_trait]
Ynum <- Ynum[keep_trait]
geno_mat <- geno_mat[keep_trait, , drop = FALSE]

suppressWarnings(storage.mode(geno_mat) <- 'numeric')
if (anyNA(geno_mat)) {
  cm_imp <- colMeans(geno_mat, na.rm = TRUE)
  na_idx <- which(is.na(geno_mat), arr.ind = TRUE)
  geno_mat[na_idx] <- cm_imp[na_idx[, 2]]
}

# Filter invariant markers after mean imputation
cm <- colMeans(geno_mat, na.rm = TRUE)
cm2 <- colMeans(geno_mat^2, na.rm = TRUE)
vars <- cm2 - cm^2
keep_snps <- which(vars > 1e-8)
if (length(keep_snps) < ncol(geno_mat)) {
  cat(sprintf('Filtering %d invariant markers for native R engine stability.\n', ncol(geno_mat) - length(keep_snps)))
  geno_mat <- geno_mat[, keep_snps, drop = FALSE]
  geno_map <- geno_map[keep_snps, , drop = FALSE]
}

# Align covariates strictly to final PHENO_SAMPLES order
cov_mat <- align_covariates(covar, PHENO_SAMPLES)

use_pkg <- FALSE
blink_ns <- NULL
if (method == 'blink') {
  blink_ns <- detect_blink_namespace()
  if (!is.null(blink_ns)) use_pkg <- TRUE
} else if (method == 'farmcpu') {
  if (requireNamespace('FarmCPUpp', quietly = TRUE) || requireNamespace('FarmCPU', quietly = TRUE)) use_pkg <- TRUE
} else if (method == 'mrmlm') {
  if (requireNamespace('mrMLM', quietly = TRUE)) {
    use_pkg <- TRUE
    suppressMessages(library(mrMLM))
  }
}

if (!use_pkg) {
  if (strict_native) {
    stop(sprintf('%s package is not available in this R environment. strict_native=TRUE prevents fallback.', toupper(method)))
  }
}

snp_ids <- geno_map$SNP
chr_vals <- as.integer(geno_map$Chromosome)
pos_vals <- as.integer(geno_map$Position)
out_file <- paste0(out_pref, '_', method, '_results.csv')

results <- data.frame(SNP = character(0), chrom = integer(0), pos = integer(0),
                      beta = numeric(0), se = numeric(0), p = numeric(0), stringsAsFactors = FALSE)

if (use_pkg) {
  cat(sprintf('%s package found — executing native method on %d samples x %d SNPs.\n',
              toupper(method), nrow(geno_mat), ncol(geno_mat)))
  tryCatch({
    if (method == 'blink') {
      Ydf <- data.frame(taxon = PHENO_SAMPLES, trait = Ynum)
      GD <- as.matrix(geno_mat)
      suppressWarnings(storage.mode(GD) <- 'numeric')
      GM <- data.frame(SNP = snp_ids, Chromosome = chr_vals, Position = pos_vals, stringsAsFactors = FALSE)
      CV_use <- if (!is.null(cov_mat) && ncol(cov_mat) > 0) cov_mat else matrix(numeric(0), nrow = nrow(Ydf), ncol = 0)

      if (requireNamespace('FarmCPU', quietly = TRUE)) suppressMessages(library(FarmCPU))
      blink_fun_name <- pick_blink_fun(blink_ns)
      blink_fun <- get(blink_fun_name, envir = asNamespace(blink_ns))
      need_farmcpu_shim <- FALSE
      if (identical(blink_ns, 'BLINK')) {
        if (!requireNamespace('FarmCPU', quietly = TRUE)) {
          need_farmcpu_shim <- TRUE
        } else {
          fc_ns <- asNamespace('FarmCPU')
          need_farmcpu_shim <- !(exists('FarmCPU.Prior', envir = fc_ns, mode = 'function') &&
                                 exists('FarmCPU.LM', envir = fc_ns, mode = 'function'))
        }
      }
      if (need_farmcpu_shim) {
        cat('BLINK compatibility mode: FarmCPU API missing; using runtime shim for FarmCPU.Prior/FarmCPU.LM.\n')
        blink_fun <- make_blink_with_farmcpu_shim(blink_fun, blink_ns)
      }
      orig_wd <- getwd()
      blink_wd <- tempfile('blink_wd_')
      dir.create(blink_wd, recursive = TRUE, showWarnings = FALSE)
      setwd(blink_wd)
      native_out <- tryCatch(
        blink_fun(Y = Ydf, GD = GD, GM = GM, CV = CV_use, ncpus = threads, file.output = FALSE, maxLoop = 10),
        finally = { setwd(orig_wd); unlink(blink_wd, recursive = TRUE, force = TRUE) }
      )

      gw <- if (is.list(native_out) && 'GWAS' %in% names(native_out)) as.data.frame(native_out$GWAS, stringsAsFactors = FALSE) else as.data.frame(native_out, stringsAsFactors = FALSE)
      if (is.null(gw) || nrow(gw) == 0) stop('BLINK returned no GWAS table')

      c_snp <- pick_col(gw, c('SNP', 'rs#', 'RS#'))
      c_p <- pick_col(gw, c('P.value', 'p.value', 'p', 'P'))
      c_beta <- pick_col(gw, c('effect', 'beta', 'estimate'))
      c_se <- pick_col(gw, c('se', 'stderr', 'std.error'))
      c_chr <- pick_col(gw, c('Chromosome', 'chr', 'chrom'))
      c_pos <- pick_col(gw, c('Position', 'pos', 'bp'))
      if (is.null(c_snp) || is.null(c_p)) stop('BLINK GWAS table missing SNP or P-value columns')

      results <- data.frame(
        SNP = as.character(gw[[c_snp]]),
        chrom = if (!is.null(c_chr)) as.integer(gw[[c_chr]]) else chr_vals[match(as.character(gw[[c_snp]]), snp_ids)],
        pos = if (!is.null(c_pos)) as.integer(gw[[c_pos]]) else pos_vals[match(as.character(gw[[c_snp]]), snp_ids)],
        beta = if (!is.null(c_beta)) suppressWarnings(as.numeric(gw[[c_beta]])) else NA_real_,
        se = if (!is.null(c_se)) suppressWarnings(as.numeric(gw[[c_se]])) else NA_real_,
        p = suppressWarnings(as.numeric(gw[[c_p]])),
        stringsAsFactors = FALSE
      )
    }

    if (method == 'farmcpu') {
      if (!requireNamespace('FarmCPUpp', quietly = TRUE)) {
        stop('FarmCPUpp package is required for robust native FARMCPU execution in this environment')
      }
      suppressMessages({ library(bigmemory); library(FarmCPUpp) })
      Ypp <- data.frame(taxon = PHENO_SAMPLES, trait = Ynum)
      GMpp <- data.frame(marker = snp_ids, chromosome = chr_vals, position = pos_vals, stringsAsFactors = FALSE)
      bf <- paste0('farmcpupp_', Sys.getpid(), '.bin')
      df <- paste0('farmcpupp_', Sys.getpid(), '.desc')
      GD_big <- bigmemory::as.big.matrix(geno_mat, backingfile = bf, descriptorfile = df, backingpath = tempdir())
      CV_use <- if (!is.null(cov_mat) && ncol(cov_mat) > 0) cov_mat else NULL

      native_out <- FarmCPUpp::farmcpu(
        Y = Ypp, GD = GD_big, GM = GMpp,
        CV = CV_use,
        ncores.glm = threads, ncores.reml = threads,
        iteration.output = FALSE
      )
      trait_key <- names(native_out)[1]
      gw <- native_out[[trait_key]]$GWAS
      if (is.null(gw) || nrow(gw) == 0) stop('FarmCPUpp returned no GWAS table')

      c_snp <- pick_col(gw, c('marker', 'SNP', 'rs#', 'RS#'))
      c_p <- pick_col(gw, c('p.value', 'P.value', 'p', 'P'))
      c_beta <- pick_col(gw, c('estimate', 'effect', 'beta'))
      c_se <- pick_col(gw, c('stderr', 'se', 'std.error'))
      c_chr <- pick_col(gw, c('chromosome', 'Chromosome', 'chr'))
      c_pos <- pick_col(gw, c('position', 'Position', 'pos'))
      if (is.null(c_snp) || is.null(c_p)) stop('FarmCPUpp GWAS table missing marker or P-value columns')

      results <- data.frame(
        SNP = as.character(gw[[c_snp]]),
        chrom = if (!is.null(c_chr)) as.integer(gw[[c_chr]]) else chr_vals[match(as.character(gw[[c_snp]]), snp_ids)],
        pos = if (!is.null(c_pos)) as.integer(gw[[c_pos]]) else pos_vals[match(as.character(gw[[c_snp]]), snp_ids)],
        beta = if (!is.null(c_beta)) suppressWarnings(as.numeric(gw[[c_beta]])) else NA_real_,
        se = if (!is.null(c_se)) suppressWarnings(as.numeric(gw[[c_se]])) else NA_real_,
        p = suppressWarnings(as.numeric(gw[[c_p]])),
        stringsAsFactors = FALSE
      )
    }

    if (method == 'mrmlm') {
      gen_mr <- cbind(chr_vals, pos_vals, t(geno_mat))
      phe_mr <- matrix(Ynum, ncol = 1)
      ps_use <- if (!is.null(cov_mat) && ncol(cov_mat) > 0) cov_mat else NULL

      keep_n <- min(8, nrow(geno_mat))
      chr_str <- format(chr_vals, trim = TRUE, scientific = FALSE)
      pos_str <- format(pos_vals, trim = TRUE, scientific = FALSE)
      hdr <- c('rs#', 'chrom', 'pos', 'genotype for code 1', PHENO_SAMPLES[1:keep_n])
      body <- cbind(snp_ids, chr_str, pos_str, rep('1', length(snp_ids)), t(geno_mat[1:keep_n, , drop = FALSE]))
      genRaw_light <- rbind(hdr, body)

      native_out <- mrMLM::FASTmrMLM(
        gen = gen_mr,
        phe = phe_mr,
        outATCG = NULL,
        genRaw = genRaw_light,
        kk = NULL,
        psmatrix = ps_use,
        svpal = 0.01,
        svrad = 20,
        svmlod = 3,
        Genformat = 1,
        CLO = 1
      )

      if (is.list(native_out) && !is.null(native_out$result1)) {
        r1 <- as.data.frame(native_out$result1, stringsAsFactors = FALSE)
        write.csv(r1, file = paste0(out_pref, '_mrmlm_stage1_scan.csv'), row.names = FALSE)
      }

      # Stage C5: Parse final multi-locus QTN table from result2 (NOT stage-1 result1)
      qtn_out <- data.frame(
        SNP = character(0), chrom = integer(0), pos = integer(0),
        beta = numeric(0), se = numeric(0), p = numeric(0),
        lod = numeric(0), pve_pct = numeric(0), stringsAsFactors = FALSE
      )
      if (is.list(native_out) && !is.null(native_out$result2)) {
        r2 <- as.data.frame(native_out$result2, stringsAsFactors = FALSE)
        if (nrow(r2) > 0) {
          c_snp <- pick_col(r2, c('RS#', 'rs#', 'SNP'))
          c_chr <- pick_col(r2, c('Chromosome', 'chrom', 'chr'))
          c_pos <- pick_col(r2, c('Marker position (bp)', 'Marker.position..bp.', 'pos', 'Position'))
          c_eff <- pick_col(r2, c('QTN effect', 'QTN.effect', 'effect', 'beta'))
          c_lod <- pick_col(r2, c('LOD score', 'LOD.score', 'LOD'))
          c_logp <- pick_col(r2, c("'-log10(P)'", "-log10(P)", "X..log10.P.."))
          c_pve <- pick_col(r2, c('r2 (%)', 'r2....', 'PVE'))
          if (is.null(c_snp)) stop('mrMLM result2 present but missing SNP identifier column')
          lod_v <- if (!is.null(c_lod)) suppressWarnings(as.numeric(r2[[c_lod]])) else NA_real_
          if (!is.null(c_logp)) {
            logp_v <- suppressWarnings(as.numeric(r2[[c_logp]]))
            p_v <- 10^(-logp_v)
          } else {
            p_v <- pchisq(lod_v * 4.605, 1, lower.tail = FALSE)
          }
          qtn_out <- data.frame(
            SNP = as.character(r2[[c_snp]]),
            chrom = if (!is.null(c_chr)) suppressWarnings(as.integer(r2[[c_chr]])) else chr_vals[match(as.character(r2[[c_snp]]), snp_ids)],
            pos = if (!is.null(c_pos)) suppressWarnings(as.integer(r2[[c_pos]])) else pos_vals[match(as.character(r2[[c_snp]]), snp_ids)],
            beta = if (!is.null(c_eff)) suppressWarnings(as.numeric(r2[[c_eff]])) else NA_real_,
            se = NA_real_,
            p = p_v,
            lod = lod_v,
            pve_pct = if (!is.null(c_pve)) suppressWarnings(as.numeric(r2[[c_pve]])) else NA_real_,
            stringsAsFactors = FALSE
          )
        }
      }
      write_gwas_csv(qtn_out, paste0(out_pref, '_mrmlm_qtn_results.csv'))
      results <- qtn_out
    }

    if (method != 'mrmlm') {
      if (is.null(results) || nrow(results) == 0) stop(sprintf('%s native execution produced no rows', toupper(method)))
      results <- results[is.finite(results$p) & !is.na(results$SNP), , drop = FALSE]
      if (nrow(results) == 0) stop(sprintf('%s native execution produced no finite p-values', toupper(method)))
    }
    write_gwas_csv(results, out_file)
    cat(sprintf('%s finished (%d rows); results saved to %s\n', toupper(method), nrow(results), out_file))
  }, error = function(e) {
    stop(sprintf('%s native execution failed: %s', toupper(method), e$message))
  })
}

cat('run_blink.R completed.\n')
