options(repos = c(CRAN = "https://cloud.r-project.org"))

install_if_missing <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
  }
}

is_available <- function(pkgs) {
  any(vapply(pkgs, requireNamespace, logical(1), quietly = TRUE))
}

has_blink_api <- function() {
  for (ns in c("BLINK", "blink")) {
    if (requireNamespace(ns, quietly = TRUE)) {
      ex <- tryCatch(getNamespaceExports(ns), error = function(e) character(0))
      if (any(c("BLINK", "Blink", "blink") %in% ex)) {
        return(TRUE)
      }
    }
  }
  FALSE
}

install_github_if_missing <- function(repo, aliases, commit = NULL, force_reinstall = FALSE, patch_fn = NULL) {
  if (!force_reinstall && is_available(aliases)) {
    return(invisible(TRUE))
  }
  if (!requireNamespace("remotes", quietly = TRUE)) {
    install.packages("remotes", dependencies = TRUE)
  }
  # Clone over https://github.com rather than api.github.com tarball redirects
  # (codeload.github.com can fail TLS handshakes in some restricted environments).
  tmp_dir <- tempfile(pattern = paste0(basename(repo), "_"))
  repo_url <- sprintf("https://github.com/%s.git", repo)
  status <- system2("git", c("clone", "--quiet", repo_url, tmp_dir))
  if (identical(status, 0L) && dir.exists(tmp_dir)) {
    on.exit(unlink(tmp_dir, recursive = TRUE, force = TRUE), add = TRUE)
    if (!is.null(commit) && nzchar(commit)) {
      system2("git", c("-C", tmp_dir, "checkout", "--quiet", commit))
    }
    if (!is.null(patch_fn)) {
      patch_fn(tmp_dir)
    }
    try(remotes::install_local(tmp_dir, force = force_reinstall, upgrade = "never", dependencies = TRUE), silent = FALSE)
  } else {
    try(remotes::install_github(repo, force = force_reinstall, upgrade = "never", dependencies = TRUE), silent = TRUE)
  }
  is_available(aliases)
}

patch_farmcpupp_quicklm <- function(pkg_dir) {
  qfile <- file.path(pkg_dir, "src", "QuickLM.cpp")
  if (!file.exists(qfile)) {
    stop("Expected src/QuickLM.cpp not found in cloned FarmCPUpp repository")
  }
  lines <- readLines(qfile, warn = FALSE)
  target_pat <- "iXX\\.topRightCorner\\(NiB22B21\\.cols\\(\\), 1\\) = NiB22B21\\.row\\(0\\);"
  idx <- grep(target_pat, lines)
  if (length(idx) != 1L) {
    stop(sprintf("Unexpected QuickLM.cpp topRightCorner match count: %d", length(idx)))
  }
  lines[idx] <- sub(
    target_pat,
    "iXX.topRightCorner(NiB22B21.cols(), 1) = NiB22B21.row(0).transpose();",
    lines[idx]
  )
  writeLines(lines, qfile)
  cat("Applied FarmCPUpp QuickLM Eigen topRightCorner transpose patch.\n")
}

has_farmcpu_api <- function() {
  if (!requireNamespace("FarmCPU", quietly = TRUE)) {
    return(FALSE)
  }
  ns <- asNamespace("FarmCPU")
  exists("FarmCPU.Prior", envir = ns, mode = "function") &&
    exists("FarmCPU.LM", envir = ns, mode = "function")
}

must_have <- c(
  "data.table",
  "optparse",
  "bigmemory",
  "biganalytics",
  "MASS",
  "Rcpp",
  "RcppEigen",
  "RcppParallel",
  "BH",
  "doParallel",
  "foreach",
  "remotes",
  "mrMLM"
)
for (pkg in must_have) {
  install_if_missing(pkg)
}

# BLINK requires callable BLINK/Blink API, not just CRAN's unrelated 'blink' record-linkage package.
if (!has_blink_api()) {
  install_github_if_missing(
    "YaoZhou89/BLINK",
    c("BLINK"),
    commit = "f89a75a9a2a1f3f866cbe5a50ea62dbed37b179e"
  )
}

# FarmCPU implementation uses FarmCPUpp (C++/RcppParallel), patched for RcppEigen >= 0.5 shape safety.
install_github_if_missing(
  "amkusmec/FarmCPUpp",
  c("FarmCPUpp"),
  commit = "3fcbe801ce70a5bd172a622ce480640516fda7ea",
  force_reinstall = TRUE,
  patch_fn = patch_farmcpupp_quicklm
)

required_checks <- c("data.table", "optparse", "bigmemory", "mrMLM")
missing_required <- required_checks[!vapply(required_checks, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_required) > 0) {
  stop(sprintf("Missing required R packages after installation: %s", paste(missing_required, collapse = ", ")))
}

if (!has_blink_api()) {
  ex_BLINK <- if (requireNamespace("BLINK", quietly = TRUE)) paste(getNamespaceExports("BLINK"), collapse = ", ") else "not installed"
  ex_blink <- if (requireNamespace("blink", quietly = TRUE)) paste(getNamespaceExports("blink"), collapse = ", ") else "not installed"
  stop(sprintf("BLINK API unavailable after CRAN/GitHub attempts. BLINK exports: [%s]; blink exports: [%s]", ex_BLINK, ex_blink))
}

if (!requireNamespace("FarmCPUpp", quietly = TRUE) && !requireNamespace("FarmCPU", quietly = TRUE)) {
  stop("Neither FarmCPUpp nor FarmCPU is available after CRAN/GitHub installation attempts; full-model workflow cannot proceed.")
}

if (requireNamespace("FarmCPUpp", quietly = TRUE)) {
  set.seed(1L)
  Gs <- matrix(as.numeric(sample(0:2, 50L, replace = TRUE)), nrow = 10L, ncol = 5L)
  ys <- rnorm(10L)
  CVs <- matrix(rnorm(20L), nrow = 10L, ncol = 2L)
  GDs <- bigmemory::as.big.matrix(Gs)
  qs <- FarmCPUpp::QuickLM(ys, cbind(1, CVs), GDs@address, 0:9, 2L, 0L)
  max_err <- max(vapply(seq_len(5L), function(j) {
    abs(coef(summary(stats::lm(ys ~ CVs + Gs[, j])))[4L, 1L] - qs$coefficients[j])
  }, numeric(1)))
  if (!is.finite(max_err) || max_err > 1e-10) {
    stop(sprintf("FarmCPUpp QuickLM self-check failed against stats::lm (max_err=%g)", max_err))
  }
  cat(sprintf("FarmCPUpp QuickLM multi-covariate self-check passed (max|dbeta|=%.3e).\n", max_err))
}

if (!has_farmcpu_api()) {
  message("WARNING: FarmCPU.Prior/FarmCPU.LM not available; BLINK will use runtime compatibility shim.")
}

cat("R package installation complete.\n")
