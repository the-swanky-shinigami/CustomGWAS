"""Canonical statistical kernels, PCA selection helpers, and post-QC exporters for CustomGWAS.

Both GWAS_Pipeline_v3.ipynb and standalone submission benchmark scripts import from
this single module so that benchmarked code is guaranteed to match the shipped pipeline.
"""

from __future__ import annotations

import gc
import json
import os
from typing import Callable, Dict, Optional, Tuple

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from scipy.optimize import minimize_scalar
from sklearn.decomposition import PCA


def _log(log_fn: Optional[Callable[[str, str], None]], message: str, level: str = "INFO") -> None:
    if log_fn is not None:
        log_fn(message, level)
    else:
        print(f"[{level}] {message}")


def _orthonormal_nuisance_basis(
    n_samples: int,
    pcs: Optional[np.ndarray] = None,
    covariates: Optional[np.ndarray] = None,
    tol: float = 1e-10,
) -> Tuple[np.ndarray, int]:
    """Return an orthonormal basis Q for [1, PCs, covariates] and its numerical rank."""
    parts = [np.ones((n_samples, 1), dtype=np.float64)]
    for arr in (pcs, covariates):
        if arr is not None:
            mat = np.asarray(arr, dtype=np.float64)
            if mat.ndim == 1:
                mat = mat.reshape(-1, 1)
            if mat.shape[1] > 0:
                parts.append(mat)
    Z = np.column_stack(parts)
    if Z.shape[1] == 1:
        Q = Z / np.sqrt(float(n_samples))
        return Q, 1
    u, s, _ = np.linalg.svd(Z, full_matrices=False)
    cutoff = tol * max(Z.shape) * (s[0] if s.size else 1.0)
    keep = s > cutoff
    Q = u[:, keep]
    return Q, int(Q.shape[1])


def _fwl_ols_scan(
    G_qc: np.ndarray,
    y: np.ndarray,
    pcs: Optional[np.ndarray] = None,
    covariates: Optional[np.ndarray] = None,
    chunk_size: int = 25000,
    log_fn: Optional[Callable[[str, str], None]] = None,
    label: str = "GLM",
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Vectorized Frisch-Waugh-Lovell OLS GWAS scan in float64 chunks.

    Residualizes y and each SNP chunk against nuisance covariates [1, PCs, covariates]
    using a rank-revealing orthonormal basis Q, yielding exact OLS estimates and p-values
    without duplicating full genotype arrays in RAM.
    """
    n_samples, n_snps = G_qc.shape
    y_vec = np.asarray(y, dtype=np.float64).ravel()
    p_vals = np.full(n_snps, np.nan, dtype=np.float64)
    betas = np.full(n_snps, np.nan, dtype=np.float64)
    se_vals = np.full(n_snps, np.nan, dtype=np.float64)

    Q, p_nuisance = _orthonormal_nuisance_basis(n_samples, pcs=pcs, covariates=covariates)
    df_resid = n_samples - p_nuisance - 1
    if df_resid <= 0:
        _log(log_fn, f"{label}: insufficient residual df ({df_resid}) for regression", "WARNING")
        return p_vals, betas, se_vals

    y_perp = y_vec - Q @ (Q.T @ y_vec)
    y_ss = float(np.dot(y_perp, y_perp))
    if not np.isfinite(y_ss) or y_ss <= 0.0:
        _log(log_fn, f"{label}: residual phenotype variance is zero after covariate projection", "WARNING")
        return p_vals, betas, se_vals

    step = max(1000, int(chunk_size))
    for start in range(0, n_snps, step):
        end = min(start + step, n_snps)
        G_chunk = np.asarray(G_qc[:, start:end], dtype=np.float64)
        G_perp = G_chunk - Q @ (Q.T @ G_chunk)

        chunk_ss_raw = np.einsum("ij,ij->j", G_chunk, G_chunk)
        g_ss = np.einsum("ij,ij->j", G_perp, G_perp)
        cov = y_perp @ G_perp

        valid = np.isfinite(g_ss) & (g_ss > 1e-12 * np.maximum(1.0, chunk_ss_raw))
        if np.any(valid):
            b_v = cov[valid] / g_ss[valid]
            rss_v = np.maximum(0.0, y_ss - (cov[valid] ** 2) / g_ss[valid])
            mse_v = rss_v / float(df_resid)
            se_v = np.sqrt(mse_v / g_ss[valid])
            pos_se = np.isfinite(se_v) & (se_v > 0.0) & np.isfinite(b_v)
            if np.any(pos_se):
                idx_valid = np.where(valid)[0][pos_se]
                t_v = b_v[pos_se] / se_v[pos_se]
                pv_v = 2.0 * stats.t.sf(np.abs(t_v), df=df_resid)
                sl = start + idx_valid
                p_vals[sl] = pv_v
                betas[sl] = b_v[pos_se]
                se_vals[sl] = se_v[pos_se]

        if end < n_snps and (end % 200_000 < step or end == n_snps):
            _log(log_fn, f"  [{label}] {end}/{n_snps} SNPs", "INFO")

    return p_vals, betas, se_vals


def _logit_scan(
    G_qc: np.ndarray,
    y: np.ndarray,
    pcs: Optional[np.ndarray] = None,
    covariates: Optional[np.ndarray] = None,
    log_fn: Optional[Callable[[str, str], None]] = None,
    label: str = "Logit",
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Per-SNP logistic regression scan for binary traits."""
    n_samples, n_snps = G_qc.shape
    y_vec = np.asarray(y, dtype=np.float64).ravel()
    p_vals = np.full(n_snps, np.nan, dtype=np.float64)
    betas = np.full(n_snps, np.nan, dtype=np.float64)
    se_vals = np.full(n_snps, np.nan, dtype=np.float64)

    base_parts = [np.ones((n_samples, 1), dtype=np.float64)]
    for arr in (pcs, covariates):
        if arr is not None:
            mat = np.asarray(arr, dtype=np.float64)
            if mat.ndim == 1:
                mat = mat.reshape(-1, 1)
            if mat.shape[1] > 0:
                base_parts.append(mat)
    X_base = np.column_stack(base_parts)

    for i in range(n_snps):
        X = np.column_stack([X_base, G_qc[:, i].astype(np.float64)])
        try:
            m = sm.Logit(y_vec, X).fit(disp=0)
            p_vals[i] = m.pvalues[-1]
            betas[i] = m.params[-1]
            se_vals[i] = m.bse[-1]
        except Exception:
            pass
        if i > 0 and i % 20_000 == 0:
            _log(log_fn, f"  [{label}] {i}/{n_snps} SNPs", "INFO")
    return p_vals, betas, se_vals


def run_gwas_naive(
    G_qc: np.ndarray,
    y: np.ndarray,
    covariates: Optional[np.ndarray] = None,
    trait_type: str = "continuous",
    chunk_size: int = 25000,
    log_fn: Optional[Callable[[str, str], None]] = None,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Naive GLM (intercept [+ external covariates] + SNP)."""
    _log(log_fn, f"Running Naive GLM ({trait_type})...", "INFO")
    if str(trait_type).lower() == "binary":
        out = _logit_scan(G_qc, y, pcs=None, covariates=covariates, log_fn=log_fn, label="Naive Logit")
    else:
        out = _fwl_ols_scan(G_qc, y, pcs=None, covariates=covariates, chunk_size=chunk_size, log_fn=log_fn, label="Naive GLM")
    _log(log_fn, "Naive GLM done.", "INFO")
    return out


def run_gwas_pca(
    G_qc: np.ndarray,
    y: np.ndarray,
    PCs: Optional[np.ndarray],
    covariates: Optional[np.ndarray] = None,
    trait_type: str = "continuous",
    chunk_size: int = 25000,
    log_fn: Optional[Callable[[str, str], None]] = None,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """PCA-corrected GLM (intercept + PCs [+ external covariates] + SNP)."""
    _log(log_fn, f"Running PCA-corrected GLM ({trait_type})...", "INFO")
    if str(trait_type).lower() == "binary":
        out = _logit_scan(G_qc, y, pcs=PCs, covariates=covariates, log_fn=log_fn, label="PCA Logit")
    else:
        out = _fwl_ols_scan(G_qc, y, pcs=PCs, covariates=covariates, chunk_size=chunk_size, log_fn=log_fn, label="PCA-GLM")
    _log(log_fn, "PCA GLM done.", "INFO")
    return out


def build_grm(G_mat: np.ndarray, float_dtype=np.float64) -> np.ndarray:
    """Compute VanRaden allele-frequency-scaled genomic relationship matrix K = WW^T / m + 1e-6*I."""
    G_k = np.asarray(G_mat, dtype=float_dtype)
    n_samp, m_snps = G_k.shape
    if m_snps == 0:
        raise ValueError("Cannot build GRM from 0 SNPs.")
    p_freq = G_k.mean(axis=0) / 2.0
    denom = np.sqrt(2.0 * p_freq * (1.0 - p_freq))
    denom[denom == 0] = 1.0
    Wb = (G_k - 2.0 * p_freq) / denom
    K = (Wb @ Wb.T) / float(m_snps)
    K = K + np.eye(n_samp, dtype=float_dtype) * float_dtype(1e-6)
    return K


compute_vanraden_grm = build_grm


def _reml_nll(delta: float, y: np.ndarray, X: np.ndarray, S: np.ndarray) -> float:
    n, p = len(y), X.shape[1]
    Sd = S + delta
    logdet = float(np.sum(np.log(Sd)))
    inv_sqrt = 1.0 / np.sqrt(Sd)
    ys = y * inv_sqrt
    Xs = X * inv_sqrt[:, None]
    try:
        beta = np.linalg.lstsq(Xs, ys, rcond=None)[0]
        rss = float(np.sum((ys - Xs @ beta) ** 2))
        if rss <= 0.0 or not np.isfinite(rss):
            return np.inf
        return 0.5 * (logdet + (n - p) * np.log(rss))
    except Exception:
        return np.inf


def run_gwas_lmm(
    G_qc: np.ndarray,
    y: np.ndarray,
    PCs: Optional[np.ndarray],
    snp_metadata: pd.DataFrame,
    loco: bool = False,
    covariates: Optional[np.ndarray] = None,
    float_dtype=np.float64,
    K_precomputed: Optional[np.ndarray] = None,
    log_fn: Optional[Callable[[str, str], None]] = None,
    diagnostics_out: Optional[Dict] = None,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Single-delta P3D/EMMAX-style Linear Mixed Model or Leave-One-Chromosome-Out (LOCO-LMM).

    Variance component ratio delta = sigma_e^2 / sigma_g^2 is estimated once from the null model
    (genome-wide for LMM; per excluded chromosome for LOCO-LMM) via bounded 1-D REML optimization.
    """
    tag = "LOCO-LMM" if loco else "LMM (EMMAX/P3D)"
    _log(log_fn, f"Running {tag}...", "INFO")
    n_samp, n_snps = G_qc.shape
    y_vec = np.asarray(y, dtype=float_dtype).ravel()

    p_out = np.full(n_snps, np.nan, dtype=np.float64)
    b_out = np.full(n_snps, np.nan, dtype=np.float64)
    se_out = np.full(n_snps, np.nan, dtype=np.float64)

    cov_parts = [np.ones((n_samp, 1), dtype=float_dtype)]
    for arr in (PCs, covariates):
        if arr is not None:
            mat = np.asarray(arr, dtype=float_dtype)
            if mat.ndim == 1:
                mat = mat.reshape(-1, 1)
            if mat.shape[1] > 0:
                cov_parts.append(mat)
    X_cov = np.column_stack(cov_parts).astype(float_dtype)

    chrom_vals = snp_metadata["chrom"].astype(str).values
    chrom_list = list(dict.fromkeys(chrom_vals)) if loco else [None]

    delta_records = {}
    for chrom in chrom_list:
        if loco:
            k_mask = chrom_vals != chrom
            test_idx = np.where(chrom_vals == chrom)[0]
            G_k = G_qc[:, k_mask]
            kin_snps = int(k_mask.sum())
            if kin_snps == 0:
                _log(log_fn, f"  [{tag}] chr {chrom}: 0 non-chromosome SNPs for LOCO kinship — skipping", "WARNING")
                continue
            K = build_grm(G_k, float_dtype=float_dtype)
            del G_k
        else:
            test_idx = np.arange(n_snps)
            kin_snps = n_snps
            K = K_precomputed.astype(float_dtype, copy=False) if K_precomputed is not None else build_grm(G_qc, float_dtype=float_dtype)

        S, U = np.linalg.eigh(K)
        S = np.maximum(S, 1e-6)
        y_r = (U.T @ y_vec).astype(float_dtype)
        X_r = (U.T @ X_cov).astype(float_dtype)

        res = minimize_scalar(_reml_nll, args=(y_r, X_r, S), bounds=(1e-6, 1e6), method="bounded")
        delta = float(res.x)
        w = 1.0 / (S + delta)
        sqrt_w = np.sqrt(w).astype(float_dtype)

        chrom_key = str(chrom) if chrom is not None else "all"
        delta_records[chrom_key] = {
            "delta": delta,
            "kinship_snps": kin_snps,
            "tested_snps": int(len(test_idx)),
            "nll": float(res.fun),
        }
        _log(
            log_fn,
            f"  [{tag}] chrom={chrom_key}: kinship_snps={kin_snps}, tested_snps={len(test_idx)}, delta={delta:.6g}",
            "INFO",
        )

        # Weighted null subspace preserves exact GLS normal equations (Xf^T W Xf) without n x n diag(w) matmul.
        Xw = X_r * sqrt_w[:, None]
        yw = y_r * sqrt_w
        XWX_base = Xw.T @ Xw
        XWy_base = Xw.T @ yw
        yWy = float(np.dot(yw, yw))

        prog = max(5000, len(test_idx) // 10)
        p_null = X_r.shape[1]
        df_r = n_samp - (p_null + 1)
        if df_r <= 0:
            _log(log_fn, f"  [{tag}] chrom={chrom_key}: non-positive df ({df_r})", "WARNING")
            continue

        # Block transform of tested SNPs into weighted rotated coordinates for speed while solving exact per-SNP GLS.
        block_size = 20_000
        for bstart in range(0, len(test_idx), block_size):
            bend = min(bstart + block_size, len(test_idx))
            idx_blk = test_idx[bstart:bend]
            G_blk_r = U.T @ np.asarray(G_qc[:, idx_blk], dtype=float_dtype)
            G_blk_w = G_blk_r * sqrt_w[:, None]

            XWg = Xw.T @ G_blk_w
            gWg = np.einsum("ij,ij->j", G_blk_w, G_blk_w)
            gWy = yw @ G_blk_w

            for k_local, snp_idx in enumerate(idx_blk):
                XWX = np.empty((p_null + 1, p_null + 1), dtype=np.float64)
                XWX[:p_null, :p_null] = XWX_base
                XWX[:p_null, p_null] = XWg[:, k_local]
                XWX[p_null, :p_null] = XWg[:, k_local]
                XWX[p_null, p_null] = gWg[k_local]

                XWy = np.empty(p_null + 1, dtype=np.float64)
                XWy[:p_null] = XWy_base
                XWy[p_null] = gWy[k_local]

                try:
                    beta = np.linalg.solve(XWX, XWy)
                    rss = float(yWy - np.dot(beta, XWy))
                    if rss <= 0.0 or not np.isfinite(rss):
                        continue
                    s2 = rss / float(df_r)
                    inv_XWX = np.linalg.inv(XWX)
                    var_last = float(s2 * inv_XWX[-1, -1])
                    if var_last <= 0.0 or not np.isfinite(var_last):
                        continue
                    se = float(np.sqrt(var_last))
                    t_val = float(beta[-1]) / se
                    pv = float(2.0 * stats.t.sf(np.abs(t_val), df=df_r))
                    if np.isfinite(pv) and 0.0 <= pv <= 1.0:
                        p_out[snp_idx] = pv
                        b_out[snp_idx] = float(beta[-1])
                        se_out[snp_idx] = se
                except Exception:
                    pass

            if bend < len(test_idx) and (bend // prog != bstart // prog):
                _log(log_fn, f"    {bend}/{len(test_idx)} tested", "INFO")

        if K is not K_precomputed:
            del K
        del S, U, y_r, X_r
        gc.collect()

    if diagnostics_out is not None:
        diagnostics_out["deltas"] = delta_records

    valid = int(np.isfinite(p_out).sum())
    _log(log_fn, f"{tag} done: {valid}/{n_snps} tested successfully", "INFO")
    return p_out, b_out, se_out


def run_gwas_mlm_stepwise(
    G_qc: np.ndarray,
    y: np.ndarray,
    PCs: Optional[np.ndarray],
    snp_metadata: pd.DataFrame,
    covariates: Optional[np.ndarray] = None,
    trait_type: str = "continuous",
    p_threshold_inclusion: float = 1e-5,
    chunk_size: int = 25000,
    log_fn: Optional[Callable[[str, str], None]] = None,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Stepwise multi-locus model conditioned on LD-filtered cofactors."""
    _log(log_fn, "Running Stepwise MLM...", "INFO")
    p_init, b_init, se_init = run_gwas_pca(
        G_qc, y, PCs, covariates=covariates, trait_type=trait_type, chunk_size=chunk_size, log_fn=log_fn
    )
    sig = np.where(np.isfinite(p_init) & (p_init < p_threshold_inclusion))[0]
    if len(sig) == 0:
        _log(log_fn, "  No cofactors found -- returning PCA scan results.", "INFO")
        return p_init, b_init, se_init

    _log(log_fn, f"  {len(sig)} potential cofactors found.", "INFO")
    sorted_idx = sig[np.argsort(p_init[sig])]
    cofactors = []
    cof_cols = []
    for idx in sorted_idx:
        if len(cofactors) >= 10:
            break
        v = G_qc[:, idx]
        skip = False
        for ci in cofactors:
            r = np.corrcoef(v, G_qc[:, ci])[0, 1]
            if np.isfinite(r) and r ** 2 > 0.5:
                skip = True
                break
        if not skip:
            cofactors.append(idx)
            cof_cols.append(v)

    if not cofactors:
        return p_init, b_init, se_init

    _log(log_fn, f"  Selected {len(cofactors)} cofactors for final scan.", "INFO")
    nuisance_parts = []
    for arr in (PCs, covariates):
        if arr is not None:
            mat = np.asarray(arr, dtype=np.float64)
            if mat.ndim == 1:
                mat = mat.reshape(-1, 1)
            if mat.shape[1] > 0:
                nuisance_parts.append(mat)
    nuisance_parts.append(np.column_stack(cof_cols))
    comb_cov = np.column_stack(nuisance_parts)

    if str(trait_type).lower() == "binary":
        p_out, b_out, se_out = _logit_scan(G_qc, y, pcs=None, covariates=comb_cov, log_fn=log_fn, label="Stepwise Logit")
    else:
        p_out, b_out, se_out = _fwl_ols_scan(
            G_qc, y, pcs=None, covariates=comb_cov, chunk_size=chunk_size, log_fn=log_fn, label="Stepwise MLM"
        )

    for ci in cofactors:
        if not np.isfinite(p_out[ci]):
            p_out[ci] = p_init[ci]
            b_out[ci] = b_init[ci]
            se_out[ci] = se_init[ci]
    _log(log_fn, "Stepwise MLM done.", "INFO")
    return p_out, b_out, se_out


def select_pcs_horn_parallel(
    G_standardized: np.ndarray,
    max_pcs: int,
    n_perms: int = 50,
    percentile: float = 95.0,
    seed: int = 42,
    log_fn: Optional[Callable[[str, str], None]] = None,
) -> Tuple[np.ndarray, int, np.ndarray, np.ndarray]:
    """Compute PCA scores and select PCs via Horn's parallel analysis (column-permuted null eigenvalues).

    Exploits the Gram/covariance eigenvalue identity eig(X^T X / (n - 1)) == eig(X X^T / (n - 1))
    on min(n, m) dimensions so permutation testing across large marker panels finishes quickly.
    """
    G_s = np.asarray(G_standardized, dtype=np.float64)
    n_samp, n_snps = G_s.shape
    k_max = int(min(n_samp - 1, n_snps - 1, max_pcs))
    if k_max < 1:
        raise ValueError(f"Insufficient dimensions for PCA: samples={n_samp}, snps={n_snps}")

    pca = PCA(n_components=k_max)
    PCs = pca.fit_transform(G_s)
    obs_ev = pca.explained_variance_[:k_max].astype(np.float64)

    rng = np.random.default_rng(int(seed))
    n_perms_use = max(5, int(n_perms))
    perm_evals = np.empty((n_perms_use, k_max), dtype=np.float64)
    denom = float(max(1, n_samp - 1))

    # Permute column entries independently in chunks to cap temporary RAM.
    snp_block = 20_000
    for b in range(n_perms_use):
        if n_samp <= n_snps:
            gram = np.zeros((n_samp, n_samp), dtype=np.float64)
            for start in range(0, n_snps, snp_block):
                end = min(start + snp_block, n_snps)
                blk = G_s[:, start:end].copy()
                # Fast row-wise Fisher-Yates / random key sort per column breaks inter-SNP correlation
                keys = rng.random(blk.shape)
                perm_idx = np.argsort(keys, axis=0)
                blk = np.take_along_axis(blk, perm_idx, axis=0)
                gram += blk @ blk.T
            ev_null = np.linalg.eigvalsh(gram)[::-1][:k_max] / denom
        else:
            X_perm = G_s.copy()
            keys = rng.random(X_perm.shape)
            perm_idx = np.argsort(keys, axis=0)
            X_perm = np.take_along_axis(X_perm, perm_idx, axis=0)
            cov = (X_perm.T @ X_perm) / denom
            ev_null = np.linalg.eigvalsh(cov)[::-1][:k_max]
        perm_evals[b, :] = np.maximum(0.0, ev_null)

    thresh_ev = np.percentile(perm_evals, float(percentile), axis=0)
    num_pcs = 0
    for j in range(k_max):
        if obs_ev[j] > thresh_ev[j]:
            num_pcs += 1
        else:
            break
    if num_pcs == 0:
        num_pcs = 1
        _log(
            log_fn,
            f"Horn parallel analysis (perms={n_perms_use}, p={percentile}): 0 PCs above null (obs[0]={obs_ev[0]:.3f} <= null={thresh_ev[0]:.3f}); retaining 1 PC fallback",
            "WARNING",
        )
    else:
        _log(
            log_fn,
            f"Horn parallel analysis (perms={n_perms_use}, p={percentile}): retained {num_pcs}/{k_max} PCs "
            f"(PC{num_pcs} obs={obs_ev[num_pcs-1]:.3f} > thr={thresh_ev[num_pcs-1]:.3f})",
            "INFO",
        )

    return PCs, int(num_pcs), obs_ev, thresh_ev


def write_plink1_bed_bim_fam(
    G_dosage: np.ndarray,
    snp_metadata: pd.DataFrame,
    sample_ids,
    out_prefix: str,
    pheno_vals: Optional[np.ndarray] = None,
    alleles_df: Optional[pd.DataFrame] = None,
    snp_chunk_size: int = 25000,
) -> Dict[str, str]:
    """Write PLINK1 SNP-major binary triplet matching pandas_plink A2 dosage polarity.

    Encoding (LSB-first 2-bit per individual):
      0 -> 00 (hom A1)
      NaN -> 01 (missing)
      1 -> 10 (het A1/A2)
      2 -> 11 (hom A2)
    """
    n_samp, n_snps = G_dosage.shape
    sample_strs = [str(s) for s in sample_ids]
    if len(sample_strs) != n_samp:
        raise ValueError(f"sample_ids length ({len(sample_strs)}) != G rows ({n_samp})")
    if len(snp_metadata) != n_snps:
        raise ValueError(f"snp_metadata rows ({len(snp_metadata)}) != G cols ({n_snps})")

    os.makedirs(os.path.dirname(os.path.abspath(out_prefix)), exist_ok=True)
    bed_path = f"{out_prefix}.bed"
    bim_path = f"{out_prefix}.bim"
    fam_path = f"{out_prefix}.fam"

    n_pad = ((n_samp + 3) // 4) * 4
    with open(bed_path, "wb") as f_bed:
        f_bed.write(bytes([0x6C, 0x1B, 0x01]))
        for start in range(0, n_snps, max(1000, int(snp_chunk_size))):
            end = min(start + max(1000, int(snp_chunk_size)), n_snps)
            blk = np.asarray(G_dosage[:, start:end], dtype=np.float64)
            codes = np.zeros((n_pad, end - start), dtype=np.uint8)
            nan_mask = np.isnan(blk)
            rounded = np.rint(np.nan_to_num(blk, nan=0.0)).astype(np.int8)
            mapped = np.where(
                nan_mask,
                1,
                np.where(rounded <= 0, 0, np.where(rounded == 1, 2, 3)),
            ).astype(np.uint8)
            codes[:n_samp, :] = mapped
            codes = codes.reshape(n_pad // 4, 4, end - start)
            packed = (
                codes[:, 0, :]
                | (codes[:, 1, :] << 2)
                | (codes[:, 2, :] << 4)
                | (codes[:, 3, :] << 6)
            )
            f_bed.write(packed.T.tobytes())

    # Align alleles if preserved from original .bim
    a1_vals = ["A"] * n_snps
    a2_vals = ["G"] * n_snps
    if alleles_df is not None and {"SNP_ID", "a1", "a2"}.issubset(alleles_df.columns):
        allele_lookup = alleles_df.drop_duplicates("SNP_ID").set_index("SNP_ID")
        sids = snp_metadata["SNP_ID"].astype(str).tolist()
        if set(sids).issubset(allele_lookup.index):
            sub_al = allele_lookup.loc[sids]
            a1_vals = sub_al["a1"].astype(str).tolist()
            a2_vals = sub_al["a2"].astype(str).tolist()

    bim_out = pd.DataFrame({
        "chrom": snp_metadata["chrom"].astype(str).values,
        "SNP_ID": snp_metadata["SNP_ID"].astype(str).values,
        "cm": 0,
        "pos": pd.to_numeric(snp_metadata["pos"], errors="coerce").fillna(0).astype(int).values,
        "a1": a1_vals,
        "a2": a2_vals,
    })
    bim_out.to_csv(bim_path, sep="\t", header=False, index=False)

    if pheno_vals is not None and len(pheno_vals) == n_samp:
        ph_col = [("-9" if not np.isfinite(float(v)) else repr(float(v))) for v in pheno_vals]
    else:
        ph_col = ["-9"] * n_samp
    fam_out = pd.DataFrame({
        "FID": sample_strs,
        "IID": sample_strs,
        "PAT": 0,
        "MAT": 0,
        "SEX": 0,
        "PHENO": ph_col,
    })
    fam_out.to_csv(fam_path, sep=" ", header=False, index=False)

    return {"bed": bed_path, "bim": bim_path, "fam": fam_path}


def export_postqc_bundle(
    output_dir: str,
    G_for_bed: np.ndarray,
    y: np.ndarray,
    PCs: np.ndarray,
    K_grm: np.ndarray,
    snp_metadata: pd.DataFrame,
    sample_ids,
    trait_name: str,
    covariates: Optional[np.ndarray] = None,
    covariate_names: Optional[list] = None,
    alleles_df: Optional[pd.DataFrame] = None,
    export_mode: str = "pre_imputation",
    log_fn: Optional[Callable[[str, str], None]] = None,
) -> Dict[str, str]:
    """Export post-QC genotype triplet, map, phenotypes, covariates/PCs, and GRM for PLINK, GEMMA, and R models."""
    os.makedirs(output_dir, exist_ok=True)
    prefix = os.path.join(output_dir, "postqc")
    sample_strs = [str(s) for s in sample_ids]
    y_arr = np.asarray(y, dtype=np.float64).ravel()

    bed_files = write_plink1_bed_bim_fam(
        G_dosage=G_for_bed,
        snp_metadata=snp_metadata,
        sample_ids=sample_strs,
        out_prefix=prefix,
        pheno_vals=y_arr,
        alleles_df=alleles_df,
    )

    # Coordinate map for R models (C7)
    map_path = os.path.join(output_dir, "postqc_map.tsv")
    pd.DataFrame({
        "SNP": snp_metadata["SNP_ID"].astype(str).values,
        "chrom": snp_metadata["chrom"].astype(str).values,
        "pos": pd.to_numeric(snp_metadata["pos"], errors="coerce").fillna(0).astype(int).values,
    }).to_csv(map_path, sep="\t", index=False)

    # PLINK / R phenotype (headered) + GEMMA phenotype (single column, no header)
    pheno_path = os.path.join(output_dir, "postqc_pheno.txt")
    pd.DataFrame({
        "FID": sample_strs,
        "IID": sample_strs,
        trait_name: y_arr,
    }).to_csv(pheno_path, sep="\t", index=False)

    gemma_pheno_path = os.path.join(output_dir, "postqc_gemma_pheno.txt")
    with open(gemma_pheno_path, "w", encoding="utf-8") as fh:
        for val in y_arr:
            fh.write("NA\n" if not np.isfinite(val) else f"{val:.12g}\n")

    # PCs for PLINK --covar & R --covar (FID IID PC1..PCk)
    PC_mat = np.asarray(PCs, dtype=np.float64)
    if PC_mat.ndim == 1:
        PC_mat = PC_mat.reshape(-1, 1)
    pc_cols = [f"PC{j + 1}" for j in range(PC_mat.shape[1])]
    pcs_df = pd.DataFrame(PC_mat, columns=pc_cols)
    pcs_df.insert(0, "IID", sample_strs)
    pcs_df.insert(0, "FID", sample_strs)
    pcs_path = os.path.join(output_dir, "postqc_pcs.txt")
    pcs_df.to_csv(pcs_path, sep="\t", index=False)

    # Combined covariate matrix (external covariates + PCs) for R models
    cov_full_df = pd.DataFrame({"FID": sample_strs, "IID": sample_strs})
    if covariates is not None:
        ext_mat = np.asarray(covariates, dtype=np.float64)
        if ext_mat.ndim == 1:
            ext_mat = ext_mat.reshape(-1, 1)
        ext_names = covariate_names if (covariate_names and len(covariate_names) == ext_mat.shape[1]) else [
            f"COV{j + 1}" for j in range(ext_mat.shape[1])
        ]
        for j, cname in enumerate(ext_names):
            cov_full_df[cname] = ext_mat[:, j]
    for j, cname in enumerate(pc_cols):
        cov_full_df[cname] = PC_mat[:, j]
    covar_path = os.path.join(output_dir, "postqc_covar.txt")
    cov_full_df.to_csv(covar_path, sep="\t", index=False)

    # GEMMA covariate matrix (-c): intercept column of 1s + covariates + PCs, NO header
    gemma_cov_parts = [np.ones((len(sample_strs), 1), dtype=np.float64)]
    if covariates is not None:
        ext_mat = np.asarray(covariates, dtype=np.float64)
        if ext_mat.ndim == 1:
            ext_mat = ext_mat.reshape(-1, 1)
        if ext_mat.shape[1] > 0:
            gemma_cov_parts.append(ext_mat)
    if PC_mat.shape[1] > 0:
        gemma_cov_parts.append(PC_mat)
    gemma_cov_mat = np.column_stack(gemma_cov_parts)
    gemma_cov_path = os.path.join(output_dir, "postqc_gemma_covar.txt")
    np.savetxt(gemma_cov_path, gemma_cov_mat, fmt="%.10g", delimiter="\t")

    # VanRaden GRM (n x n symmetric, unlabelled for GEMMA -k)
    grm_path = os.path.join(output_dir, "postqc_GRM.txt")
    np.savetxt(grm_path, np.asarray(K_grm, dtype=np.float64), fmt="%.10g", delimiter="\t")

    # Fast3VmrMLM CSV formats (<Phenotype> / <pca> first column headers matching Fast3VmrMLM specs)
    fast3_pheno_path = os.path.join(output_dir, "postqc_fast3_pheno.csv")
    pd.DataFrame({"<Phenotype>": sample_strs, trait_name: y_arr}).to_csv(fast3_pheno_path, index=False)
    fast3_pcs_path = os.path.join(output_dir, "postqc_fast3_pcs.csv")
    if PC_mat.shape[1] > 0:
        f3_pc_df = pd.DataFrame(PC_mat, columns=[f"pc_{j + 1}" for j in range(PC_mat.shape[1])])
        f3_pc_df.insert(0, "<pca>", sample_strs)
        f3_pc_df.to_csv(fast3_pcs_path, index=False)
    else:
        fast3_pcs_path = ""

    miss_frac = np.isnan(G_for_bed).mean(axis=0)
    manifest = {
        "export_mode": export_mode,
        "n_samples": int(G_for_bed.shape[0]),
        "n_snps": int(G_for_bed.shape[1]),
        "n_pcs": int(PC_mat.shape[1]),
        "missing_calls_total": int(np.isnan(G_for_bed).sum()),
        "snps_with_missing": int((miss_frac > 0).sum()),
        "max_snp_missing_fraction": float(miss_frac.max()) if miss_frac.size else 0.0,
        "grm_symmetric": bool(np.allclose(K_grm, K_grm.T, atol=1e-10)),
        "files": {
            "plink_prefix": prefix,
            **bed_files,
            "map": map_path,
            "pheno": pheno_path,
            "gemma_pheno": gemma_pheno_path,
            "pcs": pcs_path,
            "covar": covar_path,
            "gemma_covar": gemma_cov_path,
            "grm": grm_path,
            "fast3_pheno": fast3_pheno_path,
            "fast3_pcs": fast3_pcs_path,
        },
    }
    manifest_path = os.path.join(output_dir, "postqc_manifest.json")
    with open(manifest_path, "w", encoding="utf-8") as fh:
        json.dump(manifest, fh, indent=2)
    manifest["files"]["manifest"] = manifest_path

    _log(
        log_fn,
        f"Exported postqc bundle ({export_mode}): {G_for_bed.shape[0]} samples x {G_for_bed.shape[1]} SNPs -> {output_dir}",
        "INFO",
    )
    return manifest
