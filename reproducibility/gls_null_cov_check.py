#!/usr/bin/env python3
"""Verify CustomGWAS single-delta P3D LMM against an independent dense Exact GLS solver
evaluated at the identical null-model covariance V = K + delta * I.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from pandas_plink import read_plink1_bin
from scipy import stats
from scipy.optimize import minimize_scalar

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import gwas_models


def run_gls_check(run_dir: Path, max_snps_target: int = 1100) -> dict:
    manifest = json.loads((run_dir / "postqc_manifest.json").read_text(encoding="utf-8"))
    files = {
        k: (Path(v) if Path(v).is_absolute() else (REPO_ROOT / v).resolve())
        for k, v in manifest["files"].items()
    }
    res_csv = sorted(run_dir.glob("*_gwas_results.csv"))[0]
    res_df = pd.read_csv(res_csv, usecols=["SNP_ID", "chrom", "p_value_lmm"])

    G_xr = read_plink1_bin(f"{files['plink_prefix']}.bed", verbose=False)
    sample_ids = G_xr.iid.values.astype(str)
    snp_ids = G_xr.snp.values.astype(str)

    # Read pheno (FID IID VAL, space/tab separated, no header) and PCs (postqc_pcs.txt: FID IID PC1..)
    ph_df = pd.read_csv(files["pheno"], sep=r"\s+", header=None, names=["FID", "IID", "Y"])
    y_map = dict(zip(ph_df["IID"].astype(str), pd.to_numeric(ph_df["Y"], errors="coerce")))
    y = np.array([y_map[s] for s in sample_ids], dtype=np.float64)

    pcs_df = pd.read_csv(files["pcs"], sep="\t")
    pcs_df["IID"] = pcs_df["IID"].astype(str)
    pc_cols = [c for c in pcs_df.columns if c not in ("FID", "IID")]
    PCs = pcs_df.set_index("IID").reindex(sample_ids)[pc_cols].values.astype(np.float64)

    K = np.loadtxt(files["grm"], dtype=np.float64)
    X_cov = np.column_stack([np.ones((len(y), 1), dtype=np.float64), PCs])

    S, U = np.linalg.eigh(K)
    S = np.maximum(S, 1e-6)
    res_opt = minimize_scalar(
        gwas_models._reml_nll, args=(U.T @ y, U.T @ X_cov, S), bounds=(1e-6, 1e6), method="bounded"
    )
    delta_null = float(res_opt.x)

    # Explicit dense n x n covariance matrix inverse V^{-1}
    V = K + delta_null * np.eye(len(y), dtype=np.float64)
    V_inv = np.linalg.inv(V)

    # Select chromosome-stratified evenly spaced SNPs (~1,100)
    chroms = res_df["chrom"].astype(str).unique()
    per_chr = max(1, max_snps_target // len(chroms))
    chosen_idx = []
    res_chroms = res_df["chrom"].astype(str).values
    for c in chroms:
        idx_c = np.where(res_chroms == c)[0]
        pick = idx_c[np.unique(np.linspace(0, len(idx_c) - 1, min(per_chr, len(idx_c)), dtype=int))]
        chosen_idx.extend(pick.tolist())
    chosen_idx = np.array(sorted(set(chosen_idx)), dtype=int)

    G_sub = np.asarray(G_xr[:, chosen_idx].values, dtype=np.float64)
    df_resid = len(y) - X_cov.shape[1] - 1
    deltas_log = []
    for k_idx, snp_idx in enumerate(chosen_idx):
        g = G_sub[:, k_idx]
        if not np.all(np.isfinite(g)) or np.std(g) == 0:
            continue
        X_full = np.column_stack([X_cov, g])
        XtVi = X_full.T @ V_inv
        XtViX = XtVi @ X_full
        beta = np.linalg.solve(XtViX, XtVi @ y)
        resid = y - X_full @ beta
        s2 = float(resid.T @ V_inv @ resid) / float(df_resid)
        cov_b = np.linalg.inv(XtViX) * s2
        se = float(np.sqrt(cov_b[-1, -1]))
        t_val = float(beta[-1] / se)
        p_gls = float(2.0 * stats.t.sf(abs(t_val), df_resid))
        p_pipe = float(res_df.iloc[snp_idx]["p_value_lmm"])
        if np.isfinite(p_pipe) and p_pipe > 0 and np.isfinite(p_gls) and p_gls > 0:
            deltas_log.append(abs(-np.log10(p_gls) - (-np.log10(p_pipe))))

    arr = np.asarray(deltas_log, dtype=np.float64)
    return {
        "n_tested": int(arr.size),
        "delta_null": delta_null,
        "median_abs_delta_neglog10P": float(np.median(arr)),
        "max_abs_delta_neglog10P": float(np.max(arr)),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify P3D LMM vs Exact dense GLS at null covariance")
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--target-snps", type=int, default=1100)
    parser.add_argument("--out", type=Path, default=None)
    args = parser.parse_args()

    out_dict = run_gls_check(args.run_dir, args.target_snps)
    txt = json.dumps(out_dict, indent=2)
    print(txt)
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(txt, encoding="utf-8")


if __name__ == "__main__":
    main()
