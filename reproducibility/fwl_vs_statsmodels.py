#!/usr/bin/env python3
"""Verify vectorized FWL OLS against statsmodels.api.OLS on n_snps (default 1,000) SNPs."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.api as sm
from pandas_plink import read_plink1_bin

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import gwas_models


def run_check(bfile: Path, pheno_csv: Path, trait: str = "Mn1_AWD_Grain", n_snps: int = 1000) -> dict:
    G_xr = read_plink1_bin(f"{bfile}.bed", verbose=False)
    G_vals = np.asarray(G_xr[:, :n_snps].values, dtype=np.float64)
    sample_ids = G_xr.iid.values.astype(str)

    ph = pd.read_csv(pheno_csv)
    id_col = ph.columns[0]
    ph[id_col] = ph[id_col].astype(str)
    y_raw = pd.to_numeric(ph.set_index(id_col)[trait], errors="coerce").reindex(sample_ids).values.astype(np.float64)

    keep = np.isfinite(y_raw)
    y_c = y_raw[keep]
    G_c = G_vals[keep, :].copy()
    col_means = np.nanmean(G_c, axis=0)
    na = np.where(np.isnan(G_c))
    if na[0].size > 0:
        G_c[na] = col_means[na[1]]

    p_fwl, _, _ = gwas_models.run_gwas_naive(G_c, y_c, covariates=None, trait_type="continuous")

    p_sm = np.full(G_c.shape[1], np.nan, dtype=np.float64)
    for j in range(G_c.shape[1]):
        if np.std(G_c[:, j]) == 0:
            continue
        X = sm.add_constant(G_c[:, j], has_constant="add")
        fit = sm.OLS(y_c, X).fit()
        p_sm[j] = float(fit.pvalues[1])

    valid = np.isfinite(p_fwl) & np.isfinite(p_sm) & (p_fwl > 0) & (p_sm > 0)
    max_dp = float(np.max(np.abs(p_fwl[valid] - p_sm[valid])))
    max_dlog = float(np.max(np.abs(-np.log10(p_fwl[valid]) - (-np.log10(p_sm[valid])))))
    return {
        "n_snps": int(valid.sum()),
        "max_abs_delta_p": max_dp,
        "max_abs_delta_neglog10P": max_dlog,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify FWL OLS vs statsmodels.OLS")
    parser.add_argument("--bfile", type=Path, default=REPO_ROOT / "data" / "BAAP_50k")
    parser.add_argument("--pheno", type=Path, default=REPO_ROOT / "data" / "BAAP_Pheno_Mn1_AWD_Grain.csv")
    parser.add_argument("--trait", default="Mn1_AWD_Grain")
    parser.add_argument("--n-snps", type=int, default=1000)
    parser.add_argument("--out", type=Path, default=None)
    args = parser.parse_args()

    out_dict = run_check(args.bfile, args.pheno, args.trait, args.n_snps)
    txt = json.dumps(out_dict, indent=2)
    print(txt)
    if args.out is not None:
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(txt, encoding="utf-8")


if __name__ == "__main__":
    main()
