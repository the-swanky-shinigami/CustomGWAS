#!/usr/bin/env python3
"""Manuscript Phase 2 Benchmark (separate from GWAS_Pipeline_v3.ipynb).

Measures GEMMA (-gk 1 + -lmm 1) vs CustomGWAS's canonical LMM engine (gwas_models.run_gwas_lmm)
using /usr/bin/time (-v on Linux, -l on macOS) for OS peak RSS across both tools.
"""

import argparse
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from pandas_plink import read_plink1_bin
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import gwas_models
from generate_benchmark import run_with_os_metrics


DATASETS = [
    {"name": "BAAP 50k", "prefix": REPO_ROOT / "data" / "BAAP_50k", "snps": 50377},
    {"name": "BAAP 500k", "prefix": REPO_ROOT / "data" / "BAAP_500k", "snps": 501230},
]


def prepare_gemma_pheno(fam_path, pheno_csv, out_path, trait_col="Mn1_AWD_Grain"):
    fam_df = pd.read_csv(fam_path, sep=r"\s+", header=None, names=["FID", "IID", "PAT", "MAT", "SEX", "PHENO"])
    ph_df = pd.read_csv(pheno_csv)
    id_col = ph_df.columns[0]
    ph_df[id_col] = ph_df[id_col].astype(str)
    ph_map = dict(zip(ph_df[id_col], pd.to_numeric(ph_df[trait_col], errors="coerce")))
    with open(out_path, "w", encoding="utf-8") as fh:
        for fid, iid in zip(fam_df["FID"].astype(str), fam_df["IID"].astype(str)):
            val = ph_map.get(iid, ph_map.get(fid, np.nan))
            fh.write("NA\n" if not np.isfinite(val) else f"{val:.10g}\n")
    return out_path


def run_single_custom_lmm(prefix_str, pheno_csv_str, out_csv_str, trait_col="Mn1_AWD_Grain"):
    """Run shipped gwas_models.run_gwas_lmm inside an isolated process for accurate OS RSS measurement."""
    G_xr = read_plink1_bin(f"{prefix_str}.bed", verbose=False)
    G_vals = np.asarray(G_xr.values, dtype=np.float64)
    sample_ids = G_xr.iid.values.astype(str)
    snp_ids = G_xr.snp.values.astype(str)
    chroms = G_xr.chrom.values.astype(str)
    pos = G_xr.pos.values

    ph_df = pd.read_csv(pheno_csv_str)
    id_col = ph_df.columns[0]
    ph_df[id_col] = ph_df[id_col].astype(str)
    ph_s = pd.to_numeric(ph_df.set_index(id_col)[trait_col], errors="coerce")
    y_raw = ph_s.reindex(sample_ids).values.astype(np.float64)

    keep = np.isfinite(y_raw)
    y_clean = y_raw[keep]
    G_clean = G_vals[keep, :].copy()

    col_means = np.nanmean(G_clean, axis=0)
    na_idx = np.where(np.isnan(G_clean))
    if na_idx[0].size > 0:
        G_clean[na_idx] = col_means[na_idx[1]]

    PCs = np.zeros((len(y_clean), 0), dtype=np.float64)
    snp_meta = pd.DataFrame({"SNP_ID": snp_ids, "chrom": chroms, "pos": pos})
    p_vals, b_out, se_out = gwas_models.run_gwas_lmm(G_clean, y_clean, PCs, snp_meta, loco=False)
    pd.DataFrame({"SNP": snp_ids, "P": p_vals, "BETA": b_out, "SE": se_out}).to_csv(out_csv_str, index=False)


def main():
    parser = argparse.ArgumentParser(description="Run Phase 2 LMM Benchmark (GEMMA vs CustomGWAS)")
    parser.add_argument("--run-single-lmm", nargs=3, metavar=("PREFIX", "PHENO_CSV", "OUT_CSV"))
    parser.add_argument("--out-dir", default=str(REPO_ROOT / "benchmarks" / "results" / "phase2_lmm"))
    args = parser.parse_args()

    if args.run_single_lmm:
        run_single_custom_lmm(*args.run_single_lmm)
        return

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    pheno_csv = REPO_ROOT / "data" / "BAAP_Pheno_Mn1_AWD_Grain.csv"
    gemma_bin = shutil.which("gemma")
    if not gemma_bin:
        raise FileNotFoundError("gemma executable not found in PATH")

    records = []
    for dt in DATASETS:
        pfx = dt["prefix"]
        if not Path(f"{pfx}.bed").exists():
            print(f"Skipping missing dataset {pfx}")
            continue
        name_slug = pfx.name
        pheno_gemma = out_dir / f"{name_slug}_pheno_gemma.txt"
        prepare_gemma_pheno(f"{pfx}.fam", pheno_csv, pheno_gemma)

        # GEMMA writes outputs under ./output relative to cwd -> run with cwd=out_dir
        gk_m = run_with_os_metrics([
            gemma_bin, "-bfile", str(pfx), "-p", str(pheno_gemma), "-gk", "1", "-o", f"{name_slug}_kin",
        ], cwd=out_dir)

        kin_file = out_dir / "output" / f"{name_slug}_kin.cXX.txt"
        lmm_m = run_with_os_metrics([
            gemma_bin, "-bfile", str(pfx), "-p", str(pheno_gemma),
            "-k", str(kin_file), "-lmm", "1", "-o", f"{name_slug}_lmm",
        ], cwd=out_dir)

        custom_out = out_dir / f"custom_lmm_{name_slug}.csv"
        c_m = run_with_os_metrics([
            sys.executable, __file__, "--run-single-lmm", str(pfx), str(pheno_csv), str(custom_out),
        ])

        gm_df = pd.read_csv(out_dir / "output" / f"{name_slug}_lmm.assoc.txt", sep="\t")
        cu_df = pd.read_csv(custom_out)
        merged = gm_df.merge(cu_df, left_on="rs", right_on="SNP").dropna(subset=["p_wald", "P"])
        gm_log = -np.log10(np.maximum(merged["p_wald"].values.astype(float), 1e-300))
        cu_log = -np.log10(np.maximum(merged["P"].values.astype(float), 1e-300))
        diff = np.abs(gm_log - cu_log)

        rec = {
            "Dataset": dt["name"],
            "SNPs": int(len(merged)),
            "GEMMA_gk_Time_s": round(gk_m["wall_s"], 3),
            "GEMMA_lmm_Time_s": round(lmm_m["wall_s"], 3),
            "GEMMA_Total_Time_s": round(gk_m["wall_s"] + lmm_m["wall_s"], 3),
            "GEMMA_CPU_s": round(gk_m["cpu_s"] + lmm_m["cpu_s"], 2),
            "GEMMA_Peak_RSS_MB": round(max(gk_m["rss_mb"], lmm_m["rss_mb"]), 2),
            "CustomGWAS_LMM_Time_s": round(c_m["wall_s"], 3),
            "CustomGWAS_LMM_CPU_s": round(c_m["cpu_s"], 2),
            "CustomGWAS_LMM_RSS_MB": round(c_m["rss_mb"], 2),
            "R2_neglog10P": float(stats.pearsonr(gm_log, cu_log)[0] ** 2),
            "Spearman_rho": float(stats.spearmanr(gm_log, cu_log)[0]),
            "Median_abs_delta_neglog10P": float(np.median(diff)),
            "Max_abs_delta_neglog10P": float(np.max(diff)),
        }
        records.append(rec)
        print(rec)

    df_res = pd.DataFrame(records)
    summary_csv = out_dir / "lmm_benchmark_summary.csv"
    df_res.to_csv(summary_csv, index=False)
    print(f"Saved Phase 2 LMM benchmark summary -> {summary_csv}")


if __name__ == "__main__":
    main()
