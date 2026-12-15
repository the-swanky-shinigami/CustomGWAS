#!/usr/bin/env python3
"""Manuscript Phase 1 Benchmark (separate from GWAS_Pipeline_v3.ipynb).

Measures PLINK 1.9 (--linear) vs CustomGWAS's canonical FWL kernel (gwas_models.run_gwas_naive)
using one consistent OS peak-RSS instrument (/usr/bin/time -v on Linux, -l on macOS).
"""

import argparse
import os
import platform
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

import gwas_models


DATASETS = [
    {"name": "BAAP 50k", "prefix": REPO_ROOT / "data" / "BAAP_50k", "snps": 50377},
    {"name": "BAAP 500k", "prefix": REPO_ROOT / "data" / "BAAP_500k", "snps": 501230},
    {"name": "BAAP 2M", "prefix": REPO_ROOT / "data" / "BAAP_clean", "snps": 2000735},
]


def run_with_os_metrics(cmd, cwd=None):
    """Execute command under /usr/bin/time (-v on Linux, -l on macOS) and return telemetry dict."""
    sys_name = platform.system()
    if sys_name == "Linux":
        timed_cmd = ["/usr/bin/time", "-v"] + list(cmd)
    else:
        timed_cmd = ["/usr/bin/time", "-l"] + list(cmd)

    t0 = time.perf_counter()
    res = subprocess.run(timed_cmd, cwd=cwd, capture_output=True, text=True)
    dt = time.perf_counter() - t0
    if res.returncode != 0:
        raise RuntimeError(f"Command failed ({res.returncode}): {' '.join(cmd)}\n{res.stderr}")

    rss_mb = np.nan
    user_s = np.nan
    sys_s = np.nan
    for line in res.stderr.splitlines():
        if sys_name == "Linux":
            if "Maximum resident set size (kbytes):" in line:
                rss_mb = int(line.split(":", 1)[1].strip()) / 1024.0
            elif "User time (seconds):" in line:
                user_s = float(line.split(":", 1)[1].strip())
            elif "System time (seconds):" in line:
                sys_s = float(line.split(":", 1)[1].strip())
        else:
            if "maximum resident set size" in line:
                rss_mb = int(line.strip().split()[0]) / (1024.0 * 1024.0)
            elif " real " in line and " user " in line and " sys " in line:
                parts = line.split()
                for idx, tok in enumerate(parts):
                    if tok == "user" and idx > 0:
                        user_s = float(parts[idx - 1])
                    elif tok == "sys" and idx > 0:
                        sys_s = float(parts[idx - 1])
    cpu_s = (user_s + sys_s) if (np.isfinite(user_s) and np.isfinite(sys_s)) else np.nan
    return {"wall_s": dt, "rss_mb": rss_mb, "user_s": user_s, "sys_s": sys_s, "cpu_s": cpu_s}


def run_with_os_rss(cmd, cwd=None):
    """Execute command under /usr/bin/time (-v on Linux, -l on macOS) and return (seconds, peak_rss_mb)."""
    m = run_with_os_metrics(cmd, cwd=cwd)
    return m["wall_s"], m["rss_mb"]


def prepare_plink_pheno(fam_path, pheno_csv, out_path, trait_col="Mn1_AWD_Grain"):
    fam_df = pd.read_csv(fam_path, sep=r"\s+", header=None, names=["FID", "IID", "PAT", "MAT", "SEX", "PHENO"])
    ph_df = pd.read_csv(pheno_csv)
    id_col = ph_df.columns[0]
    ph_df[id_col] = ph_df[id_col].astype(str)
    ph_map = dict(zip(ph_df[id_col], pd.to_numeric(ph_df[trait_col], errors="coerce")))
    rows = []
    for fid, iid in zip(fam_df["FID"].astype(str), fam_df["IID"].astype(str)):
        val = ph_map.get(iid, ph_map.get(fid, np.nan))
        rows.append((fid, iid, "NA" if not np.isfinite(val) else f"{val:.10g}"))
    out_df = pd.DataFrame(rows, columns=["FID", "IID", trait_col])
    out_df.to_csv(out_path, sep=" ", header=False, index=False)
    return out_path


def prepare_plink2_pheno(fam_path, pheno_csv, out_path, trait_col="Mn1_AWD_Grain"):
    fam_df = pd.read_csv(fam_path, sep=r"\s+", header=None, names=["FID", "IID", "PAT", "MAT", "SEX", "PHENO"])
    ph_df = pd.read_csv(pheno_csv)
    id_col = ph_df.columns[0]
    ph_df[id_col] = ph_df[id_col].astype(str)
    ph_map = dict(zip(ph_df[id_col], pd.to_numeric(ph_df[trait_col], errors="coerce")))
    with open(out_path, "w", encoding="utf-8") as fh:
        fh.write(f"#FID\tIID\t{trait_col}\n")
        for fid, iid in zip(fam_df["FID"].astype(str), fam_df["IID"].astype(str)):
            val = ph_map.get(iid, ph_map.get(fid, np.nan))
            v_str = "NA" if not np.isfinite(val) else f"{val:.10g}"
            fh.write(f"{fid}\t{iid}\t{v_str}\n")
    return out_path


def run_single_custom_glm(prefix_str, pheno_csv_str, out_csv_str, trait_col="Mn1_AWD_Grain"):
    """Run the exact shipped gwas_models.run_gwas_naive kernel end-to-end inside its own process."""
    G_xr = read_plink1_bin(f"{prefix_str}.bed", verbose=False)
    G_vals = np.asarray(G_xr.values, dtype=np.float64)
    sample_ids = G_xr.iid.values.astype(str) if hasattr(G_xr, "iid") else pd.read_csv(
        f"{prefix_str}.fam", sep=r"\s+", header=None
    )[1].astype(str).values
    snp_ids = G_xr.snp.values.astype(str)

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

    p_vals, betas, se_vals = gwas_models.run_gwas_naive(G_clean, y_clean, covariates=None, trait_type="continuous")
    pd.DataFrame({"SNP": snp_ids, "P": p_vals, "BETA": betas, "SE": se_vals}).to_csv(out_csv_str, index=False)


def main():
    parser = argparse.ArgumentParser(description="Run Phase 1 GLM Benchmark (PLINK 1.9 vs CustomGWAS)")
    parser.add_argument("--run-single-glm", nargs=3, metavar=("PREFIX", "PHENO_CSV", "OUT_CSV"),
                        help="Internal worker mode to isolate OS RSS per CustomGWAS dataset")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--plink2-threads", type=int, default=max(1, os.cpu_count() or 24))
    parser.add_argument("--out-dir", default=str(REPO_ROOT / "benchmarks" / "results" / "phase1_glm"))
    args = parser.parse_args()

    if args.run_single_glm:
        run_single_custom_glm(*args.run_single_glm)
        return

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    pheno_csv = REPO_ROOT / "data" / "BAAP_Pheno_Mn1_AWD_Grain.csv"
    plink_bin = shutil.which("plink") or str(REPO_ROOT.parent.parent / "plink")
    plink2_bin = shutil.which("plink2")

    records = []
    for dt in DATASETS:
        pfx = dt["prefix"]
        if not Path(f"{pfx}.bed").exists():
            print(f"Skipping missing dataset {pfx}")
            continue
        name_slug = pfx.name
        pheno_plink = out_dir / f"{name_slug}_pheno_plink.txt"
        prepare_plink_pheno(f"{pfx}.fam", pheno_csv, pheno_plink)
        pheno_plink2 = out_dir / f"{name_slug}_pheno_plink2.txt"
        prepare_plink2_pheno(f"{pfx}.fam", pheno_csv, pheno_plink2)

        plink_out = out_dir / f"plink_{name_slug}"
        plink_cmd = [
            plink_bin, "--bfile", str(pfx), "--pheno", str(pheno_plink),
            "--linear", "--allow-no-sex", "--threads", str(args.threads), "--out", str(plink_out),
        ]
        p_m = run_with_os_metrics(plink_cmd)

        p2_m = {"wall_s": np.nan, "rss_mb": np.nan, "cpu_s": np.nan}
        plink2_out = out_dir / f"plink2_{name_slug}"
        if plink2_bin:
            p2_cmd = [
                plink2_bin, "--bfile", str(pfx), "--pheno", str(pheno_plink2),
                "--glm", "allow-no-covars", "omit-ref", "--allow-no-sex",
                "--threads", str(args.plink2_threads), "--out", str(plink2_out),
            ]
            p2_m = run_with_os_metrics(p2_cmd)

        custom_out = out_dir / f"custom_glm_{name_slug}.csv"
        py_cmd = [
            sys.executable, __file__, "--run-single-glm", str(pfx), str(pheno_csv), str(custom_out),
        ]
        c_m = run_with_os_metrics(py_cmd)

        pl_df = pd.read_csv(f"{plink_out}.assoc.linear", sep=r"\s+")
        cu_df = pd.read_csv(custom_out)
        merged = pl_df.merge(cu_df, on="SNP").dropna(subset=["P_x", "P_y"])
        pl_log = -np.log10(np.maximum(merged["P_x"].values.astype(float), 1e-300))
        cu_log = -np.log10(np.maximum(merged["P_y"].values.astype(float), 1e-300))
        diff = np.abs(pl_log - cu_log)
        r2 = float(stats.pearsonr(pl_log, cu_log)[0] ** 2)
        rho = float(stats.spearmanr(pl_log, cu_log)[0])

        p2_r2, p2_max_d = np.nan, np.nan
        p2_linear = out_dir / f"plink2_{name_slug}.Mn1_AWD_Grain.glm.linear"
        if p2_linear.exists():
            p2_df = pd.read_csv(p2_linear, sep=r"\s+", usecols=["ID", "P"])
            m2 = p2_df.merge(cu_df, left_on="ID", right_on="SNP").dropna(subset=["P_x", "P_y"])
            l2_a = -np.log10(np.maximum(m2["P_x"].values.astype(float), 1e-300))
            l2_b = -np.log10(np.maximum(m2["P_y"].values.astype(float), 1e-300))
            p2_r2 = float(stats.pearsonr(l2_a, l2_b)[0] ** 2)
            p2_max_d = float(np.max(np.abs(l2_a - l2_b)))

        rec = {
            "Dataset": dt["name"],
            "SNPs": int(len(merged)),
            "PLINK_Time_s": round(p_m["wall_s"], 3),
            "PLINK_CPU_s": round(p_m["cpu_s"], 2),
            "PLINK_RSS_MB": round(p_m["rss_mb"], 2),
            "PLINK2_Time_s": round(p2_m["wall_s"], 3),
            "PLINK2_CPU_s": round(p2_m["cpu_s"], 2),
            "PLINK2_RSS_MB": round(p2_m["rss_mb"], 2),
            "PLINK2_R2_neglog10P": p2_r2,
            "PLINK2_Max_abs_delta_neglog10P": p2_max_d,
            "CustomGWAS_Time_s": round(c_m["wall_s"], 3),
            "CustomGWAS_CPU_s": round(c_m["cpu_s"], 2),
            "CustomGWAS_RSS_MB": round(c_m["rss_mb"], 2),
            "R2_neglog10P": r2,
            "Spearman_rho": rho,
            "Median_abs_delta_neglog10P": float(np.median(diff)),
            "Max_abs_delta_neglog10P": float(np.max(diff)),
        }
        records.append(rec)
        print(rec)

    df_res = pd.DataFrame(records)
    summary_csv = out_dir / "glm_benchmark_summary.csv"
    df_res.to_csv(summary_csv, index=False)
    print(f"Saved Phase 1 GLM benchmark summary -> {summary_csv}")


if __name__ == "__main__":
    main()
