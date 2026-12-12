#!/usr/bin/env python3
"""Manuscript Parity (D3, D4, D5) & Synthetic 10k x 1M Scalability Harness (G5).

Kept separate from the user-facing GWAS_Pipeline_v3.ipynb notebook.
Uses canonical gwas_models / r_blink_wrapper and GNU /usr/bin/time -v.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import gwas_models
import r_blink_wrapper
from generate_benchmark import run_with_os_rss


def calc_lambda_gc(pvals):
    p = np.asarray(pvals, dtype=np.float64)
    p = p[np.isfinite(p) & (p > 0.0) & (p <= 1.0)]
    if p.size == 0:
        return np.nan
    chi = stats.chi2.ppf(1.0 - p, 1)
    return float(np.median(chi) / stats.chi2.ppf(0.5, 1))


def parity_metrics(ref_p, test_p, snp_ids_ref=None, snp_ids_test=None, top_n=100):
    rp = np.asarray(ref_p, dtype=np.float64)
    tp = np.asarray(test_p, dtype=np.float64)
    valid = np.isfinite(rp) & np.isfinite(tp) & (rp > 0) & (tp > 0)
    rp_v = rp[valid]
    tp_v = tp[valid]
    rlog = -np.log10(np.maximum(rp_v, 1e-300))
    tlog = -np.log10(np.maximum(tp_v, 1e-300))
    diff = np.abs(rlog - tlog)
    out = {
        "n_matched": int(valid.sum()),
        "lambda_ref": calc_lambda_gc(rp_v),
        "lambda_test": calc_lambda_gc(tp_v),
        "r2_neglog10P": float(stats.pearsonr(rlog, tlog)[0] ** 2),
        "spearman_rho": float(stats.spearmanr(rlog, tlog)[0]),
        "median_abs_delta_neglog10P": float(np.median(diff)),
        "p90_abs_delta_neglog10P": float(np.percentile(diff, 90)),
        "p99_abs_delta_neglog10P": float(np.percentile(diff, 99)),
        "max_abs_delta_neglog10P": float(np.max(diff)),
        "max_abs_delta_p": float(np.max(np.abs(rp_v - tp_v))),
    }
    if snp_ids_ref is not None and snp_ids_test is not None:
        ref_top = set(np.asarray(snp_ids_ref)[valid][np.argsort(rp_v)[:top_n]])
        tst_top = set(np.asarray(snp_ids_test)[valid][np.argsort(tp_v)[:top_n]])
        out[f"top{top_n}_overlap"] = int(len(ref_top & tst_top))
    return out


def _run_gemma_lmm(gemma_bin, bfile, pheno, kin, covar, out_prefix, out_dir, workers=1):
    """Run GEMMA -lmm 1 (optionally sharded by SNP list across workers with identical output)."""
    if workers <= 1:
        subprocess.run([
            gemma_bin, "-bfile", bfile, "-p", pheno, "-k", kin,
            "-c", covar, "-lmm", "1", "-o", out_prefix,
        ], cwd=out_dir, check=True)
        return pd.read_csv(out_dir / "output" / f"{out_prefix}.assoc.txt", sep="\t")

    bim_df = pd.read_csv(f"{bfile}.bim", sep="\t", header=None, usecols=[1], names=["rs"])
    snps = bim_df["rs"].astype(str).tolist()
    n_workers = max(1, min(int(workers), len(snps)))
    chunks = [arr.tolist() for arr in np.array_split(np.arange(len(snps)), n_workers) if len(arr)]
    chunk_dir = out_dir / f"_chunks_{out_prefix}"
    chunk_dir.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")

    def _run_one(idx_and_indices):
        idx, indices = idx_and_indices
        snp_file = chunk_dir / f"snps_{idx}.txt"
        snp_file.write_text("\n".join(snps[i] for i in indices) + "\n", encoding="utf-8")
        tag = f"{out_prefix}_c{idx}"
        subprocess.run([
            gemma_bin, "-bfile", bfile, "-snps", str(snp_file), "-p", pheno,
            "-k", kin, "-c", covar, "-lmm", "1", "-outdir", str(chunk_dir), "-o", tag,
        ], check=True, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        return pd.read_csv(chunk_dir / f"{tag}.assoc.txt", sep="\t")

    with ThreadPoolExecutor(max_workers=len(chunks)) as ex:
        parts = list(ex.map(_run_one, enumerate(chunks)))
    combined = pd.concat(parts, ignore_index=True)
    (out_dir / "output").mkdir(parents=True, exist_ok=True)
    combined.to_csv(out_dir / "output" / f"{out_prefix}.assoc.txt", sep="\t", index=False)
    shutil.rmtree(chunk_dir, ignore_errors=True)
    return combined


def run_parity(run_dir_str, do_plink=True, do_gemma=True, gemma_workers=1):
    run_dir = Path(run_dir_str).resolve()
    manifest_path = run_dir / "postqc_manifest.json"
    if not manifest_path.exists():
        raise FileNotFoundError(f"postqc_manifest.json not found in {run_dir}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    files = {
        k: (v if os.path.isabs(v) else str((REPO_ROOT / v).resolve()))
        for k, v in manifest["files"].items()
    }

    res_csvs = sorted(run_dir.glob("*_gwas_results.csv"))
    if not res_csvs:
        raise FileNotFoundError(f"No *_gwas_results.csv found in {run_dir}")
    res_df = pd.read_csv(res_csvs[0])

    out_dir = REPO_ROOT / "benchmarks" / "results" / f"parity_{run_dir.name}"
    out_dir.mkdir(parents=True, exist_ok=True)
    report = {"run_dir": str(run_dir), "export_mode": manifest.get("export_mode"), "results": {}}

    # D3: PLINK parity (Naive + PCA) on matched postqc bfile
    if do_plink:
        plink_bin = r_blink_wrapper.find_plink() or shutil.which("plink")
        if not plink_bin:
            raise FileNotFoundError("PLINK 1.9 binary not found")

        # 1) Naive GLM
        pl_naive_pfx = out_dir / "plink_naive"
        subprocess.run([
            plink_bin, "--bfile", files["plink_prefix"],
            "--pheno", files["pheno"], "--linear", "--allow-no-sex", "--out", str(pl_naive_pfx),
        ], check=True)
        pl_n_df = pd.read_csv(f"{pl_naive_pfx}.assoc.linear", sep=r"\s+")
        if "TEST" in pl_n_df.columns:
            pl_n_df = pl_n_df[pl_n_df["TEST"] == "ADD"]
        m_n = res_df.merge(pl_n_df, left_on="SNP_ID", right_on="SNP", suffixes=("_custom", "_plink"))
        report["results"]["plink_naive"] = parity_metrics(
            m_n["P"].values, m_n["p_value_naive"].values, m_n["SNP_ID"].values, m_n["SNP_ID"].values
        )

        # 2) PCA-GLM with --covar postqc_pcs.txt
        pcs_df = pd.read_csv(files["pcs"], sep="\t")
        if pcs_df.shape[1] > 2:
            pl_pca_pfx = out_dir / "plink_pca"
            subprocess.run([
                plink_bin, "--bfile", files["plink_prefix"],
                "--pheno", files["pheno"], "--covar", files["pcs"],
                "--linear", "hide-covar", "--allow-no-sex", "--out", str(pl_pca_pfx),
            ], check=True)
            pl_p_df = pd.read_csv(f"{pl_pca_pfx}.assoc.linear", sep=r"\s+")
            if "TEST" in pl_p_df.columns:
                pl_p_df = pl_p_df[pl_p_df["TEST"] == "ADD"]
            m_p = res_df.merge(pl_p_df, left_on="SNP_ID", right_on="SNP")
            report["results"]["plink_pca"] = parity_metrics(
                m_p["P"].values, m_p["p_value_pca"].values, m_p["SNP_ID"].values, m_p["SNP_ID"].values
            )

    # D4: GEMMA parity with matched GRM (-k postqc_GRM.txt) AND unmatched (-gk 1)
    if do_gemma:
        gemma_bin = shutil.which("gemma")
        if not gemma_bin:
            raise FileNotFoundError("gemma executable not found")
        if "p_value_lmm" not in res_df.columns:
            raise RuntimeError("p_value_lmm not present in pipeline results CSV")

        # 1) Matched GRM + matched PCs (-c)
        gm_m_df = _run_gemma_lmm(
            gemma_bin, files["plink_prefix"], files["gemma_pheno"],
            files["grm"], files["gemma_covar"], "gemma_matched", out_dir, workers=gemma_workers,
        )
        mg_m = res_df.merge(gm_m_df, left_on="SNP_ID", right_on="rs")
        report["results"]["gemma_matched_K_and_PCs"] = parity_metrics(
            mg_m["p_wald"].values, mg_m["p_value_lmm"].values, mg_m["SNP_ID"].values, mg_m["SNP_ID"].values
        )

        # 2) Unmatched GEMMA centered IBS (-gk 1) + PCs for comparison context
        subprocess.run([
            gemma_bin, "-bfile", files["plink_prefix"],
            "-p", files["gemma_pheno"], "-gk", "1", "-o", "gemma_ibs_kin",
        ], cwd=out_dir, check=True)
        gm_u_df = _run_gemma_lmm(
            gemma_bin, files["plink_prefix"], files["gemma_pheno"],
            str(out_dir / "output" / "gemma_ibs_kin.cXX.txt"), files["gemma_covar"],
            "gemma_unmatched_ibs", out_dir, workers=gemma_workers,
        )
        mg_u = res_df.merge(gm_u_df, left_on="SNP_ID", right_on="rs")
        report["results"]["gemma_unmatched_IBS"] = parity_metrics(
            mg_u["p_wald"].values, mg_u["p_value_lmm"].values, mg_u["SNP_ID"].values, mg_u["SNP_ID"].values
        )

    out_json = out_dir / "parity_summary.json"
    out_json.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2))
    print(f"Saved parity summary -> {out_json}")


def run_scale_sim(n_samples=10000, n_snps=1000000, threads=16, svpal=1e-5, seed=42):
    """Stage G5: Synthetic 10k x 1M scalability benchmark for Fast3VmrMLM via shared R runner."""
    out_dir = REPO_ROOT / "benchmarks" / "results" / f"sim_{n_samples}x{n_snps}"
    out_dir.mkdir(parents=True, exist_ok=True)
    bed_prefix = out_dir / "sim_geno"
    plink_bin = r_blink_wrapper.find_plink() or shutil.which("plink")
    if not plink_bin:
        raise FileNotFoundError("PLINK 1.9 executable required to generate synthetic bfile via --dummy")

    t_gen0 = time.perf_counter()
    if not Path(f"{bed_prefix}.bed").exists():
        print(f"Generating synthetic {n_samples} x {n_snps} PLINK binary dataset via {plink_bin} --dummy...")
        subprocess.run([
            plink_bin, "--dummy", str(n_samples), str(n_snps), "0.01", "0.0",
            "--seed", str(seed), "--make-bed", "--out", str(bed_prefix),
        ], check=True)
    t_gen = time.perf_counter() - t_gen0

    # Assign 12 chromosomes proportionally in .bim so chromosome coordinates resemble a realistic genome
    bim_path = Path(f"{bed_prefix}.bim")
    bim_df = pd.read_csv(bim_path, sep="\t", header=None, names=["chr", "snp", "cm", "pos", "a1", "a2"])
    n_chr = 12
    idx = np.arange(len(bim_df))
    bim_df["chr"] = ((idx * n_chr) // len(bim_df)) + 1
    bim_df["pos"] = ((idx % (len(bim_df) // n_chr + 1)) + 1) * 100
    bim_df.to_csv(bim_path, sep="\t", header=False, index=False)

    # Plant 5 additive causal QTLs directly from packed genotypes so signal recovery can also be reported
    fam_df = pd.read_csv(f"{bed_prefix}.fam", sep=r"\s+", header=None, names=["FID", "IID", "P", "M", "S", "PH"])
    sample_ids = fam_df["IID"].astype(str).tolist()
    rng = np.random.default_rng(seed)

    # Read 5 dispersed SNP columns quickly via BED byte offsets
    nbytes_per_snp = (n_samples + 3) // 4
    planted_snps = [int((k + 0.5) * n_snps / 5) for k in range(5)]
    y = rng.normal(0.0, 1.0, size=n_samples)
    decode = {0: 0.0, 1: np.nan, 2: 1.0, 3: 2.0}
    with open(f"{bed_prefix}.bed", "rb") as fb:
        for j in planted_snps:
            fb.seek(3 + j * nbytes_per_snp)
            raw = fb.read(nbytes_per_snp)
            g = np.zeros(n_samples, dtype=np.float64)
            for i in range(n_samples):
                code = (raw[i >> 2] >> (2 * (i & 3))) & 0b11
                g[i] = decode[code]
            m = np.nanmean(g)
            g = np.where(np.isnan(g), m, g)
            y += 0.6 * (g - g.mean()) / (g.std() + 1e-12)

    pheno_f3 = out_dir / "sim_fast3_pheno.csv"
    pd.DataFrame({"<Phenotype>": sample_ids, "SimTrait": y}).to_csv(pheno_f3, index=False)

    # Provide 3 synthetic PCs
    pcs_mat = rng.normal(0.0, 0.02, size=(n_samples, 3))
    pcs_f3 = out_dir / "sim_fast3_pcs.csv"
    pcs_df = pd.DataFrame(pcs_mat, columns=["pc_1", "pc_2", "pc_3"])
    pcs_df.insert(0, "<pca>", sample_ids)
    pcs_df.to_csv(pcs_f3, index=False)

    r_exec = r_blink_wrapper.find_rscript(method="fast3vmrmlm")
    script_path = REPO_ROOT / "run_blink.R"
    out_pfx = out_dir / "sim_fast3"
    cmd = [
        r_exec, str(script_path),
        "--geno_bed", str(bed_prefix),
        "--pheno", str(pheno_f3),
        "--fast3_pheno", str(pheno_f3),
        "--fast3_pcs", str(pcs_f3),
        "--out", str(out_pfx),
        "--trait", "SimTrait",
        "--method", "fast3vmrmlm",
        "--threads", str(threads),
        "--svpal", str(svpal),
        "--svrad", "20000",
        "--svmlod", "3.0",
        "--strict_native", "1",
    ]
    wall_s, peak_rss_mb = run_with_os_rss(cmd)

    qtn_file = Path(f"{out_pfx}_fast3vmrmlm_qtn_results.csv")
    qtns = pd.read_csv(qtn_file, float_precision="round_trip") if qtn_file.exists() else pd.DataFrame()
    planted_ids = set(bim_df.iloc[planted_snps]["snp"].astype(str))
    recovered = int(len(set(qtns["SNP"].astype(str)) & planted_ids)) if not qtns.empty and "SNP" in qtns.columns else 0

    summary = {
        "benchmark": "Simulated Synthetic Scalability Test (Fast3VmrMLM)",
        "n_samples": int(n_samples),
        "n_snps": int(n_snps),
        "threads": int(threads),
        "svpal": float(svpal),
        "synth_gen_seconds": round(t_gen, 2),
        "fast3_wall_seconds": round(wall_s, 2),
        "fast3_peak_rss_mb": round(peak_rss_mb, 2),
        "fast3_peak_rss_gb": round(peak_rss_mb / 1024.0, 3),
        "qtns_detected": int(len(qtns)),
        "planted_qtns": sorted(planted_ids),
        "planted_qtns_exact_recovered": recovered,
    }
    (out_dir / "scale_sim_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


def main():
    p = argparse.ArgumentParser(description="Submission Parity (D3-D5) & Synthetic Scalability (G5) Runner")
    p.add_argument("--mode", choices=["parity", "scale-sim"], required=True)
    p.add_argument("--run-dir", help="Path to frozen CustomGWAS run directory with postqc_manifest.json")
    p.add_argument("--no-plink", action="store_true")
    p.add_argument("--no-gemma", action="store_true")
    p.add_argument("--gemma-workers", type=int, default=1)
    p.add_argument("--n-samples", type=int, default=10000)
    p.add_argument("--n-snps", type=int, default=1000000)
    p.add_argument("--threads", type=int, default=16)
    p.add_argument("--svpal", type=float, default=1e-5)
    args = p.parse_args()

    if args.mode == "parity":
        if not args.run_dir:
            p.error("--run-dir is required for --mode parity")
        run_parity(args.run_dir, do_plink=not args.no_plink, do_gemma=not args.no_gemma, gemma_workers=args.gemma_workers)
    else:
        run_scale_sim(
            n_samples=args.n_samples, n_snps=args.n_snps, threads=args.threads, svpal=args.svpal
        )


if __name__ == "__main__":
    main()
