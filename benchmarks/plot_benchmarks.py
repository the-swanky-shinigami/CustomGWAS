#!/usr/bin/env python3
"""Generate publication-ready benchmark comparison plots from observed summary CSV/JSON outputs."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def plot_benchmark_panels(results_root: Path, out_dir: Path) -> None:
    """Create Fig 2 (GLM vs LMM runtime/RSS summary) and Fig 3 (50k/500k/2M scaling)."""
    glm_csv = results_root / "phase1_glm" / "glm_benchmark_summary.csv"
    lmm_csv = results_root / "phase2_lmm" / "lmm_benchmark_summary.csv"
    if not glm_csv.exists() or not lmm_csv.exists():
        raise FileNotFoundError(
            f"Missing benchmark summary CSVs under {results_root} (expected phase1_glm and phase2_lmm)."
        )

    glm_df = pd.read_csv(glm_csv)
    lmm_df = pd.read_csv(lmm_csv)
    out_dir.mkdir(parents=True, exist_ok=True)

    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial"],
        "axes.edgecolor": "#333333",
        "axes.linewidth": 1.0,
        "figure.dpi": 300,
    })

    # Figure 2: Side-by-side Wall-Clock Time and Peak RSS (BAAP 2M GLM & BAAP 500k LMM)
    glm_2m = glm_df.loc[glm_df["Dataset"] == "BAAP 2M"].iloc[0]
    lmm_500k = lmm_df.loc[lmm_df["Dataset"] == "BAAP 500k"].iloc[0]

    fig, (ax_time, ax_mem) = plt.subplots(1, 2, figsize=(12.2, 5.2))
    labels = ["Naive GLM\n(BAAP 2M SNPs)", "LMM\n(BAAP 500k SNPs)"]
    x = np.arange(len(labels))
    w = 0.25

    # Panel A: Wall time (+ CPU-s labels) with PLINK 2.00a6 in GLM group
    b_p1 = ax_time.bar(x[0] - w, float(glm_2m["PLINK_Time_s"]), w, label="PLINK 1.9 (1T)", color="#1f77b4", edgecolor="black", alpha=0.88)
    b_p2 = ax_time.bar(x[0], float(glm_2m["PLINK2_Time_s"]), w, label="PLINK 2.00a6 (24T)", color="#0ea5e9", edgecolor="black", alpha=0.88)
    b_cw = ax_time.bar(x[0] + w, float(glm_2m["CustomGWAS_Time_s"]), w, label="CustomGWAS (24-vCPU BLAS)", color="#ff7f0e", edgecolor="black", alpha=0.88)
    b_gm = ax_time.bar(x[1] - 0.17, float(lmm_500k["GEMMA_Total_Time_s"]), 0.34, label="GEMMA 0.98.5 (-gk 1 + -lmm 1)", color="#334155", edgecolor="black", alpha=0.88)
    b_cwl = ax_time.bar(x[1] + 0.17, float(lmm_500k["CustomGWAS_LMM_Time_s"]), 0.34, color="#ff7f0e", edgecolor="black", alpha=0.88)

    all_t = [
        (b_p1[0], float(glm_2m["PLINK_Time_s"]), float(glm_2m["PLINK_CPU_s"])),
        (b_p2[0], float(glm_2m["PLINK2_Time_s"]), float(glm_2m["PLINK2_CPU_s"])),
        (b_cw[0], float(glm_2m["CustomGWAS_Time_s"]), float(glm_2m["CustomGWAS_CPU_s"])),
        (b_gm[0], float(lmm_500k["GEMMA_Total_Time_s"]), float(lmm_500k["GEMMA_CPU_s"])),
        (b_cwl[0], float(lmm_500k["CustomGWAS_LMM_Time_s"]), float(lmm_500k["CustomGWAS_LMM_CPU_s"])),
    ]
    ax_time.set_ylabel("Wall-Clock Runtime (s)", fontsize=11, fontweight="bold")
    ax_time.set_title("A. Wall Time & Total CPU-Seconds (/usr/bin/time -v)", fontsize=11.5, fontweight="bold", pad=12)
    ax_time.set_xticks(x)
    ax_time.set_xticklabels(labels, fontsize=10, fontweight="bold")
    ax_time.set_ylim(0, max(v[1] for v in all_t) * 1.28)
    ax_time.grid(axis="y", linestyle="--", alpha=0.45)
    ax_time.spines["top"].set_visible(False)
    ax_time.spines["right"].set_visible(False)
    ax_time.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, fontsize=8.4)
    for rect, wt, ct in all_t:
        ax_time.annotate(f"{wt:.2f}s\n({ct:.0f} CPU-s)" if ct >= 10 else f"{wt:.2f}s\n({ct:.1f} CPU-s)",
                         xy=(rect.get_x() + rect.get_width() / 2, wt), xytext=(0, 4),
                         textcoords="offset points", ha="center", va="bottom", fontsize=7.6, fontweight="bold")

    # Panel B: Peak RSS
    m_p1 = ax_mem.bar(x[0] - w, float(glm_2m["PLINK_RSS_MB"]), w, color="#1f77b4", edgecolor="black", alpha=0.88)
    m_p2 = ax_mem.bar(x[0], float(glm_2m["PLINK2_RSS_MB"]), w, color="#0ea5e9", edgecolor="black", alpha=0.88)
    m_cw = ax_mem.bar(x[0] + w, float(glm_2m["CustomGWAS_RSS_MB"]), w, color="#ff7f0e", edgecolor="black", alpha=0.88)
    m_gm = ax_mem.bar(x[1] - 0.17, float(lmm_500k["GEMMA_Peak_RSS_MB"]), 0.34, color="#334155", edgecolor="black", alpha=0.88)
    m_cwl = ax_mem.bar(x[1] + 0.17, float(lmm_500k["CustomGWAS_LMM_RSS_MB"]), 0.34, color="#ff7f0e", edgecolor="black", alpha=0.88)

    all_m = [
        (m_p1[0], float(glm_2m["PLINK_RSS_MB"])),
        (m_p2[0], float(glm_2m["PLINK2_RSS_MB"])),
        (m_cw[0], float(glm_2m["CustomGWAS_RSS_MB"])),
        (m_gm[0], float(lmm_500k["GEMMA_Peak_RSS_MB"])),
        (m_cwl[0], float(lmm_500k["CustomGWAS_LMM_RSS_MB"])),
    ]
    ax_mem.set_ylabel("Peak Resident Memory RSS (MB, log scale)", fontsize=11, fontweight="bold")
    ax_mem.set_title("B. Peak Memory Footprint (/usr/bin/time -v)", fontsize=11.5, fontweight="bold", pad=12)
    ax_mem.set_xticks(x)
    ax_mem.set_xticklabels(labels, fontsize=10, fontweight="bold")
    ax_mem.set_yscale("log")
    ax_mem.set_ylim(50, max(v[1] for v in all_m) * 3.4)
    ax_mem.grid(axis="y", which="both", linestyle="--", alpha=0.4)
    ax_mem.spines["top"].set_visible(False)
    ax_mem.spines["right"].set_visible(False)
    for rect, mv in all_m:
        lbl = f"{mv / 1024:.2f} GB" if mv >= 1024 else f"{mv:.0f} MB"
        ax_mem.annotate(lbl, xy=(rect.get_x() + rect.get_width() / 2, mv), xytext=(0, 4),
                        textcoords="offset points", ha="center", va="bottom", fontsize=8.0, fontweight="bold")

    fig.suptitle("CustomGWAS vs. Native C++ Benchmarks (BAAP Panel, n = 247, 24-vCPU Container)", fontsize=13.0, fontweight="bold", y=0.98)
    plt.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(out_dir / "Figure_2_Benchmark_Comparison.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # Figure 3A: GLM Scaling across 50k / 500k / 2M SNPs (Time + RSS dual subplots)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.8))
    x_glm = np.arange(len(glm_df))
    ax1.plot(x_glm, glm_df["PLINK_Time_s"], marker="o", linewidth=2.2, color="#1f77b4", label="PLINK v1.9.3-dev (1 thread)")
    if "PLINK2_Time_s" in glm_df.columns and glm_df["PLINK2_Time_s"].notna().all():
        ax1.plot(x_glm, glm_df["PLINK2_Time_s"], marker="^", linewidth=2.2, color="#0ea5e9", label="PLINK v2.00a6 (--glm 24T)")
    ax1.plot(x_glm, glm_df["CustomGWAS_Time_s"], marker="s", linewidth=2.2, color="#ff7f0e", label="CustomGWAS FWL GLM (24-vCPU)")
    ax1.set_xticks(x_glm)
    ax1.set_xticklabels([f"{d}\n({s:,})" for d, s in zip(glm_df["Dataset"], glm_df["SNPs"])], fontsize=9.5)
    ax1.set_ylabel("Wall-Clock Runtime (s)", fontsize=10.5, fontweight="bold")
    ax1.set_title("GLM Runtime Scaling (n = 247)", fontsize=11.5, fontweight="bold")
    ax1.grid(True, linestyle="--", alpha=0.45)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(frameon=True, fontsize=8.5)
    for xi, (pt, ct) in enumerate(zip(glm_df["PLINK_Time_s"], glm_df["CustomGWAS_Time_s"])):
        ax1.annotate(f"{pt:.2f}s", (xi, pt), textcoords="offset points", xytext=(-10 if xi == 0 else 0, -14 if xi == 0 else 8), ha="center", fontsize=8.3, color="#1f77b4", fontweight="bold")
        ax1.annotate(f"{ct:.2f}s", (xi, ct), textcoords="offset points", xytext=(0, 8 if xi == 0 else -14), ha="center", fontsize=8.3, color="#d95f02", fontweight="bold")
    if "PLINK2_Time_s" in glm_df.columns and glm_df["PLINK2_Time_s"].notna().all():
        for xi, p2t in enumerate(glm_df["PLINK2_Time_s"]):
            ax1.annotate(f"{p2t:.2f}s", (xi, p2t), textcoords="offset points", xytext=(14 if xi == 0 else 12, -2 if xi == 0 else -4), ha="left", fontsize=8.0, color="#0284c7", fontweight="bold")
    ax1.set_ylim(-1.8, max(glm_df["PLINK_Time_s"].max(), glm_df["CustomGWAS_Time_s"].max()) * 1.25)

    ax2.plot(x_glm, glm_df["PLINK_RSS_MB"], marker="o", linewidth=2.2, color="#1f77b4", label="PLINK 1.9")
    if "PLINK2_RSS_MB" in glm_df.columns and glm_df["PLINK2_RSS_MB"].notna().all():
        ax2.plot(x_glm, glm_df["PLINK2_RSS_MB"], marker="^", linewidth=2.0, color="#0ea5e9", label="PLINK 2.00a6")
    ax2.plot(x_glm, glm_df["CustomGWAS_RSS_MB"], marker="s", linewidth=2.2, color="#ff7f0e", label="CustomGWAS FWL")
    ax2.set_yscale("log")
    ax2.set_xticks(x_glm)
    ax2.set_xticklabels([f"{d}\n({s:,})" for d, s in zip(glm_df["Dataset"], glm_df["SNPs"])], fontsize=9.5)
    ax2.set_ylabel("Peak RSS (MB, log scale)", fontsize=10.5, fontweight="bold")
    ax2.set_title("GLM Peak Memory Scaling (/usr/bin/time -v)", fontsize=11.5, fontweight="bold")
    ax2.grid(True, which="both", linestyle="--", alpha=0.4)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.legend(frameon=True, fontsize=8.3, loc="center right")
    ax2.set_ylim(10, glm_df["CustomGWAS_RSS_MB"].max() * 3.0)
    for xi, (pm, cm) in enumerate(zip(glm_df["PLINK_RSS_MB"], glm_df["CustomGWAS_RSS_MB"])):
        ax2.annotate(f"{pm:.1f} MB", (xi, pm), textcoords="offset points", xytext=(0, -13), ha="center", fontsize=8.0, color="#1f77b4", fontweight="bold")
        cm_lbl = f"{cm/1024:.2f} GB" if cm >= 1024 else f"{cm:.1f} MB"
        ax2.annotate(cm_lbl, (xi, cm), textcoords="offset points", xytext=(0, 8), ha="center", fontsize=8.3, color="#d95f02", fontweight="bold")

    plt.tight_layout()
    fig.savefig(out_dir / "Figure_3A_GLM_Scaling.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # Figure 3B: LMM Scaling across 50k / 500k SNPs
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 4.8))
    x_lmm = np.arange(len(lmm_df))
    w = 0.34
    r1 = ax1.bar(x_lmm - w / 2, lmm_df["GEMMA_Total_Time_s"], w, label="GEMMA 0.98.5 (-gk + -lmm 1)", color="#1f77b4", edgecolor="black", alpha=0.88)
    r2 = ax1.bar(x_lmm + w / 2, lmm_df["CustomGWAS_LMM_Time_s"], w, label="CustomGWAS P3D LMM", color="#2ca02c", edgecolor="black", alpha=0.88)
    ax1.set_xticks(x_lmm)
    ax1.set_xticklabels([f"{d}\n({s:,})" for d, s in zip(lmm_df["Dataset"], lmm_df["SNPs"])], fontsize=9.5)
    ax1.set_ylabel("Wall-Clock Runtime (s)", fontsize=10.5, fontweight="bold")
    ax1.set_title("LMM Runtime Scaling (n = 247)", fontsize=11.5, fontweight="bold")
    ax1.set_ylim(0, lmm_df["GEMMA_Total_Time_s"].max() * 1.25)
    ax1.grid(axis="y", linestyle="--", alpha=0.45)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.legend(frameon=True, fontsize=9)
    for rect in list(r1) + list(r2):
        h = rect.get_height()
        ax1.annotate(f"{h:.2f} s", xy=(rect.get_x() + rect.get_width() / 2, h), xytext=(0, 4),
                     textcoords="offset points", ha="center", va="bottom", fontsize=9, fontweight="bold")

    r3 = ax2.bar(x_lmm - w / 2, lmm_df["GEMMA_Peak_RSS_MB"], w, label="GEMMA 0.98.5", color="#1f77b4", edgecolor="black", alpha=0.88)
    r4 = ax2.bar(x_lmm + w / 2, lmm_df["CustomGWAS_LMM_RSS_MB"], w, label="CustomGWAS P3D LMM", color="#2ca02c", edgecolor="black", alpha=0.88)
    ax2.set_xticks(x_lmm)
    ax2.set_xticklabels([f"{d}\n({s:,})" for d, s in zip(lmm_df["Dataset"], lmm_df["SNPs"])], fontsize=9.5)
    ax2.set_ylabel("Peak RSS (MB)", fontsize=10.5, fontweight="bold")
    ax2.set_title("LMM Peak Memory (/usr/bin/time -v)", fontsize=11.5, fontweight="bold")
    ax2.set_ylim(0, lmm_df["CustomGWAS_LMM_RSS_MB"].max() * 1.22)
    ax2.grid(axis="y", linestyle="--", alpha=0.45)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    for rect in list(r3) + list(r4):
        h = rect.get_height()
        lbl = f"{h / 1024:.2f} GB" if h >= 1024 else f"{h:.1f} MB"
        ax2.annotate(lbl, xy=(rect.get_x() + rect.get_width() / 2, h), xytext=(0, 4),
                     textcoords="offset points", ha="center", va="bottom", fontsize=9, fontweight="bold")

    plt.tight_layout()
    fig.savefig(out_dir / "Figure_3B_LMM_Scaling.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    sim_json = results_root / "sim_10000x1000000" / "scale_sim_summary.json"
    if sim_json.exists():
        sim = json.loads(sim_json.read_text())
        print(f"Loaded simulation summary: {sim['n_samples']} samples x {sim['n_snps']:,} SNPs, "
              f"wall={sim['fast3_wall_seconds']}s, rss={sim['fast3_peak_rss_mb']} MB, "
              f"recovered={sim['planted_qtns_exact_recovered']}/5")
    print(f"Saved benchmark figures to {out_dir}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot CustomGWAS benchmark comparison figures.")
    default_root = Path(__file__).resolve().parent / "results"
    parser.add_argument("--results-root", type=Path, default=default_root)
    parser.add_argument("--out-dir", type=Path, default=default_root / "figures")
    args = parser.parse_args()
    plot_benchmark_panels(args.results_root, args.out_dir)


if __name__ == "__main__":
    main()
