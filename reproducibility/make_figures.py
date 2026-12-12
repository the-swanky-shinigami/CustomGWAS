#!/usr/bin/env python3
"""Generate publication-ready revised Figures 1, 4A/4B, 5A/5B, 6A/6B, and 7 from archived evidence."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
MGG_DIR = REPO_ROOT.parent
EVIDENCE_DIR = MGG_DIR / "evidence"
OUT_DIR = EVIDENCE_DIR / "figures"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial"],
    "axes.edgecolor": "#333333",
    "axes.linewidth": 0.9,
    "figure.dpi": 300,
})


def make_figure_1() -> None:
    """Create updated architectural workflow diagram matching revision features."""
    fig, ax = plt.subplots(figsize=(13.5, 5.4), dpi=240)
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 100)
    ax.axis("off")

    outer = FancyBboxPatch((1.5, 2.0), 97.0, 96.0, boxstyle="round,pad=0.3,rounding_size=1.2",
                           linewidth=1.1, edgecolor="#475569", facecolor="#ffffff")
    ax.add_patch(outer)

    ax.text(50, 93.2, "CustomGWAS v1.1 — Containerized End-to-End GWAS Architecture",
            ha="center", va="center", fontsize=14, fontweight="bold", color="#0f172a")
    ax.text(50, 88.2,
            "Single-Control Jupyter Notebook (GWAS_Pipeline_v3.ipynb)  •  ARM64/x86_64 Docker  •  Linux / macOS / Windows  •  Memory-Aware Modes",
            ha="center", va="center", fontsize=9.5, color="#334155")

    def draw_card(x, y, w, h, title, items, header_bg="#e2e8f0", body_bg="#f8fafc", edge="#334155", header_h=7.2):
        body = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.2,rounding_size=0.9",
                              linewidth=1.1, edgecolor=edge, facecolor=body_bg)
        ax.add_patch(body)
        hdr = FancyBboxPatch((x, y + h - header_h), w, header_h, boxstyle="round,pad=0.2,rounding_size=0.9",
                             linewidth=1.0, edgecolor=edge, facecolor=header_bg)
        ax.add_patch(hdr)
        ax.text(x + w / 2, y + h - header_h / 2, title, ha="center", va="center",
                fontsize=10.2, fontweight="bold", color="#0f172a")
        n_lines = len(items)
        top_y = y + h - header_h - 3.1
        step = (h - header_h - 6.8) / max(n_lines - 1, 1)
        for i, (bullet, detail) in enumerate(items):
            yy = top_y - i * step
            ax.text(x + 1.8, yy, f"• {bullet}", ha="left", va="center", fontsize=8.8, fontweight="bold", color="#1e293b")
            if detail:
                ax.text(x + 2.8, yy - 2.6, detail, ha="left", va="center", fontsize=8.0, color="#475569")

    draw_card(
        4.0, 52.0, 24.5, 31.0,
        "1. INPUT & ALIGNMENT",
        [
            ("Genotype Matrices", "VCF, PLINK (.bed/.bim/.fam), CSV"),
            ("Phenotypes & Covariates", "Strict sample intersection & checks"),
            ("Pre-QC Summary", "Skewness diagnostics (Shapiro-Wilk)"),
        ],
        header_bg="#cbd5e1", body_bg="#f8fafc"
    )
    draw_card(
        33.5, 52.0, 32.5, 31.0,
        "2. QUALITY CONTROL & IMPUTATION",
        [
            ("Sample & Marker QC", "Call-rate, Het ±N SD, MAF & HWE filters"),
            ("Phenotype Transform", "Optional Box-Cox / Log sensitivity"),
            ("Missing Imputation", "Mean / Median / KNN or Beagle 5.5"),
        ],
        header_bg="#cbd5e1", body_bg="#f8fafc"
    )
    draw_card(
        71.0, 52.0, 25.0, 31.0,
        "3. STRUCTURE & KINSHIP",
        [
            ("LD Pruning & PCA", "Horn's Parallel Analysis or fixed PCs"),
            ("Kinship Matrix (GRM)", "VanRaden allele-freq scaled K"),
            ("Post-QC PLINK Export", "Synced bundle + aligned PCs/map"),
        ],
        header_bg="#bae6fd", body_bg="#f0f9ff", edge="#0369a1"
    )

    model_outer = FancyBboxPatch((4.0, 8.0), 43.0, 36.0, boxstyle="round,pad=0.2,rounding_size=0.9",
                                 linewidth=1.1, edgecolor="#334155", facecolor="#f1f5f9")
    ax.add_patch(model_outer)
    model_hdr = FancyBboxPatch((4.0, 36.8), 43.0, 7.2, boxstyle="round,pad=0.2,rounding_size=0.9",
                               linewidth=1.0, edgecolor="#334155", facecolor="#dbeafe")
    ax.add_patch(model_hdr)
    ax.text(25.5, 40.4, "4. ASSOCIATION MODELING (9 MODELS)", ha="center", va="center",
            fontsize=10.2, fontweight="bold", color="#0f172a")

    py_box = FancyBboxPatch((5.5, 10.2), 19.3, 24.5, boxstyle="round,pad=0.2,rounding_size=0.7",
                            linewidth=0.9, edgecolor="#94a3b8", facecolor="#ffffff")
    ax.add_patch(py_box)
    ax.text(15.15, 32.0, "Python Core (gwas_models.py)", ha="center", va="center", fontsize=8.8, fontweight="bold", color="#1d4ed8")
    for idx, line in enumerate(["• Naive GLM (FWL OLS)", "• PCA-GLM (FWL OLS)", "• LMM (Single-δ P3D / REML)", "• LOCO-LMM (Per-chr $K_{-c}$)", "• Stepwise MLM (Cofactors)"]):
        ax.text(6.3, 27.6 - idx * 3.8, line, ha="left", va="center", fontsize=8.1, color="#1e293b")

    r_box = FancyBboxPatch((26.2, 10.2), 19.3, 24.5, boxstyle="round,pad=0.2,rounding_size=0.7",
                           linewidth=0.9, edgecolor="#94a3b8", facecolor="#ffffff")
    ax.add_patch(r_box)
    ax.text(35.85, 32.0, "R Ecosystem (run_blink.R)", ha="center", va="center", fontsize=8.8, fontweight="bold", color="#047857")
    for idx, line in enumerate(["• FarmCPUpp v1.2.0 (patched)", "• BLINK v0.1.0 (isolated)", "• mrMLM v5.0.1 (QTN-level)", "• Fast3VmrMLM v3.0 (R 4.3.3)", "  -> Direct PLINK + QTNs"]):
        ax.text(27.0, 27.6 - idx * 3.8, line, ha="left", va="center", fontsize=8.1, color="#1e293b")

    draw_card(
        51.0, 8.0, 22.0, 36.0,
        "5. POST-GWAS ANALYTICS",
        [
            ("Calibration & FDR", "λ_GC, Bonferroni & BH FDR"),
            ("LD Clumping", "Native Python r² clumping"),
            ("Gene Annotation", "Local GFF3 (0 bp+) or Ensembl"),
            ("Holdout PRS", "Clump-and-Threshold R²"),
        ],
        header_bg="#e2e8f0", body_bg="#f8fafc", header_h=7.2
    )
    draw_card(
        76.5, 8.0, 19.5, 36.0,
        "6. OUTPUTS & REPRO",
        [
            ("Unified Tables", "gwas_results + qtn_results"),
            ("Interactive HTML", "Plotly Manhattan/Zoom/LD"),
            ("Summary Report", "Automated PDF + Markdown"),
            ("Audit Provenance", "config_snapshot.json + SHA"),
        ],
        header_bg="#dcfce7", body_bg="#f0fdf4", edge="#15803d", header_h=7.2
    )

    arrow_kw = dict(arrowstyle="-|>,head_width=0.55,head_length=0.8", color="#334155", lw=1.6)
    ax.annotate("", xy=(33.3, 67.5), xytext=(28.7, 67.5), arrowprops=arrow_kw)
    ax.annotate("", xy=(70.8, 67.5), xytext=(66.2, 67.5), arrowprops=arrow_kw)
    ax.plot([83.5, 83.5, 25.5, 25.5], [51.8, 47.6, 47.6, 44.6], color="#334155", lw=1.6)
    ax.annotate("", xy=(25.5, 44.2), xytext=(25.5, 45.2), arrowprops=arrow_kw)
    ax.annotate("", xy=(50.8, 26.0), xytext=(47.2, 26.0), arrowprops=arrow_kw)
    ax.annotate("", xy=(76.3, 26.0), xytext=(73.2, 26.0), arrowprops=arrow_kw)

    plt.tight_layout(pad=0.2)
    fig.savefig(OUT_DIR / "Figure_1_Workflow.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def quantile_qq_points(pvals: np.ndarray, n_grid: int = 3500, n_tail: int = 2000):
    p = np.asarray(pvals, dtype=np.float64)
    p = p[np.isfinite(p) & (p > 0)]
    n = len(p)
    obs = np.sort(-np.log10(np.clip(p, 1e-300, 1.0)))[::-1]
    exp = -np.log10((np.arange(1, n + 1) - 0.5) / n)
    if n <= n_grid + n_tail:
        return exp, obs
    tail_idx = np.arange(0, n_tail)
    body_idx = np.unique(np.linspace(n_tail, n - 1, n_grid, dtype=int))
    idx = np.concatenate([tail_idx, body_idx])
    return exp[idx], obs[idx]


def make_qq_plot(df: pd.DataFrame, model_specs: list[tuple[str, str, str, str]], lambdas: dict[str, float],
                 title: str, out_path: Path, note: str | None = None) -> None:
    fig, ax = plt.subplots(figsize=(6.6, 5.8), dpi=300)
    max_exp = 0.0
    max_obs = 0.0
    for col, key, disp_label, color in model_specs:
        if col not in df.columns:
            continue
        p = df[col].dropna().to_numpy(dtype=np.float64)
        exp, obs = quantile_qq_points(p)
        max_exp = max(max_exp, float(exp.max()))
        max_obs = max(max_obs, float(obs.max()))
        lam = lambdas[key]
        ax.plot(exp, obs, ".", markersize=3.2, alpha=0.82, color=color,
                label=f"{disp_label} ($\\lambda_{{GC}}$ = {lam:.3f})")

    ax.plot([0, max_exp], [0, max_exp], "--", color="#111111", lw=1.2, label="Expected Null ($y = x$)")
    ax.set_xlabel("Expected $-\\log_{10}(P)$", fontsize=11, fontweight="bold")
    ax.set_ylabel("Observed $-\\log_{10}(P)$", fontsize=11, fontweight="bold")
    ax.set_title(title, fontsize=11.3, fontweight="bold", pad=10)
    ax.set_xlim(0, max_exp * 1.04)
    ax.set_ylim(0, min(max_obs * 1.06, 22.0) if max_obs > 25.0 else max_obs * 1.06)
    if note:
        ax.text(0.97, 0.04, note, transform=ax.transAxes,
                ha="right", va="bottom", fontsize=7.8, color="#334155",
                bbox=dict(boxstyle="round,pad=0.3", facecolor="#f8fafc", edgecolor="#cbd5e1", alpha=0.94))
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, fontsize=8.3, markerscale=2.4)
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    plt.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_manhattan_plot(df: pd.DataFrame, p_col: str, title: str, out_path: Path,
                        highlights: list[dict], bonf_p: float, sugg_p: float = 1e-5,
                        thin_below: float | None = 1.3, extra_box: str | None = None) -> None:
    sub = df[["SNP_ID", "chrom", "pos", p_col]].dropna().copy()
    sub["chrom"] = sub["chrom"].astype(int)
    sub["pos"] = sub["pos"].astype(np.int64)
    sub = sub.sort_values(["chrom", "pos"]).reset_index(drop=True)
    sub["neglog10"] = -np.log10(np.clip(sub[p_col].to_numpy(dtype=np.float64), 1e-300, 1.0))

    chroms = sorted(sub["chrom"].unique())
    offset = 0
    offsets = {}
    centers = {}
    gap = int(sub["pos"].max() * 0.03)
    for c in chroms:
        cmax = int(sub.loc[sub["chrom"] == c, "pos"].max())
        offsets[c] = offset
        centers[c] = offset + cmax / 2.0
        offset += cmax + gap
    sub["cum_pos"] = sub["pos"] + sub["chrom"].map(offsets)

    if thin_below is not None and len(sub) > 300_000:
        hi = sub[sub["neglog10"] >= thin_below]
        lo = sub[sub["neglog10"] < thin_below].iloc[::4]
        plot_df = pd.concat([hi, lo], ignore_index=True)
    else:
        plot_df = sub

    fig, ax = plt.subplots(figsize=(11.5, 4.6), dpi=300)
    palette = ["#2563eb", "#0f766e"]
    for idx, c in enumerate(chroms):
        mask = plot_df["chrom"] == c
        ax.scatter(plot_df.loc[mask, "cum_pos"], plot_df.loc[mask, "neglog10"],
                   s=7 if len(sub) < 400_000 else 5, color=palette[idx % 2],
                   alpha=0.72, linewidths=0, rasterized=True)

    bonf_y = -np.log10(bonf_p)
    sugg_y = -np.log10(sugg_p)
    ax.axhline(bonf_y, color="#dc2626", linestyle="--", lw=1.2, label=f"Bonferroni ($P = {bonf_p:.2e}$)")
    ax.axhline(sugg_y, color="#64748b", linestyle=":", lw=1.1, label=f"Suggestive ($P = {sugg_p:.0e}$)")

    ymax = max(float(sub["neglog10"].max()) * 1.36, bonf_y * 1.24)
    for h in highlights:
        m = sub[sub["SNP_ID"] == h["snp"]]
        if m.empty:
            continue
        row = m.iloc[0]
        cx, cy = float(row["cum_pos"]), float(row["neglog10"])
        ax.scatter([cx], [cy], s=42, color=h.get("color", "#dc2626"), edgecolor="black", linewidth=0.7, zorder=6)
        ax.annotate(
            h["label"].format(p=row[p_col], neg=cy),
            xy=(cx, cy),
            xytext=h.get("xytext", (12, 12)),
            textcoords="offset points",
            fontsize=8.3,
            fontweight="bold",
            color="#0f172a",
            ha=h.get("ha", "left"),
            bbox=dict(boxstyle="round,pad=0.25", facecolor="#fffbeb" if h.get("color") == "#d97706" else "#fef2f2",
                      edgecolor=h.get("color", "#dc2626"), alpha=0.95),
            arrowprops=dict(arrowstyle="->", color=h.get("color", "#dc2626"), lw=1.0),
            zorder=7,
        )

    if extra_box:
        ax.text(0.99, 0.96, extra_box, transform=ax.transAxes, ha="right", va="top",
                fontsize=8.2, color="#1e293b",
                bbox=dict(boxstyle="round,pad=0.35", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.94))

    ax.set_xticks([centers[c] for c in chroms])
    ax.set_xticklabels([f"Chr{c}" if len(chroms) <= 6 else f"{c}" for c in chroms], fontsize=9.5, fontweight="bold")
    ax.set_xlabel("Chromosome", fontsize=11, fontweight="bold")
    ax.set_ylabel("$-\\log_{10}(P)$", fontsize=11, fontweight="bold")
    ax.set_title(title, fontsize=12, fontweight="bold", pad=10)
    ax.set_xlim(-gap * 0.5, offset - gap * 0.5)
    ax.set_ylim(0, ymax)
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, fontsize=8.8)
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    plt.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_parity_hexbin(x_vals: np.ndarray, y_vals: np.ndarray, x_label: str, y_label: str,
                       title: str, stats_lines: list[str], out_path: Path) -> None:
    fig, ax = plt.subplots(figsize=(6.3, 5.8), dpi=300)
    lim_max = float(max(x_vals.max(), y_vals.max())) * 1.04
    hb = ax.hexbin(x_vals, y_vals, gridsize=90, bins="log", cmap="viridis", mincnt=1, linewidths=0.1)
    cb = fig.colorbar(hb, ax=ax, pad=0.02, shrink=0.86)
    cb.set_label("$\\log_{10}(\\mathrm{SNP\\ Count})$", fontsize=9.5, fontweight="bold")

    ax.plot([0, lim_max], [0, lim_max], "--", color="#ef4444", lw=1.4, label="Identity ($y = x$)")
    ax.set_xlim(-0.05, lim_max)
    ax.set_ylim(-0.05, lim_max)
    ax.set_xlabel(x_label, fontsize=10.5, fontweight="bold")
    ax.set_ylabel(y_label, fontsize=10.5, fontweight="bold")
    ax.set_title(title, fontsize=11.5, fontweight="bold", pad=10)
    ax.text(0.04, 0.96, "\n".join(stats_lines), transform=ax.transAxes, ha="left", va="top",
            fontsize=8.6, color="#0f172a", family="monospace",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor="#64748b", alpha=0.94))
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=9.0)
    ax.grid(True, linestyle="--", alpha=0.3)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    plt.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_figure_7(baap_qtn: pd.DataFrame, kr3_gwas: pd.DataFrame, kr3_qtn: pd.DataFrame,
                  fast3_rss: dict, sim_sum: dict, kr3_mrmlm_s: float, baap_mrmlm_s: float) -> None:
    fig, (ax_a, ax_b, ax_c) = plt.subplots(1, 3, figsize=(16.5, 5.4), dpi=300,
                                           gridspec_kw={"width_ratios": [1.1, 1.15, 1.05], "wspace": 0.30})

    baap_mr = baap_qtn[baap_qtn["Model"] == "MRMLM"].copy()
    baap_f3 = baap_qtn[baap_qtn["Model"] == "FAST3VMRMLM"].copy()
    ax_a.scatter(baap_mr["chrom"] - 0.14, baap_mr["lod"], s=45, color="#1d4ed8", marker="^",
                 edgecolor="black", lw=0.5, label=f"mrMLM ({len(baap_mr)} QTNs)", zorder=4)
    ax_a.scatter(baap_f3["chrom"] + 0.14, baap_f3["lod"], s=48, color="#dc2626", marker="o",
                 edgecolor="black", lw=0.5, label=f"Fast3VmrMLM ({len(baap_f3)} QTNs, svpal=0.05)", zorder=5)
    ax_a.axhline(3.0, color="#64748b", linestyle="--", lw=1.0, label="LOD = 3.0")

    ep3 = baap_f3.loc[baap_f3["SNP_ID"] == "2:9037997"].iloc[0]
    chr11 = baap_f3.loc[baap_f3["SNP_ID"] == "11:13170766"].iloc[0]
    chr10_mr = baap_mr.loc[baap_mr["SNP_ID"] == "10:10324902"].iloc[0]
    hak1 = baap_f3.loc[baap_f3["SNP_ID"] == "4:19890872"].iloc[0]
    ax_a.annotate(f"2:9037997 (EP3)\nJoint LOD={ep3['lod']:.1f}", (ep3["chrom"] + 0.14, ep3["lod"]),
                  xytext=(12, -16), textcoords="offset points", fontsize=7.8, fontweight="bold",
                  arrowprops=dict(arrowstyle="->", lw=0.8, color="#dc2626"))
    ax_a.annotate(f"11:13170766\nLOD={chr11['lod']:.1f}", (chr11["chrom"] + 0.14, chr11["lod"]),
                  xytext=(-65, 6), textcoords="offset points", fontsize=7.8, fontweight="bold",
                  arrowprops=dict(arrowstyle="->", lw=0.8, color="#dc2626"))
    ax_a.annotate(f"10:10324902\nLOD={chr10_mr['lod']:.2f}", (chr10_mr["chrom"] - 0.14, chr10_mr["lod"]),
                  xytext=(-70, 20), textcoords="offset points", fontsize=7.6, color="#1d4ed8", fontweight="bold",
                  arrowprops=dict(arrowstyle="->", lw=0.8, color="#1d4ed8"))
    ax_a.annotate("HAK1 (4:19.89M)", (hak1["chrom"] + 0.14, hak1["lod"]),
                  xytext=(-42, 34), textcoords="offset points", fontsize=7.5, color="#7f1d1d", fontweight="bold",
                  arrowprops=dict(arrowstyle="->", lw=0.7, color="#7f1d1d"))
    ax_a.set_xticks(range(1, 13))
    ax_a.set_xlabel("Rice Chromosome (BAAP 2M)", fontsize=10, fontweight="bold")
    ax_a.set_ylabel("Joint Multi-Locus LOD Score", fontsize=10, fontweight="bold")
    ax_a.set_title("A. BAAP 2M QTN Detection (LOD >= 3)", fontsize=11, fontweight="bold", pad=10)
    ax_a.set_ylim(0, 142)
    ax_a.legend(loc="upper right", fontsize=7.7, frameon=True, facecolor="white", framealpha=0.94)
    ax_a.grid(axis="y", linestyle="--", alpha=0.35)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)

    c1 = kr3_gwas[(kr3_gwas["chrom"] == 1) & (kr3_gwas["pos"] >= 35_000_000) & (kr3_gwas["pos"] <= 43_000_000)].copy()
    c1["pos_mb"] = c1["pos"] / 1e6
    c1["neg_loco"] = -np.log10(np.clip(c1["p_value_loco"], 1e-300, 1.0))
    ax_b.scatter(c1["pos_mb"], c1["neg_loco"], s=13, color="#0f766e", alpha=0.76, label="LOCO-LMM ($\\lambda$=1.078)")
    osbt_row = c1.loc[c1["pos"] == 39548506].iloc[0]
    os01_row = c1.loc[c1["pos"] == 39123162].iloc[0]
    ax_b.scatter([osbt_row["pos_mb"], os01_row["pos_mb"]], [osbt_row["neg_loco"], os01_row["neg_loco"]],
                 s=46, color="#dc2626", edgecolor="black", lw=0.7, zorder=5)
    ax_b.axhline(-np.log10(0.05 / len(kr3_gwas)), color="#dc2626", linestyle="--", lw=1.1, label="Bonf. ($3.06\\times10^{-7}$)")
    ax_b.annotate(f"OsBT (39.55 Mb, 0 bp)\nP_LOCO={osbt_row['p_value_loco']:.2e}\nmrMLM LOD=11.26",
                  (osbt_row["pos_mb"], osbt_row["neg_loco"]), xytext=(-132, -22), textcoords="offset points",
                  fontsize=7.6, fontweight="bold", bbox=dict(boxstyle="round,pad=0.22", facecolor="#fef2f2", edgecolor="#dc2626"),
                  arrowprops=dict(arrowstyle="->", color="#dc2626", lw=0.9))
    ax_b.annotate("Os01g0899425\n(39.12 Mb)", (os01_row["pos_mb"], os01_row["neg_loco"]),
                  xytext=(-86, 12), textcoords="offset points", fontsize=7.6, fontweight="bold",
                  arrowprops=dict(arrowstyle="->", color="#0f766e", lw=0.8))
    ax_b.text(0.03, 0.97,
              f"3KRG (n=1,466 × 164k, svpal=0.01)\nmrMLM: {len(kr3_qtn[kr3_qtn['Model']=='MRMLM'])} QTNs | Fast3: {len(kr3_qtn[kr3_qtn['Model']=='FAST3VMRMLM'])} QTNs\nOverlap: 4 (0 bp), 20 pairs (<=1 Mb)",
              transform=ax_b.transAxes, ha="left", va="top", fontsize=7.4,
              bbox=dict(boxstyle="round,pad=0.25", facecolor="#f8fafc", edgecolor="#94a3b8", alpha=0.94))
    ax_b.set_xlabel("Rice Chr 1 Position (Mb)", fontsize=10, fontweight="bold")
    ax_b.set_ylabel("$-\\log_{10}(P)$", fontsize=10, fontweight="bold")
    ax_b.set_title("B. 3KRG Chr 1 Signal & QTN Overlap", fontsize=11, fontweight="bold", pad=10)
    ax_b.set_ylim(0, max(c1["neg_loco"].max() * 1.44, 11.2))
    ax_b.legend(loc="upper right", fontsize=7.8, frameon=True, facecolor="white", framealpha=0.94)
    ax_b.grid(True, linestyle="--", alpha=0.35)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)

    cats = ["BAAP 2M\n(247×1.98M)", "3KRG\n(1,466×164k)", "Sim 10k×1M\n(10,000×1M)"]
    f3_x = np.array([0 - 0.17, 1 - 0.17, 2.0])
    f3_times = [fast3_rss["BAAP_2M"]["fast3_wall_seconds"], fast3_rss["3KRG"]["fast3_wall_seconds"], sim_sum["fast3_wall_seconds"]]
    f3_mem_gb = [fast3_rss["BAAP_2M"]["fast3_peak_rss_mb"] / 1024.0, fast3_rss["3KRG"]["fast3_peak_rss_mb"] / 1024.0, sim_sum["fast3_peak_rss_gb"]]
    mr_x = np.array([0 + 0.17, 1 + 0.17])
    mr_times = [baap_mrmlm_s, kr3_mrmlm_s]

    w = 0.34
    bars_f3 = ax_c.bar(f3_x, f3_times, w, color="#16a34a", edgecolor="black", alpha=0.88, label="Fast3VmrMLM Wall Time (s)")
    bars_mr = ax_c.bar(mr_x, mr_times, w, color="#2563eb", edgecolor="black", alpha=0.85, label="mrMLM Time (s)")
    ax_c.set_yscale("log")
    ax_c.set_ylim(10, 14000)
    ax_c.set_xticks([0, 1, 2])
    ax_c.set_xticklabels(cats, fontsize=8.8, fontweight="bold")
    ax_c.set_ylabel("Wall-Clock Runtime (s, log scale)", fontsize=10, fontweight="bold")
    ax_c.set_title("C. Fast3VmrMLM Scalability (OS Max RSS)", fontsize=11, fontweight="bold", pad=10)

    for i, b in enumerate(bars_f3):
        h = b.get_height()
        ax_c.annotate(f"{h:.1f}s\n({f3_mem_gb[i]:.2f} GB)", (b.get_x() + b.get_width() / 2, h),
                      xytext=(0, 5), textcoords="offset points", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#14532d")
    for b in bars_mr:
        h = b.get_height()
        ax_c.annotate(f"{h:.0f}s", (b.get_x() + b.get_width() / 2, h),
                      xytext=(0, 5), textcoords="offset points", ha="center", va="bottom", fontsize=8.0, fontweight="bold", color="#1e3a8a")

    ax_c.text(2.0, 245,
              f"Planted (0.6 SD):\n{sim_sum['planted_qtns_exact_recovered']}/5 exact\n(LOD 615–666)",
              ha="center", va="center", fontsize=7.4, fontweight="bold", color="#0f172a",
              bbox=dict(boxstyle="round,pad=0.25", facecolor="#f0fdf4", edgecolor="#14532d", alpha=0.95))
    ax_c.legend(loc="upper left", fontsize=8.0, frameon=True, facecolor="white", framealpha=0.94)
    ax_c.grid(axis="y", which="both", linestyle="--", alpha=0.35)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)

    fig.subplots_adjust(left=0.05, right=0.98, top=0.88, bottom=0.14, wspace=0.30)
    fig.savefig(OUT_DIR / "Figure_7_Multilocus_and_Scale.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    only_fig5_7 = "--only-updates" in sys.argv
    if not only_fig5_7:
        make_figure_1()
        ft_cfg = json.loads((EVIDENCE_DIR / "FT10_rev" / "config_snapshot.json").read_text())
        ft_df = pd.read_csv(EVIDENCE_DIR / "FT10_rev" / "FT10_raw_rev_20261211_122709_gwas_results.csv")
        make_qq_plot(
            ft_df,
            [
                ("p_value_naive", "Naive GLM", "Naive GLM", "#94a3b8"),
                ("p_value_pca", "PCA-GLM", "PCA-GLM", "#f59e0b"),
                ("p_value_lmm", "LMM", "LMM (Single-δ P3D)", "#2563eb"),
                ("p_value_loco", "LOCO-LMM", "LOCO-LMM", "#dc2626"),
            ],
            ft_cfg["lambda_values"],
            "A. Arabidopsis FT10 Comparative QQ Plot (n = 194, 203,813 SNPs)",
            OUT_DIR / "Figure_4A_FT10_QQ.png",
            note="Horn PA: 42 PCs retained (50 perms, 95th pct)"
        )
        make_manhattan_plot(
            ft_df, "p_value_loco",
            "B. Arabidopsis FT10 LOCO-LMM Manhattan Plot (Raw Trait, λ_GC = 0.977)",
            OUT_DIR / "Figure_4B_FT10_Manhattan.png",
            [
                {"snp": "Chr4_486261", "color": "#dc2626", "xytext": (14, -4), "ha": "left",
                 "label": "Chr4_486261 (P={p:.2e})\nAT4G01130 (0 bp); ~25 kb CPL3 / ~215 kb FRI"},
                {"snp": "Chr2_9494980", "color": "#d97706", "xytext": (14, 14), "ha": "left",
                 "label": "Chr2_9494980 (P={p:.2e})\n~85 kb upstream of SVP"},
            ],
            bonf_p=0.05 / len(ft_df), sugg_p=1e-5, thin_below=None,
            extra_box="Box-Cox sensitivity (Shapiro P=1e-4):\n2 loci (q=0.70): Chr4_486261 (P=6.91e-6)\n& Chr3_6216855 (P=5.69e-6, ~2.1 kb LST8-1)"
        )

    baap_cfg = json.loads((EVIDENCE_DIR / "BAAP_rev" / "config_snapshot.json").read_text())
    baap_df = pd.read_csv(
        EVIDENCE_DIR / "BAAP_rev" / "BAAP_rev_20261211_124311_gwas_results.csv",
        usecols=["SNP_ID", "chrom", "pos", "p_value_naive", "p_value_pca", "p_value_lmm",
                 "p_value_loco", "p_value_blink", "p_value_farmcpu"]
    )
    make_qq_plot(
        baap_df,
        [
            ("p_value_naive", "Naive GLM", "Naive GLM", "#94a3b8"),
            ("p_value_pca", "PCA-GLM", "PCA-GLM", "#f59e0b"),
            ("p_value_farmcpu", "FARMCPU", "FarmCPUpp (seqQTN=NULL, ≡PCA)", "#8b5cf6"),
            ("p_value_loco", "LOCO-LMM", "LOCO-LMM", "#0f766e"),
            ("p_value_blink", "BLINK", "BLINK (seqQTN=NULL, base)", "#ec4899"),
            ("p_value_lmm", "LMM", "LMM (Single-δ P3D)", "#2563eb"),
        ],
        baap_cfg["lambda_values"],
        "A. BAAP Rice 2M Comparative QQ Plot (n = 247, 1,983,910 SNPs)",
        OUT_DIR / "Figure_5A_BAAP_QQ.png",
        note="BLINK & FarmCPUpp selected 0 pseudo-QTNs (base PC scan);\nQTN-only mrMLM & Fast3VmrMLM excluded from λ_GC"
    )

    if not only_fig5_7:
        make_manhattan_plot(
            baap_df, "p_value_loco",
            "B. BAAP Rice Mn1_AWD_Grain LOCO-LMM Manhattan (1,983,910 SNPs, λ_GC = 1.022)",
            OUT_DIR / "Figure_5B_BAAP_Manhattan.png",
            [
                {"snp": "8:11078180", "color": "#dc2626", "xytext": (-35, 16), "ha": "center",
                 "label": "8:11078180 / 8:11078164\nP_LOCO={p:.2e} (Os08g0282200, 0 bp)"},
                {"snp": "4:19443586", "color": "#d97706", "xytext": (-40, 18), "ha": "center",
                 "label": "4:19443586 (P={p:.2e})\nChr4 19.44 Mb window"},
                {"snp": "10:10258364", "color": "#d97706", "xytext": (8, 12), "ha": "left",
                 "label": "10:10258364 (P={p:.2e})\nChr10 10.26 Mb (mrMLM 1.11e-10)"},
            ],
            bonf_p=0.05 / len(baap_df), sugg_p=1e-5, thin_below=1.3,
            extra_box="LMM lead: 8:11078180 (P=1.20e-6)\nPCA/FarmCPU/BLINK base scan: 8:11078164"
        )

        parity_dir = REPO_ROOT / "benchmarks" / "results" / "parity_BAAP_rev_20261211_124311"
        parity_sum = json.loads((EVIDENCE_DIR / "parity" / "BAAP" / "parity_summary.json").read_text())["results"]
        gls_baap = json.loads((EVIDENCE_DIR / "parity" / "BAAP" / "gls_null_cov_check.json").read_text())

        plink_naive = pd.read_csv(parity_dir / "plink_naive.assoc.linear", sep=r"\s+", usecols=["SNP", "P"])
        m_glm = baap_df[["SNP_ID", "p_value_naive"]].merge(plink_naive, left_on="SNP_ID", right_on="SNP", how="inner").dropna()
        x_plink = -np.log10(np.clip(m_glm["P"].to_numpy(dtype=np.float64), 1e-300, 1.0))
        y_custom_glm = -np.log10(np.clip(m_glm["p_value_naive"].to_numpy(dtype=np.float64), 1e-300, 1.0))
        pn = parity_sum["plink_naive"]
        make_parity_hexbin(
            x_plink, y_custom_glm,
            "PLINK v1.9.3-dev (--linear) $-\\log_{10}(P)$",
            "CustomGWAS Naive GLM (FWL) $-\\log_{10}(P)$",
            "A. GLM Printed-Precision Parity (BAAP 2M)",
            [
                f"Matched SNPs : {pn['n_matched']:,}",
                f"R^2 (-log10P): {pn['r2_neglog10P']:.10f}",
                f"Spearman rho : {pn['spearman_rho']:.9f}",
                f"Median |Δ|   : {pn['median_abs_delta_neglog10P']:.2e}",
                f"Max |Δ|      : {pn['max_abs_delta_neglog10P']:.2e}",
                f"Top-100 ovlp : {pn['top100_overlap']}/100",
            ],
            OUT_DIR / "Figure_6A_GLM_Parity.png",
        )
        del plink_naive, m_glm, x_plink, y_custom_glm

        gemma_df = pd.read_csv(parity_dir / "output" / "gemma_matched.assoc.txt", sep="\t", usecols=["rs", "p_wald"])
        m_lmm = baap_df[["SNP_ID", "p_value_lmm"]].merge(gemma_df, left_on="SNP_ID", right_on="rs", how="inner").dropna()
        x_gemma = -np.log10(np.clip(m_lmm["p_wald"].to_numpy(dtype=np.float64), 1e-300, 1.0))
        y_custom_lmm = -np.log10(np.clip(m_lmm["p_value_lmm"].to_numpy(dtype=np.float64), 1e-300, 1.0))
        gm = parity_sum["gemma_matched_K_and_PCs"]
        make_parity_hexbin(
            x_gemma, y_custom_lmm,
            "GEMMA 0.98.5 (-lmm 1, per-SNP REML, matched K+5 PCs) $-\\log_{10}(P)$",
            "CustomGWAS Single-δ P3D LMM $-\\log_{10}(P)$",
            "B. Mixed-Model P3D vs. Per-SNP REML (BAAP 2M)",
            [
                f"Matched SNPs : {gm['n_matched']:,}",
                f"R^2 (-log10P): {gm['r2_neglog10P']:.4f} (rho={gm['spearman_rho']:.4f})",
                f"Median |Δ|   : {gm['median_abs_delta_neglog10P']:.4f}",
                f"p99 / Max |Δ|: {gm['p99_abs_delta_neglog10P']:.3f} / {gm['max_abs_delta_neglog10P']:.3f}",
                f"λ GEMMA/Cust : {gm['lambda_ref']:.3f} / {gm['lambda_test']:.3f}",
                f"Exact GLS |Δ|: max={gls_baap['max_abs_delta_neglog10P']:.2e}",
            ],
            OUT_DIR / "Figure_6B_LMM_Parity.png",
        )
        del gemma_df, m_lmm, x_gemma, y_custom_lmm, baap_df

    baap_qtn = pd.read_csv(EVIDENCE_DIR / "BAAP_rev" / "BAAP_rev_20261211_124311_qtn_results.csv", float_precision="round_trip")
    kr3_gwas = pd.read_csv(EVIDENCE_DIR / "3KRG_rev" / "3KRG_rev_20261211_152536_gwas_results.csv",
                           usecols=["SNP_ID", "chrom", "pos", "p_value_lmm", "p_value_loco"])
    kr3_qtn = pd.read_csv(EVIDENCE_DIR / "3KRG_rev" / "3KRG_rev_20261211_152536_qtn_results.csv", float_precision="round_trip")
    kr3_cfg = json.loads((EVIDENCE_DIR / "3KRG_rev" / "config_snapshot.json").read_text())
    fast3_rss = json.loads((EVIDENCE_DIR / "sim_10k_1M" / "fast3_real_datasets_rss.json").read_text())
    sim_sum = json.loads((EVIDENCE_DIR / "sim_10k_1M" / "scale_sim_summary.json").read_text())
    baap_ext = {x["model"]: x["seconds"] for x in baap_cfg["external_model_status"] if "seconds" in x}
    kr3_ext = {x["model"]: x["seconds"] for x in kr3_cfg["external_model_status"] if "seconds" in x}

    make_figure_7(baap_qtn, kr3_gwas, kr3_qtn, fast3_rss, sim_sum, kr3_ext["MRMLM"], baap_ext["MRMLM"])
    print("Regenerated figures cleanly in", OUT_DIR)


if __name__ == "__main__":
    main()
