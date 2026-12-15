#!/usr/bin/env python3
"""Run final consistency, wording, py_compile, deliverable, and git gate checks."""

from __future__ import annotations

import json
import py_compile
import re
import subprocess
from pathlib import Path

import docx
import openpyxl
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
MGG_DIR = REPO_ROOT.parent
BASE_ROOT = MGG_DIR.parent
EVIDENCE = MGG_DIR / "evidence"
RESP = MGG_DIR / "response"


def main() -> None:
    # 1. Compile all Python modules across root, benchmarks/, and reproducibility/
    py_files = [
        REPO_ROOT / "gwas_models.py",
        REPO_ROOT / "gwas_analytics.py",
        REPO_ROOT / "interactive_plots.py",
        REPO_ROOT / "r_blink_wrapper.py",
        REPO_ROOT / "run_gwas_cli.py",
        REPO_ROOT / "benchmarks" / "generate_benchmark.py",
        REPO_ROOT / "benchmarks" / "generate_benchmark_phase2.py",
        REPO_ROOT / "benchmarks" / "plot_benchmarks.py",
        REPO_ROOT / "benchmarks" / "run_parity_and_scale.py",
        REPO_ROOT / "reproducibility" / "fwl_vs_statsmodels.py",
        REPO_ROOT / "reproducibility" / "gls_null_cov_check.py",
        REPO_ROOT / "reproducibility" / "measure_fast3_rss.py",
        REPO_ROOT / "reproducibility" / "make_figures.py",
        REPO_ROOT / "reproducibility" / "build_online_resource.py",
        REPO_ROOT / "reproducibility" / "build_manuscript.py",
        REPO_ROOT / "reproducibility" / "final_gate_audit.py",
    ]
    for pf in py_files:
        py_compile.compile(str(pf), doraise=True)
    print(f"Compiled {len(py_files)} Python files cleanly.")

    # 2. Verify deliverables and confirm broken _Tracked.docx is removed
    assert not (RESP / "CustomGWAS_Revised_MGG_Tracked.docx").exists(), "Remove flawed _Tracked.docx!"
    expected_resp = [
        RESP / "Online_Resource_Revised.xlsx",
        RESP / "CustomGWAS_Revised_MGG.docx",
        RESP / "Cover_Letter.md",
        RESP / "Cover_Letter.docx",
        RESP / "Point_by_Point_Response.md",
        RESP / "Point_by_Point_Response.docx",
        RESP / "Comment_to_Change_Map.md",
    ]
    for p in expected_resp:
        assert p.exists() and p.stat().st_size > 1000, f"Missing or tiny file: {p}"

    expected_figs = [
        "Figure_1_Workflow.png",
        "Figure_2_Benchmark_Comparison.png",
        "Figure_3A_GLM_Scaling.png",
        "Figure_3B_LMM_Scaling.png",
        "Figure_4A_FT10_QQ.png",
        "Figure_4B_FT10_Manhattan.png",
        "Figure_5A_BAAP_QQ.png",
        "Figure_5B_BAAP_Manhattan.png",
        "Figure_6A_GLM_Parity.png",
        "Figure_6B_LMM_Parity.png",
        "Figure_7_Multilocus_and_Scale.png",
    ]
    for f in expected_figs:
        fp = EVIDENCE / "figures" / f
        assert fp.exists() and fp.stat().st_size > 40_000, f"Missing/corrupt figure: {fp}"

    wb = openpyxl.load_workbook(RESP / "Online_Resource_Revised.xlsx")
    assert wb.sheetnames == ["S1", "S2", "S3"], f"Unexpected sheets: {wb.sheetnames}"

    # 3. Code guardrails for N1 (fixed-decimal P-value round_trip parsing + R scientific formatting)
    nb_src = (REPO_ROOT / "GWAS_Pipeline_v3.ipynb").read_text(encoding="utf-8")
    nb_obj = json.loads(nb_src)
    assert "cells" in nb_obj and len(nb_obj["cells"]) > 5, "Invalid GWAS_Pipeline_v3.ipynb JSON"
    assert "pd.read_csv(out_path, float_precision='round_trip')" in nb_src, (
        "GWAS_Pipeline_v3.ipynb missing float_precision='round_trip' on external R CSV ingestion"
    )
    r_src = (REPO_ROOT / "run_blink.R").read_text(encoding="utf-8")
    assert "write_gwas_csv" in r_src, "run_blink.R missing write_gwas_csv scientific-notation writer"
    assert r_src.count("write.csv(") == 1, f"Unexpected direct write.csv calls in run_blink.R ({r_src.count('write.csv(')})"
    for py_qtn_reader in [
        REPO_ROOT / "reproducibility" / "measure_fast3_rss.py",
        REPO_ROOT / "benchmarks" / "run_parity_and_scale.py",
        REPO_ROOT / "reproducibility" / "make_figures.py",
    ]:
        assert 'float_precision="round_trip"' in py_qtn_reader.read_text(encoding="utf-8"), (
            f"{py_qtn_reader.name} missing float_precision='round_trip' on QTN CSV read"
        )

    # 4. Stale numbers, numeric recomputation checks (N1, N2, N3, N4), & wording checks
    clean_doc = docx.Document(RESP / "CustomGWAS_Revised_MGG.docx")
    clean_blob = "\n".join(
        [p.text for p in clean_doc.paragraphs]
        + [c.text for t in clean_doc.tables for row in t.rows for c in row.cells]
    )
    xl_blob = "\n".join(
        str(wb[s].cell(r, c).value or "")
        for s in wb.sheetnames
        for r in range(1, wb[s].max_row + 1)
        for c in range(1, wb[s].max_column + 1)
    )
    cover_blob = (RESP / "Cover_Letter.md").read_text(encoding="utf-8")
    resp_blob = (RESP / "Point_by_Point_Response.md").read_text(encoding="utf-8")
    cmap_blob = (RESP / "Comment_to_Change_Map.md").read_text(encoding="utf-8")
    bench_doc = (REPO_ROOT / "docs" / "benchmarking_details.md").read_text(encoding="utf-8")
    checklist_blob = (MGG_DIR / "MGG_Revision_Checklist.md").read_text(encoding="utf-8")

    for bad_num in ["31.63", "74.89", "166.07", "9,829", "9829", "2,514", "2514"]:
        assert bad_num not in xl_blob, f"Stale figure {bad_num} in Excel workbook"
        assert bad_num not in cover_blob, f"Stale figure {bad_num} in Cover_Letter.md"
        assert bad_num not in bench_doc, f"Stale figure {bad_num} in benchmarking_details.md"
    for bad_ms in ["9,829", "9829", "2,514", "2514"]:
        assert bad_ms not in clean_blob, f"Stale figure {bad_ms} in manuscript"
    # Legacy v1.0 timings may appear at most once in clean_blob inside the Section 2.6 v1.0->v1.1 disclosure paragraph
    for v10_tok in ["8.41", "31.63", "74.89", "166.07"]:
        pat = re.compile(rf"(?<!\d){re.escape(v10_tok)}(?!\d)")
        hits = [ln for ln in clean_blob.splitlines() if pat.search(ln)]
        assert len(hits) <= 1 and all("v1.0.0 submission reported" in ln for ln in hits), (
            f"Legacy v1.0 value {v10_tok} appeared outside Section 2.6 disclosure: {hits}"
        )

    # Recompute raw Fast3VmrMLM min P-values directly from evidence CSVs (N1 gate)
    baap_f3 = pd.read_csv(
        EVIDENCE / "BAAP_rev" / "BAAP_rev_20261211_124311_fast3vmrmlm_fast3vmrmlm_results.csv",
        float_precision="round_trip",
    )
    kr3_f3 = pd.read_csv(
        EVIDENCE / "3KRG_rev" / "3KRG_rev_20261211_152536_fast3vmrmlm_fast3vmrmlm_results.csv",
        float_precision="round_trip",
    )
    assert (baap_f3["p"] > 0).all() and len(baap_f3) == 30 and (baap_f3["p"] < 2.5e-8).sum() == 20
    assert (kr3_f3["p"] > 0).all() and len(kr3_f3) == 56 and (kr3_f3["p"] < 3.1e-7).sum() == 39
    baap_min_p_s = f"{float(baap_f3['p'].min()):.2e}"
    kr3_min_p_s = f"{float(kr3_f3['p'].min()):.2e}"
    assert baap_min_p_s == "2.04e-124" and kr3_min_p_s == "1.50e-32"
    assert baap_min_p_s in clean_blob and baap_min_p_s in xl_blob, "BAAP Fast3 min P missing"
    assert kr3_min_p_s in clean_blob and kr3_min_p_s in xl_blob, "3KRG Fast3 min P missing"
    for q_path, exp_n, exp_f3_min in [
        (EVIDENCE / "BAAP_rev" / "BAAP_rev_20261211_124311_qtn_results.csv", 51, "2.04e-124"),
        (EVIDENCE / "3KRG_rev" / "3KRG_rev_20261211_152536_qtn_results.csv", 94, "1.50e-32"),
    ]:
        q_unified = pd.read_csv(q_path)
        assert len(q_unified) == exp_n and (q_unified["p_value"] > 0).all(), f"Truncated p_value=0 in {q_path.name}"
        assert f"{float(q_unified.loc[q_unified['Model'] == 'FAST3VMRMLM', 'p_value'].min()):.2e}" == exp_f3_min

    # Assert 1e-300 appears ONLY on synthetic 10k x 1M contexts across all deliverables
    for label, txt in [
        ("manuscript", clean_blob),
        ("workbook", xl_blob),
        ("response", resp_blob),
        ("cover", cover_blob),
    ]:
        for ln in txt.splitlines():
            if "1e-300" in ln.lower():
                assert any(tok in ln.lower() for tok in ["synthetic", "10k", "10,000", "underflow", "planted"]), (
                    f"1e-300 used outside synthetic cohort in {label}: {ln}"
                )

    # Assert regenerated FWL / Exact GLS parity JSON values match manuscript, workbook, docs, response (N2 gate)
    fwl_check = json.loads((EVIDENCE / "benchmarks" / "fwl_vs_sm_ols_check.json").read_text())
    gls_ft = json.loads((EVIDENCE / "parity" / "FT10" / "gls_null_cov_check.json").read_text())
    gls_baap = json.loads((EVIDENCE / "parity" / "BAAP" / "gls_null_cov_check.json").read_text())
    fwl_p_s = f"{fwl_check['max_abs_delta_p']:.2e}"
    ft_gls_s = f"{gls_ft['max_abs_delta_neglog10P']:.2e}"
    baap_gls_s = f"{gls_baap['max_abs_delta_neglog10P']:.2e}"
    for target_blob_name, blob in [("manuscript", clean_blob), ("workbook", xl_blob)]:
        assert fwl_p_s in blob, f"FWL max_abs_delta_p {fwl_p_s} missing from {target_blob_name}"
        assert ft_gls_s in blob, f"FT10 GLS max {ft_gls_s} missing from {target_blob_name}"
        assert baap_gls_s in blob, f"BAAP GLS max {baap_gls_s} missing from {target_blob_name}"
        ft_n_str = f"{gls_ft['n_tested']:,}" if target_blob_name == "manuscript" else str(gls_ft["n_tested"])
        baap_n_str = f"{gls_baap['n_tested']:,}" if target_blob_name == "manuscript" else str(gls_baap["n_tested"])
        assert ft_n_str in blob, f"FT10 GLS n_tested {ft_n_str} missing from {target_blob_name}"
        assert baap_n_str in blob, f"BAAP GLS n_tested {baap_n_str} missing from {target_blob_name}"

    for stale_n234 in [
        "2.94e-14", "9.41e-14", "3.23e-9", "3.23×10⁻⁹", "1.07e-9", "1,120", "1120", "1.51e-10", "8.94e-11", "e1635d7",
        "11.146", "15.800", "20.121", "73.284", "13.48 GB", "Biological Validation: Arabidopsis FT10",
        "R² >= 0.999999999", "alt-homozygous", "independent of host changes", "exact unit confirmed from source", "biological validation across four datasets",
        "exact unit pending author confirmation", "exact unit pending source confirmation",
    ]:
        assert stale_n234 not in clean_blob, f"Stale value {stale_n234} in manuscript"
        assert stale_n234 not in xl_blob, f"Stale value {stale_n234} in workbook"
        assert stale_n234 not in cover_blob, f"Stale value {stale_n234} in Cover_Letter.md"
        assert stale_n234 not in resp_blob, f"Stale value {stale_n234} in Point_by_Point_Response.md"
        assert stale_n234 not in cmap_blob, f"Stale value {stale_n234} in Comment_to_Change_Map.md"
        assert stale_n234 not in bench_doc, f"Stale value {stale_n234} in benchmarking_details.md"
        assert stale_n234 not in checklist_blob, f"Stale value {stale_n234} in MGG_Revision_Checklist.md"
    assert "Enclosed for editorial evaluation" not in cover_blob, "Cover_Letter N4 phrasing not updated"

    # Recompute Table 3 / Phase 1 & 2 benchmark values directly from CSVs
    glm_df = pd.read_csv(EVIDENCE / "benchmarks" / "glm_benchmark_summary.csv")
    lmm_df = pd.read_csv(EVIDENCE / "benchmarks" / "lmm_benchmark_summary.csv")
    g2m = glm_df.loc[glm_df["Dataset"] == "BAAP 2M"].iloc[0]
    l500k = lmm_df.loc[lmm_df["Dataset"] == "BAAP 500k"].iloc[0]
    for tok in [
        f"{g2m['PLINK_Time_s']:.3f}", f"{g2m['PLINK2_Time_s']:.3f}", f"{g2m['CustomGWAS_Time_s']:.3f}",
        f"{g2m['CustomGWAS_CPU_s']:.2f}", f"{l500k['GEMMA_Total_Time_s']:.3f}", f"{l500k['CustomGWAS_LMM_Time_s']:.3f}",
        f"{l500k['CustomGWAS_LMM_CPU_s']:.2f}",
    ]:
        assert tok in clean_blob, f"Benchmark value {tok} missing from manuscript"
        assert tok in xl_blob, f"Benchmark value {tok} missing from workbook"
    for req_phrase in [
        "Statistical Calibration and Candidate-Proximity Audit: Arabidopsis FT10",
        "does not reproduce",
        "statsmodels.OLS loops",
        "PLINK v2.00a6",
        "MAF = 0.0668",
        "1.89e-8",
        "homozygotes for the major allele",
        "faster than PLINK 1.9",
        "slower than PLINK 2",
        "faster than GEMMA",
        "n × p × 8 bytes",
        "sha256:189b4a692738",
        "Alexandrov et al., 2015",
        "Mansueto et al., 2017",
        "culm length at reproductive stage in cm",
        "cult_repro",
        "CUST_REPRO",
        "Genesys PGR",
    ]:
        assert req_phrase in clean_blob, f"Required disclosure '{req_phrase}' missing from manuscript"
    assert "alt-homozygous" not in resp_blob and not re.search(r"0\.999999999(?!\d)", cover_blob) and "R² >= 0.999999992" in clean_blob

    for bad_phrase in [
        "PLINK clumping",
        "PLINK-based clumping",
        "EMMAX vs",
        "exact LMM",
        "exact mixed model implementation",
        "-gk 2",
        "PLINK2-simulated",
        "PLINK2 --dummy",
        "5 approx PCs",
        "four unmodified peer-reviewed R",
        "svpal=0.01 (default)",
    ]:
        assert bad_phrase.lower() not in clean_blob.lower(), f"Disallowed phrase '{bad_phrase}' in manuscript"
        assert bad_phrase.lower() not in xl_blob.lower(), f"Disallowed phrase '{bad_phrase}' in workbook"

    assert "--do-gls" not in (RESP / "Comment_to_Change_Map.md").read_text(), "Phantom flag in Change Map"

    # Verify PLINK parity is never described as floating-point precision
    for sent in re.split(r"\n+|(?<=[.!?])\s+", clean_blob):
        if "plink" in sent.lower() and "floating-point" in sent.lower():
            raise AssertionError(f"PLINK parity mislabeled as floating-point precision: {sent}")

    # Verify 'exact' occurrences in clean manuscript
    exact_hits = [m.group(0) for m in re.finditer(r".{0,35}exact.{0,35}", clean_blob, flags=re.IGNORECASE)]
    print(f"Audited {len(exact_hits)} occurrences of 'exact' in manuscript:")
    for h in exact_hits:
        print("  |", h.strip().replace("\n", " "))

    # 5. Git clean, v1.1-mgg tag verification, & checklist SHA match (N3)
    gs = subprocess.check_output(["git", "-C", str(REPO_ROOT), "status", "--porcelain"], cwd=str(REPO_ROOT), text=True).strip()
    assert gs == "", f"Uncommitted changes in CustomGWAS_revision:\n{gs}"
    tags = subprocess.check_output(["git", "-C", str(REPO_ROOT), "tag", "-l", "v1.1-mgg"], cwd=str(REPO_ROOT), text=True).strip()
    assert tags == "v1.1-mgg", "Missing tag v1.1-mgg"
    head_short = subprocess.check_output(["git", "-C", str(REPO_ROOT), "rev-parse", "--short", "HEAD"], cwd=str(REPO_ROOT), text=True).strip()
    tag_short = subprocess.check_output(["git", "-C", str(REPO_ROOT), "rev-parse", "--short", "v1.1-mgg^{}"], cwd=str(REPO_ROOT), text=True).strip()
    assert head_short == tag_short, f"v1.1-mgg tag ({tag_short}) does not point to HEAD ({head_short})"
    assert tag_short in checklist_blob, f"MGG_Revision_Checklist.md does not reference tag SHA {tag_short}"

    if (BASE_ROOT / ".git").exists():
        root_gs = subprocess.check_output(["git", "-C", str(BASE_ROOT), "status", "--porcelain"], cwd=str(BASE_ROOT), text=True)
        bad_root = [ln for ln in root_gs.splitlines() if ln.strip() and "Major Revision MGG" not in ln]
        assert not bad_root, f"Root workspace modified outside Major Revision MGG: {bad_root}"

    print("ALL FINAL GATE CHECKS PASSED!")


if __name__ == "__main__":
    main()
