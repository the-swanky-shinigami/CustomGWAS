#!/usr/bin/env python3
"""Run final consistency, wording, py_compile, deliverable, and git gate checks."""

from __future__ import annotations

import py_compile
import re
import subprocess
from pathlib import Path

import docx
import openpyxl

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

    # 3. Stale numbers, factual errors, & wording checks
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
    cover_blob = (RESP / "Cover_Letter.md").read_text()
    bench_doc = (REPO_ROOT / "docs" / "benchmarking_details.md").read_text()

    for bad_num in ["31.63", "74.89", "166.07", "9,829", "9829", "2,514", "2514"]:
        assert bad_num not in xl_blob, f"Stale figure {bad_num} in Excel workbook"
        assert bad_num not in cover_blob, f"Stale figure {bad_num} in Cover_Letter.md"
        assert bad_num not in bench_doc, f"Stale figure {bad_num} in benchmarking_details.md"
    for bad_ms in ["8.41", "31.63", "74.89", "166.07", "9,829", "9829", "2,514", "2514"]:
        # 8.41 is only quoted in Section 2.6 explaining host->container re-timing shift
        if bad_ms != "8.41":
            assert bad_ms not in clean_blob, f"Stale figure {bad_ms} in manuscript"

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

    # 4. Git clean & v1.1-mgg tag verification
    gs = subprocess.check_output(["git", "-C", str(REPO_ROOT), "status", "--porcelain"], cwd=str(REPO_ROOT), text=True).strip()
    assert gs == "", f"Uncommitted changes in CustomGWAS_revision:\n{gs}"
    tags = subprocess.check_output(["git", "-C", str(REPO_ROOT), "tag", "-l", "v1.1-mgg"], cwd=str(REPO_ROOT), text=True).strip()
    assert tags == "v1.1-mgg", "Missing tag v1.1-mgg"

    if (BASE_ROOT / ".git").exists():
        root_gs = subprocess.check_output(["git", "-C", str(BASE_ROOT), "status", "--porcelain"], cwd=str(BASE_ROOT), text=True)
        bad_root = [ln for ln in root_gs.splitlines() if ln.strip() and "Major Revision MGG" not in ln]
        assert not bad_root, f"Root workspace modified outside Major Revision MGG: {bad_root}"

    print("ALL FINAL GATE CHECKS PASSED!")


if __name__ == "__main__":
    main()
