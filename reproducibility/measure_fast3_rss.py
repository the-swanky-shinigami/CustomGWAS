#!/usr/bin/env python3
"""Measure standalone Fast3VmrMLM wall-clock time and GNU /usr/bin/time OS Peak RSS
across post-QC BAAP 2M (svpal=0.05) and 3KRG CULT_REPRO (svpal=0.01) cohorts.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

import r_blink_wrapper
from benchmarks.generate_benchmark import run_with_os_rss


def bench_fast3(run_dir: Path, trait: str, svpal: float, threads: int = 16) -> dict:
    manifest = json.loads((run_dir / "postqc_manifest.json").read_text(encoding="utf-8"))
    files = {
        k: (Path(v) if Path(v).is_absolute() else (REPO_ROOT / v).resolve())
        for k, v in manifest["files"].items()
    }
    r_exec = r_blink_wrapper.find_rscript(method="fast3vmrmlm")
    out_pfx = run_dir / "repro_fast3"
    cmd = [
        r_exec, str(REPO_ROOT / "run_blink.R"),
        "--geno_bed", str(files["plink_prefix"]),
        "--pheno", str(files["fast3_pheno"]),
        "--fast3_pheno", str(files["fast3_pheno"]),
        "--fast3_pcs", str(files["fast3_pcs"]),
        "--out", str(out_pfx),
        "--trait", trait,
        "--method", "fast3vmrmlm",
        "--threads", str(threads),
        "--svpal", str(svpal),
        "--svrad", "20000",
        "--svmlod", "3.0",
        "--strict_native", "1",
    ]
    wall_s, peak_rss_mb = run_with_os_rss(cmd)
    qtn_df = pd.read_csv(f"{out_pfx}_fast3vmrmlm_qtn_results.csv", float_precision="round_trip")
    return {
        "n_samples": int(manifest["n_samples"]),
        "n_snps": int(manifest["n_snps"]),
        "threads": int(threads),
        "svpal": float(svpal),
        "fast3_wall_seconds": round(wall_s, 2),
        "fast3_peak_rss_mb": round(peak_rss_mb, 1),
        "qtns": int(len(qtn_df)),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Benchmark Fast3VmrMLM OS Max RSS with explicit svpal")
    parser.add_argument("--baap-dir", type=Path, required=True)
    parser.add_argument("--kr3-dir", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=16)
    parser.add_argument("--out", type=Path, default=None)
    args = parser.parse_args()

    out = {
        "BAAP_2M": bench_fast3(args.baap_dir, "Mn1_AWD_Grain", svpal=0.05, threads=args.threads),
        "3KRG": bench_fast3(args.kr3_dir, "CULT_REPRO", svpal=0.01, threads=args.threads),
    }
    txt = json.dumps(out, indent=2)
    print(txt)
    if args.out is not None:
        args.out.write_text(txt, encoding="utf-8")


if __name__ == "__main__":
    main()
