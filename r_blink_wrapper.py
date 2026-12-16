"""Python wrapper to prepare post-QC inputs and invoke `run_blink.R`.

Supports BLINK, FarmCPUpp/FarmCPU, mrMLM (FASTmrMLM), and Fast3VmrMLM.
"""

import argparse
import os
import subprocess
import sys
from pathlib import Path


def _is_plink19(exe_path):
    """Return True if exe_path runs cleanly on this OS/arch and looks like PLINK v1.9."""
    try:
        res = subprocess.run([str(exe_path), "--version"], capture_output=True, text=True, timeout=5)
        out = (res.stdout or "") + (res.stderr or "")
        return "v1.9" in out or "1.90" in out
    except Exception:
        return False


def _is_runnable(exe_path):
    """Return True if exe_path can execute on this host OS/architecture."""
    try:
        subprocess.run([str(exe_path), "--help"], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=5)
        return True
    except OSError:
        return False
    except Exception:
        return True


def find_plink():
    """Find a runnable PLINK 1.9 binary (preferring v1.9 over legacy v1.07)."""
    from shutil import which

    # Candidate names intentionally exclude plink2 because --recodeA is PLINK 1.x syntax.
    names = ["plink", "plink1.9", "plink_mac", "plink1", "p-link"]
    path_hits = []
    for nm in names:
        hit = which(nm)
        if hit:
            path_hits.append(hit)

    cwd = Path.cwd()
    for nm in names:
        cand = cwd / nm
        if cand.exists() and cand.is_file() and os.access(cand, os.X_OK):
            path_hits.append(str(cand))

    seen = []
    for hit in path_hits:
        if hit not in seen:
            seen.append(hit)

    # First pass: strictly prefer genuine PLINK 1.9
    for cand in seen:
        if _is_plink19(cand):
            return cand
    # Second pass: fallback to any runnable PLINK 1.x
    for cand in seen:
        if _is_runnable(cand):
            return cand
    return None


def find_rscript(r_executable="Rscript", method="blink", rscript_fast3=None):
    """Resolve the Rscript executable for the requested method."""
    from shutil import which

    m = str(method or "blink").strip().lower()
    if m == "fast3vmrmlm":
        fast3_cands = []
        if rscript_fast3:
            fast3_cands.append(str(rscript_fast3))
        if os.environ.get("FAST3_RSCRIPT"):
            fast3_cands.append(os.environ["FAST3_RSCRIPT"])
        fast3_cands.append("/opt/fast3-env/bin/Rscript")
        for cand in fast3_cands:
            resolved = cand if os.path.exists(cand) else which(cand)
            if resolved and os.access(resolved, os.X_OK):
                return resolved

    return which(str(r_executable))


def plink_to_raw(plink_prefix, out_prefix=None):
    """Convert PLINK binary prefix to --recodeA raw table (preserving NA missingness)."""
    plink = find_plink()
    if plink is None:
        raise FileNotFoundError("PLINK 1.x executable not found in PATH or workspace")
    if out_prefix is None:
        out_prefix = f"{plink_prefix}_to_raw"
    raw_path = f"{out_prefix}.raw"
    if os.path.exists(raw_path):
        return raw_path

    help_res = subprocess.run([plink, "--help"], capture_output=True, text=True, timeout=10)
    help_txt = (help_res.stdout or "") + (help_res.stderr or "")
    cmd = [plink]
    if "--noweb" in help_txt:
        cmd.append("--noweb")
    if "--allow-no-sex" in help_txt:
        cmd.append("--allow-no-sex")
    cmd.extend(["--bfile", str(plink_prefix), "--recodeA", "--out", str(out_prefix)])

    subprocess.run(cmd, check=True)
    if not os.path.exists(raw_path):
        raise FileNotFoundError(f"PLINK conversion failed, expected {raw_path}")
    return raw_path


def call_r_model(
    geno_input,
    pheno_csv,
    covar_csv,
    out_prefix,
    trait=None,
    chunk_size=2000,
    method="blink",
    r_executable="Rscript",
    rscript_fast3=None,
    strict_native=True,
    map_path=None,
    threads=1,
    geno_bed_prefix=None,
    fast3_pheno=None,
    fast3_pcs=None,
    svpal=None,
    svrad=20000,
    svmlod=3.0,
):
    """Invoke run_blink.R with exact coordinates, covariates, and thread settings."""
    rscript_path = find_rscript(r_executable, method=method, rscript_fast3=rscript_fast3)
    if not rscript_path:
        raise FileNotFoundError(f"{r_executable} not found in PATH; please install R and ensure it is available")

    script_path = Path(__file__).parent / "run_blink.R"
    if not script_path.exists():
        script_path = Path("run_blink.R")

    cmd = [
        rscript_path,
        str(script_path),
        "--pheno", str(pheno_csv),
        "--out", str(out_prefix),
        "--chunk_size", str(int(chunk_size)),
        "--method", str(method).lower(),
        "--threads", str(max(1, int(threads))),
    ]
    if geno_input:
        cmd.extend(["--geno_csv", str(geno_input)])
    if geno_bed_prefix:
        cmd.extend(["--geno_bed", str(geno_bed_prefix)])
    if map_path:
        cmd.extend(["--map", str(map_path)])
    if strict_native:
        cmd.extend(["--strict_native", "1"])
    if covar_csv:
        cmd.extend(["--covar", str(covar_csv)])
    if trait:
        cmd.extend(["--trait", str(trait)])
    if fast3_pheno:
        cmd.extend(["--fast3_pheno", str(fast3_pheno)])
    if fast3_pcs:
        cmd.extend(["--fast3_pcs", str(fast3_pcs)])
    if svpal is not None and str(svpal).lower() != "none" and str(svpal).strip() != "":
        cmd.extend(["--svpal", str(svpal)])
    if svrad is not None:
        cmd.extend(["--svrad", str(int(svrad))])
    if svmlod is not None:
        cmd.extend(["--svmlod", str(float(svmlod))])

    env = os.environ.copy()
    r_bin_dir = os.path.dirname(rscript_path)
    if r_bin_dir:
        env["PATH"] = f"{r_bin_dir}:{env.get('PATH', '')}"

    print("Calling Rscript:", " ".join(cmd))
    proc = subprocess.run(cmd, capture_output=True, text=True, env=env)
    if proc.stdout:
        print(proc.stdout)
    if proc.returncode != 0:
        if proc.stderr:
            print(proc.stderr, file=sys.stderr)
        raise RuntimeError(f"Rscript ({method}) failed with code {proc.returncode}")
    return proc


call_r_blink = call_r_model


def run(
    geno_path,
    geno_format,
    pheno_csv,
    covar_csv,
    out_prefix,
    trait=None,
    chunk_size=2000,
    method="blink",
    r_executable="Rscript",
    rscript_fast3=None,
    strict_native=True,
    map_path=None,
    threads=1,
    fast3_pheno=None,
    fast3_pcs=None,
    svpal=None,
    svrad=20000,
    svmlod=3.0,
):
    """Prepare genotype input (skipping --recodeA for Fast3VmrMLM PLINK inputs) and call R."""
    method_key = str(method).strip().lower()
    fmt_key = str(geno_format).strip().lower()

    geno_csv = None
    geno_bed_prefix = None

    if method_key == "fast3vmrmlm" and fmt_key == "plink":
        geno_bed_prefix = str(geno_path)
    elif fmt_key == "plink":
        out_dir = Path(out_prefix).parent
        cache_tag = Path(str(geno_path)).name
        cache_prefix = str(out_dir / f"_plink_raw_cache_{cache_tag}")
        print(f"Converting PLINK ({geno_path}) to raw format -> {cache_prefix}.raw")
        geno_csv = plink_to_raw(geno_path, cache_prefix)
    elif fmt_key == "csv":
        geno_csv = str(geno_path)
    else:
        raise ValueError(f"Unsupported GENO format for R bridge: {geno_format}")

    return call_r_model(
        geno_input=geno_csv,
        pheno_csv=pheno_csv,
        covar_csv=covar_csv,
        out_prefix=out_prefix,
        trait=trait,
        chunk_size=chunk_size,
        method=method_key,
        r_executable=r_executable,
        rscript_fast3=rscript_fast3,
        strict_native=strict_native,
        map_path=map_path,
        threads=threads,
        geno_bed_prefix=geno_bed_prefix,
        fast3_pheno=fast3_pheno,
        fast3_pcs=fast3_pcs,
        svpal=svpal,
        svrad=svrad,
        svmlod=svmlod,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--geno", required=True)
    p.add_argument("--format", default="plink")
    p.add_argument("--pheno", required=True)
    p.add_argument("--covar", default="")
    p.add_argument("--map", default="")
    p.add_argument("--out", required=True)
    p.add_argument("--trait", default="")
    p.add_argument("--chunk", type=int, default=2000)
    p.add_argument("--method", default="blink")
    p.add_argument("--rscript", default="Rscript")
    p.add_argument("--rscript-fast3", default="")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--fast3-pheno", default="")
    p.add_argument("--fast3-pcs", default="")
    p.add_argument("--svpal", default="")
    p.add_argument("--svrad", type=int, default=20000)
    p.add_argument("--svmlod", type=float, default=3.0)
    p.add_argument("--strict-native", action="store_true", help="Require native package method; disallow linear fallback")
    p.add_argument("--allow-fallback", action="store_true", help="Allow linear fallback if native package fails/unavailable")
    args = p.parse_args()
    run(
        geno_path=args.geno,
        geno_format=args.format,
        pheno_csv=args.pheno,
        covar_csv=args.covar or None,
        out_prefix=args.out,
        trait=args.trait or None,
        chunk_size=args.chunk,
        method=args.method,
        r_executable=args.rscript,
        rscript_fast3=args.rscript_fast3 or None,
        strict_native=(args.strict_native or (not args.allow_fallback)),
        map_path=args.map or None,
        threads=args.threads,
        fast3_pheno=args.fast3_pheno or None,
        fast3_pcs=args.fast3_pcs or None,
        svpal=args.svpal or None,
        svrad=args.svrad,
        svmlod=args.svmlod,
    )
