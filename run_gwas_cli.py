#!/usr/bin/env python3
"""
CLI wrapper for GWAS Pipeline v3.
Dynamically extracts default parameters from the configuration cell of
GWAS_Pipeline_v3.ipynb (single source of truth), merges YAML/JSON or CLI
overrides, validates keys, and executes the notebook non-interactively
with all artifacts (including the executed notebook) routed inside runs/.

Usage:
    python run_gwas_cli.py --config revision_configs/ft10.yaml
    python run_gwas_cli.py --config revision_configs/ft10.yaml --dry-run
    python run_gwas_cli.py --template --out gwas_config_template.yaml
"""

import argparse
import ast
import datetime
import json
import os
import subprocess
import sys
import tempfile

try:
    import nbformat
except ImportError:
    nbformat = None

CONFIG_START_MARKER = "# --- USER CONFIGURATION START ---"
CONFIG_END_MARKER = "# --- USER CONFIGURATION END ---"


def _eval_ast_node(node, env):
    """Safely evaluate simple configuration expressions without executing arbitrary code."""
    if isinstance(node, ast.Constant):
        return node.value
    if isinstance(node, ast.Name):
        if node.id in env:
            return env[node.id]
        raise ValueError(f"Unresolved variable reference '{node.id}' in config block")
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.USub, ast.UAdd)):
        val = _eval_ast_node(node.operand, env)
        return -val if isinstance(node.op, ast.USub) else +val
    if isinstance(node, ast.List):
        return [_eval_ast_node(elt, env) for elt in node.elts]
    if isinstance(node, ast.Tuple):
        return tuple(_eval_ast_node(elt, env) for elt in node.elts)
    if isinstance(node, ast.Dict):
        return {
            _eval_ast_node(k, env): _eval_ast_node(v, env)
            for k, v in zip(node.keys, node.values)
        }
    return ast.literal_eval(node)


def extract_notebook_defaults(notebook_path="GWAS_Pipeline_v3.ipynb"):
    """Parse the delimited USER CONFIGURATION block from the notebook using AST."""
    if nbformat is None:
        raise RuntimeError("nbformat is required to inspect the notebook configuration cell.")
    with open(notebook_path, "r", encoding="utf-8") as fh:
        nb = nbformat.read(fh, as_version=4)

    cfg_cell = None
    for cell in nb.cells:
        if cell.cell_type == "code" and CONFIG_START_MARKER in cell.source:
            cfg_cell = cell
            break
    if cfg_cell is None:
        raise RuntimeError(
            f"Could not locate delimited configuration block ({CONFIG_START_MARKER}) in {notebook_path}"
        )

    src = cfg_cell.source
    start_idx = src.index(CONFIG_START_MARKER) + len(CONFIG_START_MARKER)
    if CONFIG_END_MARKER not in src:
        raise RuntimeError(f"Missing {CONFIG_END_MARKER} marker in configuration cell.")
    end_idx = src.index(CONFIG_END_MARKER)
    block = src[start_idx:end_idx]

    tree = ast.parse(block, filename=notebook_path)
    defaults = {}
    for stmt in tree.body:
        if isinstance(stmt, ast.Assign):
            if len(stmt.targets) != 1 or not isinstance(stmt.targets[0], ast.Name):
                raise RuntimeError(f"Unsupported assignment form in config block at line {stmt.lineno}")
            key = stmt.targets[0].id
            defaults[key] = _eval_ast_node(stmt.value, defaults)
        elif isinstance(stmt, ast.AnnAssign) and isinstance(stmt.target, ast.Name) and stmt.value is not None:
            key = stmt.target.id
            defaults[key] = _eval_ast_node(stmt.value, defaults)
        elif isinstance(stmt, ast.Expr) and isinstance(stmt.value, ast.Constant) and isinstance(stmt.value.value, str):
            continue
        else:
            raise RuntimeError(
                f"Only plain variable assignments are allowed between {CONFIG_START_MARKER} and {CONFIG_END_MARKER}; "
                f"found {type(stmt).__name__} at line {stmt.lineno}"
            )
    return defaults


def load_config(path):
    """Load config overrides from YAML or JSON file."""
    if path.endswith((".yml", ".yaml")):
        try:
            import yaml
        except ImportError:
            print("ERROR: pyyaml not installed. Install with: pip install pyyaml", file=sys.stderr)
            sys.exit(1)
        with open(path, "r", encoding="utf-8") as fh:
            data = yaml.safe_load(fh)
        return {} if data is None else data
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def validate_override_keys(overrides, valid_keys):
    """Fail loudly if config specifies keys unknown to the notebook Config cell."""
    unknown = sorted(set(overrides.keys()) - set(valid_keys))
    if not unknown:
        return
    hints = []
    if "RUN_EMMAX" in unknown:
        hints.append("RUN_EMMAX was removed (use RUN_LMM for the single P3D/EMMAX mixed model)")
    if "RUN_LABEL" in unknown:
        hints.append("use OUTPUT_PREFIX in YAML/notebook Config cell rather than RUN_LABEL")
    hint_msg = f" Hints: {'; '.join(hints)}." if hints else ""
    raise ValueError(
        f"Unknown configuration key(s) not defined in notebook Config cell: {unknown}.{hint_msg}"
    )


def resolve_run_paths(config):
    """Mirror notebook path normalization so every artifact sits inside runs/<RUN_LABEL>/."""
    user_prefix = str(config.get("OUTPUT_PREFIX", "GWAS_v3_output")).strip()
    runs_root = str(config.get("RUNS_ROOT", "runs")).strip() or "runs"
    auto_ts = bool(config.get("AUTO_TIMESTAMP_RUN_LABEL", True))
    ts_fmt = str(config.get("RUN_LABEL_TIMESTAMP_FORMAT", "%Y%m%d_%H%M%S"))

    if os.path.dirname(user_prefix):
        parent_dir = os.path.dirname(user_prefix)
        base_label = os.path.basename(user_prefix)
    else:
        parent_dir = runs_root
        base_label = user_prefix

    run_label = f"{base_label}_{datetime.datetime.now().strftime(ts_fmt)}" if auto_ts else base_label
    output_dir = os.path.join(parent_dir, run_label)
    output_prefix = os.path.join(output_dir, run_label)
    log_file_path = f"{output_prefix}_pipeline.log"
    return {
        "RUN_LABEL": run_label,
        "OUTPUT_DIR": output_dir,
        "OUTPUT_PREFIX": output_prefix,
        "LOG_FILE_PATH": log_file_path,
    }


def _build_override_cell_source(config, run_paths, notebook_dir, cli_keys):
    """Build injected code cell overriding Config cell parameters before execution."""
    lines = [
        "# Auto-generated by run_gwas_cli.py -- DO NOT EDIT",
        f"_CLI_NOTEBOOK_DIR = {repr(notebook_dir)}",
        "import os as _os, sys as _sys",
        "if _CLI_NOTEBOOK_DIR not in _sys.path:",
        "    _sys.path.insert(0, _CLI_NOTEBOOK_DIR)",
        "_os.chdir(_CLI_NOTEBOOK_DIR)",
    ]
    for key in sorted(config.keys()):
        lines.append(f"{key} = {repr(config[key])}")

    # Pin derived paths so notebook Cell 5 writes everything (and CLI metadata) to one folder.
    lines.extend([
        "AUTO_TIMESTAMP_RUN_LABEL = False",
        f"RUN_LABEL = {repr(run_paths['RUN_LABEL'])}",
        f"OUTPUT_DIR = {repr(run_paths['OUTPUT_DIR'])}",
        f"OUTPUT_PREFIX = {repr(run_paths['OUTPUT_PREFIX'])}",
        f"LOG_FILE_PATH = {repr(run_paths['LOG_FILE_PATH'])}",
        f"_CLI_OVERRIDDEN_KEYS = {repr(sorted(cli_keys))}",
        "_os.makedirs(OUTPUT_DIR, exist_ok=True)",
        "print(f'CLI overrides applied. Output directory: {_os.path.abspath(OUTPUT_DIR)}')",
    ])
    return "\n".join(lines)


def _create_overridden_notebook(notebook_path, config, run_paths, cli_keys):
    """Insert CLI override cell immediately after the notebook Config cell."""
    if nbformat is None:
        raise RuntimeError("nbformat is required for CLI execution.")
    with open(notebook_path, "r", encoding="utf-8") as fh:
        nb = nbformat.read(fh, as_version=4)

    cfg_idx = None
    for i, cell in enumerate(nb.cells):
        if cell.cell_type == "code" and CONFIG_START_MARKER in cell.source:
            cfg_idx = i
            break
    if cfg_idx is None:
        raise RuntimeError("Could not locate configuration cell in notebook.")

    notebook_dir = os.path.abspath(os.path.dirname(notebook_path) or ".")
    override_cell = nbformat.v4.new_code_cell(
        source=_build_override_cell_source(config, run_paths, notebook_dir, cli_keys)
    )
    nb.cells.insert(cfg_idx + 1, override_cell)

    fd, temp_path = tempfile.mkstemp(prefix="gwas_cli_", suffix=".ipynb")
    os.close(fd)
    with open(temp_path, "w", encoding="utf-8") as fh:
        nbformat.write(nb, fh)
    return temp_path


def run_with_cli_overrides(config, notebook_path="GWAS_Pipeline_v3.ipynb", timeout=14400, cli_keys=()):
    """Execute notebook headlessly; write executed notebook + resolved config inside run directory."""
    notebook_abs = os.path.abspath(notebook_path)
    notebook_dir = os.path.dirname(notebook_abs) or os.getcwd()
    run_paths = resolve_run_paths(config)

    output_dir_abs = os.path.join(notebook_dir, run_paths["OUTPUT_DIR"])
    os.makedirs(output_dir_abs, exist_ok=True)

    resolved_payload = {
        "resolved_at": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "notebook": os.path.basename(notebook_abs),
        "timeout_seconds": int(timeout),
        "cli_overridden_keys": sorted(cli_keys),
        "run_paths": run_paths,
        "parameters": config,
    }
    resolved_json_path = os.path.join(notebook_dir, f"{run_paths['OUTPUT_PREFIX']}_resolved_config.json")
    with open(resolved_json_path, "w", encoding="utf-8") as fh:
        json.dump(resolved_payload, fh, indent=2, default=str)

    exec_nb_name = f"{run_paths['RUN_LABEL']}_executed.ipynb"
    temp_nb = _create_overridden_notebook(notebook_abs, config, run_paths, cli_keys)
    try:
        cmd = [
            sys.executable, "-m", "jupyter", "nbconvert",
            "--to", "notebook", "--execute",
            f"--ExecutePreprocessor.timeout={int(timeout)}",
            temp_nb,
            "--output-dir", output_dir_abs,
            "--output", exec_nb_name,
        ]
        exec_nb_path = os.path.join(output_dir_abs, exec_nb_name)
        print(f"Resolved config  : {resolved_json_path}")
        print(f"Executing notebook -> {exec_nb_path} (timeout={timeout}s)")
        subprocess.run(cmd, check=True, cwd=notebook_dir)
        print(f"Done. Executed notebook: {exec_nb_path}")
        return output_dir_abs, exec_nb_path, resolved_json_path
    finally:
        try:
            os.remove(temp_nb)
        except OSError:
            pass


def generate_template_config(defaults, output_path="gwas_config_template.yaml"):
    """Write a clean template config matching notebook Config cell keys."""
    if output_path.endswith((".yml", ".yaml")):
        try:
            import yaml
            with open(output_path, "w", encoding="utf-8") as fh:
                yaml.dump(defaults, fh, default_flow_style=False, sort_keys=False)
        except ImportError:
            output_path = output_path.rsplit(".", 1)[0] + ".json"
            with open(output_path, "w", encoding="utf-8") as fh:
                json.dump(defaults, fh, indent=2)
    else:
        with open(output_path, "w", encoding="utf-8") as fh:
            json.dump(defaults, fh, indent=2)
    print(f"Template config written to: {output_path} ({len(defaults)} keys)")
    return output_path


def main():
    parser = argparse.ArgumentParser(
        description="GWAS Pipeline v3 -- Headless notebook runner (synced to Config cell)",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python run_gwas_cli.py --template -o gwas_config_template.yaml
  python run_gwas_cli.py --config revision_configs/ft10.yaml --dry-run
  python run_gwas_cli.py --config revision_configs/baap.yaml --timeout 21600
        """,
    )
    parser.add_argument("--config", type=str, help="Path to YAML/JSON config override file")
    parser.add_argument("--template", action="store_true", help="Generate template config file from notebook and exit")
    parser.add_argument("-o", "--out", type=str, default="gwas_config_template.yaml",
                        help="Output path for --template (default: gwas_config_template.yaml)")
    parser.add_argument("--notebook", type=str, default="GWAS_Pipeline_v3.ipynb",
                        help="Path to the main notebook (default: GWAS_Pipeline_v3.ipynb)")
    parser.add_argument("--timeout", type=int, default=14400,
                        help="Per-cell execution timeout in seconds (default: 14400)")
    parser.add_argument("--dry-run", action="store_true",
                        help="Validate keys and print resolved configuration without executing")

    # Quick CLI overrides
    parser.add_argument("--geno", type=str, help="Genotype file path (GENO_PATH)")
    parser.add_argument("--pheno", type=str, help="Phenotype file path (PHENO_PATH)")
    parser.add_argument("--format", type=str, choices=["csv", "plink", "vcf"], help="Genotype format (GENO_FORMAT)")
    parser.add_argument("--species", type=str, help="Species (SPECIES)")
    parser.add_argument("--trait-type", type=str, choices=["continuous", "binary"], help="Trait type (TRAIT_TYPE)")
    parser.add_argument("--trait-name", type=str, help="Phenotype column name (TRAIT_NAME)")
    parser.add_argument("--label", type=str, help="Run prefix/label (OUTPUT_PREFIX)")
    parser.add_argument("--maf", type=float, help="MAF threshold (MAF_THRESHOLD)")
    parser.add_argument("--pcs", type=int, help="Number of PCs (NUM_PCS; also sets AUTO_SELECT_PCS=False)")

    args = parser.parse_args()
    defaults = extract_notebook_defaults(args.notebook)

    if args.template:
        generate_template_config(defaults, output_path=args.out)
        return

    config = dict(defaults)
    overridden_keys = set()
    if args.config:
        file_config = load_config(args.config)
        validate_override_keys(file_config, defaults.keys())
        config.update(file_config)
        overridden_keys.update(file_config.keys())

    cli_map = {
        "GENO_PATH": args.geno,
        "PHENO_PATH": args.pheno,
        "GENO_FORMAT": args.format,
        "SPECIES": args.species,
        "TRAIT_TYPE": args.trait_type,
        "TRAIT_NAME": args.trait_name,
        "OUTPUT_PREFIX": args.label,
        "MAF_THRESHOLD": args.maf,
    }
    for k, v in cli_map.items():
        if v is not None:
            config[k] = v
            overridden_keys.add(k)
    if args.pcs is not None:
        config["NUM_PCS"] = args.pcs
        config["AUTO_SELECT_PCS"] = False
        overridden_keys.update(["NUM_PCS", "AUTO_SELECT_PCS"])

    if args.dry_run:
        preview = {
            "notebook": args.notebook,
            "timeout_seconds": int(args.timeout),
            "overridden_keys": sorted(overridden_keys),
            "resolved_run_paths": resolve_run_paths(config),
            "parameters": config,
        }
        print(json.dumps(preview, indent=2, default=str))
        return

    print("=" * 60)
    print("GWAS Pipeline v3 -- Notebook Headless Execution")
    print("=" * 60)
    print(f"  Notebook : {args.notebook}")
    print(f"  Genotype : {config['GENO_PATH']} ({config['GENO_FORMAT']})")
    print(f"  Phenotype: {config['PHENO_PATH']} [{config['TRAIT_NAME']}]")
    print(f"  Species  : {config['SPECIES']} ({config['TRAIT_TYPE']})")
    print(f"  Prefix   : {config['OUTPUT_PREFIX']}")
    print(f"  Timeout  : {args.timeout}s")
    print("=" * 60)

    run_with_cli_overrides(
        config,
        notebook_path=args.notebook,
        timeout=args.timeout,
        cli_keys=overridden_keys,
    )


if __name__ == "__main__":
    main()
