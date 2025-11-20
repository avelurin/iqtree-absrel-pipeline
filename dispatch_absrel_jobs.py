#!/usr/bin/env python3
"""
Submit HyPhy aBSREL analyses to SLURM via slurm_absrel.sh.
Supports single-run, --srv Yes/No, or paired runs for both settings.
"""

import argparse
import os
import shlex
import subprocess
import sys
from pathlib import Path


DEFAULT_PATTERNS = ["*.aln*", "*.fa", "*.fasta", "*.fna", "*.phy", "*.phylip", "*.cds", "*.onesp"]
DEFAULT_TREE_TEMPLATE = "iqtree_runs/{stem}/{stem}.treefile"
DEFAULT_OUTPUT_TEMPLATE = "{stem}{srv_suffix}.absrel.json"


def parse_args():
    parser = argparse.ArgumentParser(
        description="Dispatch HyPhy aBSREL jobs across alignments.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument("-i", "--input", required=True, help="Alignment file or directory.")
    parser.add_argument(
        "-o",
        "--output-root",
        default="absrel_runs",
        help="Root directory to store aBSREL outputs (one subdir per alignment).",
    )
    parser.add_argument(
        "-s",
        "--script",
        default="slurm_absrel.sh",
        help="Path to the SLURM submission script.",
    )
    parser.add_argument(
        "--pattern",
        action="append",
        help="Glob pattern(s) when --input is a directory.",
    )
    parser.add_argument(
        "--recursive",
        action="store_true",
        help="Recursively search for alignments.",
    )
    parser.add_argument(
        "--tree-template",
        default=DEFAULT_TREE_TEMPLATE,
        help="Format string to locate tree files (fields: stem, name, parent).",
    )
    parser.add_argument(
        "--output-template",
        default=DEFAULT_OUTPUT_TEMPLATE,
        help="Filename template inside each output directory (fields: stem, name, srv, srv_suffix).",
    )
    parser.add_argument(
        "--srv-mode",
        choices=["Yes", "No", "Both", "yes", "no", "both"],
        default="Yes",
        help="Whether to run with SRV Yes, No, or both.",
    )
    parser.add_argument(
        "--srv-suffix-yes",
        default="_srv",
        help="Suffix injected into output filename template when --srv Yes.",
    )
    parser.add_argument(
        "--srv-suffix-no",
        default="_nosrv",
        help="Suffix injected into output filename template when --srv No.",
    )
    parser.add_argument(
        "--branches",
        default="All",
        help="Branch set passed to slurm_absrel.sh --branches.",
    )
    parser.add_argument(
        "--code",
        default="Universal",
        help="Genetic code passed to slurm_absrel.sh --code.",
    )
    parser.add_argument(
        "--syn-rates",
        type=int,
        help="Synonymous rate classes.",
    )
    parser.add_argument(
        "--multiple-hits",
        help="HyPhy multiple-hits option.",
    )
    parser.add_argument(
        "--cpus",
        type=int,
        default=16,
        help="Threads per job (forwarded to --cpus).",
    )
    parser.add_argument(
        "--apptainer-module",
        default="apptainer/1.4.3",
        help="Module to load in slurm_absrel.sh.",
    )
    parser.add_argument(
        "--singularity-image",
        help="Path to the Apptainer image (defaults to $singularity_image).",
    )
    parser.add_argument(
        "--bind",
        default="/scratch-scc:/scratch-scc",
        help="Bind mount string for Apptainer.",
    )
    parser.add_argument(
        "--jobs-log",
        help="Append job submissions to this TSV file.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Re-run even if the expected output file already exists.",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print sbatch commands without executing.",
    )
    parser.add_argument(
        "extra",
        nargs=argparse.REMAINDER,
        help="Arguments appended after --extra when invoking slurm_absrel.sh.",
    )
    return parser.parse_args()


def discover_alignments(input_path: Path, patterns, recursive):
    if input_path.is_file():
        return [input_path]
    if not input_path.is_dir():
        raise FileNotFoundError("Input path not found: {}".format(input_path))
    patterns = patterns or DEFAULT_PATTERNS
    results = []
    globber = Path.rglob if recursive else Path.glob
    seen = set()
    for pattern in patterns:
        for match in globber(input_path, pattern):
            if match.is_dir():
                continue
            resolved = match.resolve()
            if resolved not in seen:
                seen.add(resolved)
                results.append(resolved)
    return sorted(results)


def ensure_exists(path: Path, description: str):
    if not path.exists():
        raise FileNotFoundError("{} not found: {}".format(description, path))
    return path


def srv_list(mode):
    mode_lower = mode.lower()
    if mode_lower == "both":
        return ["Yes", "No"]
    if mode_lower == "yes":
        return ["Yes"]
    return ["No"]


def format_tree_path(template: str, alignment: Path):
    fields = {
        "stem": alignment.stem,
        "name": alignment.name,
        "parent": str(alignment.parent),
    }
    raw = template.format(**fields)
    return Path(raw).expanduser().resolve()


def format_output_path(output_dir: Path, template: str, alignment: Path, srv: str, suffix_yes: str, suffix_no: str):
    srv_suffix = suffix_yes if srv == "Yes" else suffix_no
    filename = template.format(
        stem=alignment.stem,
        name=alignment.name,
        srv=srv.lower(),
        srv_suffix=srv_suffix,
    )
    return (output_dir / filename).resolve()


def build_command(
    script_path,
    alignment,
    tree_path,
    output_path,
    srv,
    args,
    extra,
):
    cmd = [
        "sbatch",
        str(script_path),
        "--alignment",
        str(alignment),
        "--tree",
        str(tree_path),
        "--output",
        str(output_path),
        "--srv",
        srv,
        "--branches",
        args.branches,
        "--code",
        args.code,
        "--cpus",
        str(args.cpus),
        "--apptainer-module",
        args.apptainer_module,
        "--bind",
        args.bind,
    ]
    if args.syn_rates is not None:
        cmd.extend(["--syn-rates", str(args.syn_rates)])
    if args.multiple_hits:
        cmd.extend(["--multiple-hits", args.multiple_hits])
    if args.singularity_image:
        cmd.extend(["--singularity-image", args.singularity_image])
    if extra:
        cmd.append("--extra")
        cmd.extend(extra)
    return cmd


def submit_command(cmd, dry_run):
    printable = " ".join(shlex.quote(part) for part in cmd)
    if dry_run:
        print("[dry-run]", printable)
        return "DRY-RUN", printable
    result = subprocess.run(cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    job_id = parse_job_id(result.stdout)
    print("Submitted job {} -> {}".format(job_id, printable))
    return job_id, printable


def parse_job_id(text):
    for line in text.splitlines():
        if "Submitted batch job" in line:
            parts = line.strip().split()
            return parts[-1]
    raise RuntimeError("Could not parse sbatch output: {}".format(text.strip()))


def append_log(log_path: Path, rows):
    write_header = not log_path.exists()
    with log_path.open("a", encoding="utf-8") as handle:
        if write_header:
            handle.write("alignment\tsrv\ttree\toutput\tjob_id\tcommand\n")
        for row in rows:
            handle.write("\t".join(row) + "\n")


def main():
    args = parse_args()
    script_path = Path(args.script).expanduser().resolve()
    ensure_exists(script_path, "SLURM script")

    input_path = Path(args.input).expanduser().resolve()
    alignments = discover_alignments(input_path, args.pattern, args.recursive)
    if not alignments:
        sys.exit("No alignment files found under {}".format(input_path))

    output_root = Path(args.output_root).expanduser().resolve()
    output_root.mkdir(parents=True, exist_ok=True)

    singularity_image = args.singularity_image or os.environ.get("singularity_image")
    if not singularity_image:
        sys.exit("singularity_image not specified and $singularity_image is unset.")
    singularity_image_path = Path(singularity_image).expanduser().resolve()
    ensure_exists(singularity_image_path, "Singularity image")
    args.singularity_image = str(singularity_image_path)

    srv_modes = srv_list(args.srv_mode)
    extra = args.extra
    if extra and extra[0] == "--":
        extra = extra[1:]

    submitted_rows = []
    for alignment in alignments:
        tree_path = format_tree_path(args.tree_template, alignment)
        if not tree_path.exists():
            print("WARNING: Tree missing for {} -> {}".format(alignment.name, tree_path), file=sys.stderr)
            continue
        output_dir = (output_root / alignment.stem).resolve()
        output_dir.mkdir(parents=True, exist_ok=True)
        for srv in srv_modes:
            output_path = format_output_path(
                output_dir,
                args.output_template,
                alignment,
                srv,
                args.srv_suffix_yes,
                args.srv_suffix_no,
            )
            if output_path.exists() and not args.force:
                print(f"[skip] {output_path} already exists; use --force to rerun.")
                continue
            cmd = build_command(
                script_path,
                alignment,
                tree_path,
                output_path,
                srv,
                args,
                extra,
            )
            job_id, printable = submit_command(cmd, args.dry_run)
            submitted_rows.append(
                (str(alignment), srv, str(tree_path), str(output_path), job_id, printable)
            )

    if args.jobs_log and submitted_rows:
        log_path = Path(args.jobs_log).expanduser()
        append_log(log_path, submitted_rows)


if __name__ == "__main__":
    main()
