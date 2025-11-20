#!/usr/bin/env python3
"""
Utility to submit many IQ-TREE analyses to SLURM using slurm_iqtree.sh.

Examples:
  python dispatch_iqtree_jobs.py -i alignments/ -o iqtree_runs
  python dispatch_iqtree_jobs.py -i sample.phy -o out --partition sample.part -- --mredo
"""

import argparse
import os
import re
import shlex
import subprocess
import sys
from pathlib import Path
from typing import Iterable, List, Optional, Sequence, Tuple


DEFAULT_PATTERNS = ["*.aln*", "*.fa", "*.fasta", "*.fna", "*.phy", "*.phylip", "*.ph"]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Submit IQ-TREE SLURM jobs for one or many alignments.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "-i",
        "--input",
        required=True,
        help="Alignment file or directory containing alignments.",
    )
    parser.add_argument(
        "-o",
        "--output-root",
        required=True,
        help="Root directory where per-alignment output folders will be created.",
    )
    parser.add_argument(
        "-s",
        "--script",
        default="slurm_iqtree.sh",
        help="Path to the SLURM wrapper script to submit with sbatch.",
    )
    parser.add_argument(
        "--pattern",
        action="append",
        help="Glob pattern(s) to match when --input is a directory.",
    )
    parser.add_argument(
        "--recursive",
        action="store_true",
        help="Recursively walk the input directory for alignments.",
    )
    parser.add_argument(
        "--partition",
        help="Partition file to reuse for every alignment (single-run or shared).",
    )
    parser.add_argument(
        "--partition-suffix",
        default=".partitions.nex",
        help="Suffix appended to alignment stem to auto-detect partition files.",
    )
    parser.add_argument(
        "--partition-dir",
        help="Directory to search for per-alignment partition files (defaults to alignment folder).",
    )
    parser.add_argument(
        "--require-partition",
        action="store_true",
        help="Fail if a partition file cannot be found for an alignment.",
    )
    parser.add_argument(
        "--model",
        default="MFP+MERGE",
        help="Model passed to the SLURM script (--model).",
    )
    parser.add_argument(
        "--seqtype",
        default="CODON",
        help="Sequence type passed to IQ-TREE (-st).",
    )
    parser.add_argument(
        "--bootstrap",
        type=int,
        default=1000,
        help="Ultrafast bootstrap replicates.",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=16,
        help="Threads per IQ-TREE job.",
    )
    parser.add_argument(
        "--prefix-template",
        help="Optional python format string for output prefix (fields: stem, name).",
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print sbatch commands without executing them.",
    )
    parser.add_argument(
        "--jobs-log",
        help="Optional TSV file to append job submissions (alignment,partition,output,job_id,command).",
    )
    parser.add_argument(
        "extra",
        nargs=argparse.REMAINDER,
        help="Arguments appended after '--' when calling the SLURM script (forwarded to IQ-TREE).",
    )
    return parser.parse_args()


def discover_alignments(input_path: Path, patterns: Sequence[str], recursive: bool) -> List[Path]:
    if input_path.is_file():
        return [input_path]
    if not input_path.is_dir():
        raise FileNotFoundError(f"Input path not found: {input_path}")
    files: List[Path] = []
    globber = Path.rglob if recursive else Path.glob
    for pattern in patterns:
        files.extend(sorted(globber(input_path, pattern)))
    deduped: List[Path] = []
    seen = set()
    for path in files:
        if path.is_dir():
            continue
        key = path.resolve()
        if key not in seen:
            seen.add(key)
            deduped.append(key)
    return sorted(deduped)


def resolve_partition(
    alignment: Path,
    static_partition: Optional[Path],
    suffix: Optional[str],
    partition_dir: Optional[Path],
) -> Optional[Path]:
    if static_partition:
        return static_partition
    if not suffix:
        return None
    stem = alignment.stem
    search_dir = partition_dir or alignment.parent
    candidate = (search_dir / f"{stem}{suffix}").expanduser()
    return candidate if candidate.exists() else None


def format_prefix(template: Optional[str], alignment: Path) -> Optional[str]:
    if not template:
        return None
    values = {"stem": alignment.stem, "name": alignment.name}
    return template.format(**values)


def build_command(
    script_path: Path,
    alignment: Path,
    output_dir: Path,
    partition: Optional[Path],
    model: str,
    seqtype: str,
    bootstrap: int,
    threads: int,
    prefix: Optional[str],
    extra: Optional[Sequence[str]],
) -> List[str]:
    cmd = [
        "sbatch",
        str(script_path),
        "--alignment",
        str(alignment),
        "--output-dir",
        str(output_dir),
        "--model",
        model,
        "--seqtype",
        seqtype,
        "--bootstrap",
        str(bootstrap),
        "--threads",
        str(threads),
    ]
    if partition:
        cmd.extend(["--partition", str(partition)])
    if prefix:
        cmd.extend(["--prefix", prefix])
    if extra:
        cmd.append("--")
        cmd.extend(extra)
    return cmd


def submit_job(cmd: Sequence[str], dry_run: bool) -> Tuple[str, str]:
    printable = " ".join(shlex.quote(part) for part in cmd)
    print(f"[dry-run] {printable}" if dry_run else f"[sbatch] {printable}")
    if dry_run:
        return ("DRY-RUN", printable)
    result = subprocess.run(cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    job_id = parse_sbatch_job_id(result.stdout)
    return (job_id, printable)


def parse_sbatch_job_id(output: str) -> str:
    match = re.search(r"Submitted batch job (\d+)", output)
    if not match:
        raise RuntimeError(f"Unable to parse sbatch output: {output.strip()}")
    return match.group(1)


def append_log(
    log_path: Path,
    records: Iterable[Tuple[str, Optional[Path], Path, str, str]],
) -> None:
    header = "alignment\tpartition\toutput_dir\tjob_id\tcommand\n"
    write_header = not log_path.exists()
    with log_path.open("a", encoding="utf-8") as handle:
        if write_header:
            handle.write(header)
        for alignment, partition, output_dir, job_id, command in records:
            handle.write(
                f"{alignment}\t{partition or ''}\t{output_dir}\t{job_id}\t{command}\n"
            )


def main() -> None:
    args = parse_args()
    script_path = Path(args.script).expanduser().resolve()
    if not script_path.exists():
        sys.exit(f"SLURM script not found: {script_path}")

    input_path = Path(args.input).expanduser().resolve()
    output_root = Path(args.output_root).expanduser().resolve()
    output_root.mkdir(parents=True, exist_ok=True)

    patterns = args.pattern or DEFAULT_PATTERNS
    alignments = discover_alignments(input_path, patterns, args.recursive)
    if not alignments:
        sys.exit(f"No alignments discovered under {input_path}")

    static_partition = Path(args.partition).expanduser().resolve() if args.partition else None
    if static_partition and not static_partition.exists():
        sys.exit(f"Partition file not found: {static_partition}")

    partition_dir = Path(args.partition_dir).expanduser().resolve() if args.partition_dir else None
    if partition_dir and not partition_dir.is_dir():
        sys.exit(f"Partition directory not found: {partition_dir}")

    extra = args.extra or None

    submitted = []
    for alignment in alignments:
        prefix = format_prefix(args.prefix_template, alignment)
        output_dir = (output_root / alignment.stem).resolve()
        output_dir.mkdir(parents=True, exist_ok=True)
        partition = resolve_partition(alignment, static_partition, args.partition_suffix, partition_dir)
        if not partition and args.require_partition:
            sys.exit(f"No partition file found for {alignment} (suffix {args.partition_suffix})")
        cmd = build_command(
            script_path=script_path,
            alignment=alignment,
            output_dir=output_dir,
            partition=partition,
            model=args.model,
            seqtype=args.seqtype,
            bootstrap=args.bootstrap,
            threads=args.threads,
            prefix=prefix,
            extra=extra,
        )
        job_id, printable = submit_job(cmd, args.dry_run)
        if job_id != "DRY-RUN":
            print(f"Submitted job {job_id} for {alignment.name}")
        submitted.append((str(alignment), partition, str(output_dir), job_id, printable))

    if args.jobs_log:
        append_log(Path(args.jobs_log).expanduser(), submitted)


if __name__ == "__main__":
    main()
