# Phylogenomic Batch Toolkit

Small collection of scripts for launching large batches of IQ-TREE and HyPhy aBSREL analyses on a SLURM-enabled HPC cluster. The goal is to turn a directory of codon alignments into phylogenetic trees and selection-test JSON reports with minimal manual babysitting.

## Prerequisites

- **SLURM access** (`sbatch`, `squeue`, `sacct`).
- **IQ-TREE 2** available on `PATH` (e.g., via Conda or module). The scripts assume codon models by default.
- **HyPhy 2.5+** provided via Apptainer/Singularity image (set `--singularity-image` or define `$singularity_image`).
- **Python 3.7+** with the standard library (`argparse`, `pathlib`, `shlex`, etc.).
- Optional: Conda environment for IQ-TREE and other dependencies.

## Files

| File | Purpose |
| --- | --- |
| `slurm_iqtree.sh` | SLURM wrapper for a single IQ-TREE run (16 CPU default, customizable). |
| `dispatch_iqtree_jobs.py` | Discovers alignments, submits one IQ-TREE job per file. |
| `slurm_absrel.sh` | SLURM wrapper for HyPhy aBSREL executed via Apptainer. |
| `dispatch_absrel_jobs.py` | Matches alignments to trees and submits aBSREL jobs (SRV Yes/No). |

You may keep logs (`iqtree-*.out`, `absrel-*.out`) and large outputs outside this repo to avoid bloating Git history.

## Typical Workflow

1. Place codon alignments in a folder (e.g., `algnments/`).
2. Submit IQ-TREE jobs:

   ```bash
   python3 dispatch_iqtree_jobs.py \
     -i algnments \
     -o iqtree_runs \
     --threads 16 \
     --bootstrap 1000 \
     --seqtype CODON \
     --jobs-log iqtree_jobs.tsv
   ```

   Monitor via `squeue -u $USER | grep iqtree`.
3. Inspect `iqtree_runs/<alignment>/<alignment>.treefile` for every gene. Missing trees usually indicate a failed job; check `iqtree-<jobid>.out`.
4. Run HyPhy aBSREL (SRV Yes/No) on each tree:

   ```bash
   python3 dispatch_absrel_jobs.py \
     -i algnments \
     -o absrel_runs \
     --srv-mode Both \
     --jobs-log absrel_jobs.tsv \
     --singularity-image /path/to/hyphy_v2.5.sif \
     --bind /scratch:/scratch
   ```

   By default the script uses 16 CPUs/8h per job; tweak SLURM headers in `slurm_absrel.sh` or pass `--cpus` to allocate more.
5. Validate outputs:

   ```bash
   python3 - <<'PY'
   from pathlib import Path
   missing=[]
   for d in Path('absrel_runs').iterdir():
       srv = any(f.stat().st_size>0 for f in d.glob('*_srv.absrel.json'))
       nosrv = any(f.stat().st_size>0 for f in d.glob('*_nosrv.absrel.json'))
       if not (srv and nosrv):
           missing.append(d.name)
   print('Incomplete:', missing)
   PY
   ```

   Re-run problem cases with `--force` (dispatcher) and more walltime/CPUs in the SLURM wrapper.

## Script Highlights

### `dispatch_iqtree_jobs.py`
- Supports file or directory input (`-i`), recursive globbing, and per-file output directories.
- Logs job submissions (`alignment`, `job_id`, command) to TSV for reproducibility.
- Accepts `--partition` files, custom output prefixes, and `--extra` flags forwarded to IQ-TREE.
- Requires `slurm_iqtree.sh` to be in the same folder or specify `--script`.

### `slurm_iqtree.sh`
- Validates input files, optionally activates a Conda env, and builds the IQ-TREE command.
- Default resources: 16 CPUs, 64 GB RAM, 8h walltime. Adjust SBATCH header for heavier datasets.
- Pass `--threads`, `--bootstrap`, `--model`, `--seqtype`, `--partition` to customize the run.

### `dispatch_absrel_jobs.py`
- Matches alignments to tree files (default template `iqtree_runs/{stem}/{stem}.treefile`).
- Offers `--srv-mode` (`Yes`, `No`, `Both`) and per-mode filename suffixes.
- `--force` skips existence checks for outputs, useful for reruns after failures.
- Logs submissions to `absrel_jobs.tsv`.

### `slurm_absrel.sh`
- Loads Apptainer module, ensures `--singularity-image` is set, and runs `hyphy CPU=N absrel ...`.
- Adjust SBATCH header (`--cpus-per-task`, `--mem`, `-t`) to match dataset demands.
- Forward uncommon HyPhy options via `--extra "--branches foreground --save-fit fit.json"`.

## Quality Control Tips

- Use `squeue` with filters (e.g., `squeue -u $USER | grep absrel`) to watch running jobs.
- Inspect SLURM outputs for early warnings: duplicate sequences, missing tree nodes, timeouts.
- Detect zero-byte JSONs: `find absrel_runs -name '*.json' -size 0`.
- Keep `iqtree_jobs.tsv` and `absrel_jobs.tsv` under version control to track history.

## Customization

- Update SBATCH directives directly in the `slurm_*.sh` files (e.g., switch partitions, queue limits).
- Export `singularity_image=/path/to/hyphy.sif` instead of passing `--singularity-image` each time.
- Extend the dispatchers with more filters (e.g., skip alignments below a certain length).

PRs with improvements (e.g., better QC scripts, integration with job arrays, container recipes) are welcome. Clone the repo, copy the scripts to your HPC workspace, and adapt to your local policies.
