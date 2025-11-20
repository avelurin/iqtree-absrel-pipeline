#!/bin/bash
#
# Enhanced IQ-TREE SLURM wrapper. Submit via:
#   sbatch slurm_iqtree.sh --alignment <file> --output-dir <dir> [options]
#
# Use "-- --flag value" at the end to forward extra arguments directly to IQ-TREE.

#SBATCH -p scc-cpu
#SBATCH -N 1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH -t 08:00:00
#SBATCH -J iqtree_single
#SBATCH -o iqtree-%j.out

PS1=${PS1:-}
set -euo pipefail

usage() {
    cat <<'EOF'
Usage: sbatch slurm_iqtree.sh --alignment FILE --output-dir DIR [options] [-- iqtree-extra]

Mandatory flags:
  -a, --alignment FILE      Path to the input alignment.
  -o, --output-dir DIR      Directory for IQ-TREE outputs (created if missing).

Optional flags:
      --prefix NAME         Output prefix (default: derived from alignment filename).
  -p, --partition FILE      Partition file passed to IQ-TREE (-p).
      --model MODEL         Substitution/model setting (default: MFP+MERGE).
      --seqtype TYPE        IQ-TREE -st argument (default: CODON).
      --bootstrap N         Number of ultrafast bootstrap replicates (default: 1000).
      --threads N           Threads to hand to IQ-TREE/T per task (default: 16).
      --conda-env NAME      Conda env to activate (default: BUSCO_phylogenomics).
      --no-conda            Skip conda activation (assumes iqtree on PATH).
  -h, --help                Show this help and exit.

Anything after a standalone "--" is forwarded verbatim to IQ-TREE.
EOF
}

abs_path() {
    local target="$1"
    if [[ -d "$target" ]]; then
        (cd "$target" && pwd)
    else
        local dir
        dir=$(cd "$(dirname "$target")" && pwd)
        echo "${dir}/$(basename "$target")"
    fi
}

ALIGNMENT=""
OUTPUT_DIR=""
PARTITION_FILE=""
MODEL="MFP+MERGE"
SEQTYPE="CODON"
BOOTSTRAP=1000
THREADS=16
PREFIX=""
CONDA_ENV="BUSCO_phylogenomics"
USE_CONDA=1
IQTREE_ARGS=()

while [[ $# -gt 0 ]]; do
    case "$1" in
        -a|--alignment)
            ALIGNMENT="$2"
            shift 2
            ;;
        -o|--output-dir)
            OUTPUT_DIR="$2"
            shift 2
            ;;
        -p|--partition)
            PARTITION_FILE="$2"
            shift 2
            ;;
        --model)
            MODEL="$2"
            shift 2
            ;;
        --seqtype)
            SEQTYPE="$2"
            shift 2
            ;;
        --bootstrap)
            BOOTSTRAP="$2"
            shift 2
            ;;
        --threads)
            THREADS="$2"
            shift 2
            ;;
        --prefix)
            PREFIX="$2"
            shift 2
            ;;
        --conda-env)
            CONDA_ENV="$2"
            shift 2
            ;;
        --no-conda)
            USE_CONDA=0
            shift
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        --)
            shift
            IQTREE_ARGS+=("$@")
            break
            ;;
        *)
            echo "Unknown option: $1" >&2
            usage
            exit 1
            ;;
    esac
done

if [[ -z "$ALIGNMENT" || -z "$OUTPUT_DIR" ]]; then
    echo "ERROR: --alignment and --output-dir are required." >&2
    usage
    exit 1
fi

if [[ ! -f "$ALIGNMENT" ]]; then
    echo "ERROR: Alignment file not found: $ALIGNMENT" >&2
    exit 1
fi

if [[ -n "$PARTITION_FILE" && ! -f "$PARTITION_FILE" ]]; then
    echo "ERROR: Partition file not found: $PARTITION_FILE" >&2
    exit 1
fi

ALIGNMENT=$(abs_path "$ALIGNMENT")
mkdir -p "$OUTPUT_DIR"
OUTPUT_DIR=$(abs_path "$OUTPUT_DIR")
if [[ -n "$PARTITION_FILE" ]]; then
    PARTITION_FILE=$(abs_path "$PARTITION_FILE")
fi

if [[ -z "$PREFIX" ]]; then
    base_name=$(basename "$ALIGNMENT")
    PREFIX="${base_name%.*}"
fi

OUTPUT_PREFIX="${OUTPUT_DIR%/}/${PREFIX}"

echo "========== IQ-TREE SLURM WRAPPER =========="
echo "Start time: $(date)"
echo "Host: $(hostname)"
echo "Alignment: $ALIGNMENT"
echo "Output dir: $OUTPUT_DIR"
echo "Partition: ${PARTITION_FILE:-<none>}"
echo "Model: $MODEL"
echo "SeqType: $SEQTYPE"
echo "Bootstrap replicates: $BOOTSTRAP"
echo "Threads: $THREADS"
echo "Output prefix: $OUTPUT_PREFIX"
echo "Conda env: $( [[ $USE_CONDA -eq 1 ]] && echo "$CONDA_ENV" || echo "<skipped>" )"

if [[ $USE_CONDA -eq 1 ]]; then
    if ! command -v conda >/dev/null 2>&1; then
        echo "ERROR: conda not available but required (disable with --no-conda)." >&2
        exit 1
    fi
    # shellcheck disable=SC1091
    source "$(dirname "$(dirname "$(command -v conda)")")/etc/profile.d/conda.sh"
    conda activate "$CONDA_ENV"
    echo "Active conda env: $CONDA_DEFAULT_ENV"
else
    echo "Skipping conda activation as requested."
fi

if ! command -v iqtree >/dev/null 2>&1; then
    echo "ERROR: iqtree not found in PATH." >&2
    exit 1
fi

IQTREE_CMD=(iqtree -s "$ALIGNMENT" -st "$SEQTYPE" -m "$MODEL" -B "$BOOTSTRAP" -T "$THREADS" -pre "$OUTPUT_PREFIX")

if [[ -n "$PARTITION_FILE" ]]; then
    IQTREE_CMD+=(-p "$PARTITION_FILE")
fi

if [[ ${#IQTREE_ARGS[@]} -gt 0 ]]; then
    IQTREE_CMD+=("${IQTREE_ARGS[@]}")
fi

echo ""
echo "Running IQ-TREE with command:"
printf '  %q' "${IQTREE_CMD[@]}"
echo ""

"${IQTREE_CMD[@]}"

echo "IQ-TREE finished at $(date)"
echo "Results stored in $OUTPUT_DIR"
echo "==========================================="
