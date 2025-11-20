#!/bin/bash
#
# SLURM wrapper for HyPhy aBSREL runs inside an Apptainer container.
#
# Example:
#   sbatch slurm_absrel.sh --alignment path/to.aln --tree path/to.treefile \
#       --output results/aln_srv.json --srv Yes

#SBATCH -p scc-cpu
#SBATCH -N 1
#SBATCH --cpus-per-task=32
#SBATCH --mem=32G
#SBATCH -t 14:00:00
#SBATCH -J absrel_single
#SBATCH -o absrel-%j.out

PS1=${PS1:-}
set -euo pipefail

usage() {
    cat <<'EOF'
Usage: sbatch slurm_absrel.sh --alignment FILE --tree FILE [options]

Required arguments:
  -a, --alignment FILE     Codon alignment file readable by HyPhy.
  -t, --tree FILE          Newick tree for the alignment.

Output control:
  -o, --output FILE        JSON output path (default: alignment directory + stem + .absrel[.srv|.nosrv].json).

Model options:
      --srv {Yes|No}       Enable synonymous rate variation (default: Yes).
      --code CODE          Genetic code (default: Universal).
      --branches SET       Branch subset to test (default: All).
      --syn-rates N        Synonymous rate classes [1-10].
      --multiple-hits OPT  Multiple hits handling (HyPhy 'multiple-hits' option).

Execution options:
      --cpus N             Threads to hand to HyPhy (default: SBATCH --cpus-per-task).
      --apptainer-module M Module to load before running (default: apptainer/1.4.3).
      --singularity-image  Apptainer image path (default: \$singularity_image env var).
      --bind PATHS         Bind mounts for Apptainer (default: /scratch-scc:/scratch-scc).
      --extra "...args"    Extra arguments passed verbatim to hyphy absrel (after --).
  -h, --help               Show this help and exit.

Example extra usage:
  sbatch slurm_absrel.sh ... --extra "--branches foreground --save-fit fit.bf"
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
TREE_FILE=""
OUTPUT_FILE=""
SRV="Yes"
CODE="Universal"
BRANCHES="All"
SYN_RATES=""
MULTIPLE_HITS=""
CPUS=""
APPTAINER_MODULE="apptainer/1.4.3"
SINGULARITY_IMAGE="${singularity_image:-}"
BIND_PATH="/scratch-scc:/scratch-scc"
EXTRA_ARGS=()

while [[ $# -gt 0 ]]; do
    case "$1" in
        -a|--alignment)
            ALIGNMENT="$2"
            shift 2
            ;;
        -t|--tree)
            TREE_FILE="$2"
            shift 2
            ;;
        -o|--output)
            OUTPUT_FILE="$2"
            shift 2
            ;;
        --srv)
            SRV="$2"
            shift 2
            ;;
        --code)
            CODE="$2"
            shift 2
            ;;
        --branches)
            BRANCHES="$2"
            shift 2
            ;;
        --syn-rates)
            SYN_RATES="$2"
            shift 2
            ;;
        --multiple-hits)
            MULTIPLE_HITS="$2"
            shift 2
            ;;
        --cpus)
            CPUS="$2"
            shift 2
            ;;
        --apptainer-module)
            APPTAINER_MODULE="$2"
            shift 2
            ;;
        --singularity-image)
            SINGULARITY_IMAGE="$2"
            shift 2
            ;;
        --bind)
            BIND_PATH="$2"
            shift 2
            ;;
        --extra)
            shift
            EXTRA_ARGS=("$@")
            break
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        --)
            shift
            EXTRA_ARGS=("$@")
            break
            ;;
        *)
            echo "Unknown option: $1" >&2
            usage
            exit 1
            ;;
    esac
done

if [[ -z "$ALIGNMENT" || -z "$TREE_FILE" ]]; then
    echo "ERROR: --alignment and --tree are required." >&2
    usage
    exit 1
fi

if [[ -z "$SINGULARITY_IMAGE" ]]; then
    echo "ERROR: --singularity-image is required (or set \$singularity_image)." >&2
    exit 1
fi

if [[ ! -f "$ALIGNMENT" ]]; then
    echo "ERROR: Alignment file not found: $ALIGNMENT" >&2
    exit 1
fi

if [[ ! -f "$TREE_FILE" ]]; then
    echo "ERROR: Tree file not found: $TREE_FILE" >&2
    exit 1
fi

ALIGNMENT=$(abs_path "$ALIGNMENT")
TREE_FILE=$(abs_path "$TREE_FILE")
SINGULARITY_IMAGE=$(abs_path "$SINGULARITY_IMAGE")

if [[ -z "$OUTPUT_FILE" ]]; then
    base=$(basename "$ALIGNMENT")
    stem="${base%.*}"
    suffix="_nosrv"
    [[ "$SRV" =~ ^[Yy][Ee][Ss]$ ]] && suffix="_srv"
    OUTPUT_FILE="$(dirname "$ALIGNMENT")/${stem}.absrel${suffix}.json"
fi

OUTPUT_DIR=$(abs_path "$(dirname "$OUTPUT_FILE")")
mkdir -p "$OUTPUT_DIR"
OUTPUT_FILE="${OUTPUT_DIR}/$(basename "$OUTPUT_FILE")"

SBATCH_CPUS=${SLURM_CPUS_PER_TASK:-16}
HYPHY_CPUS=${CPUS:-$SBATCH_CPUS}

echo "========== aBSREL SLURM WRAPPER =========="
echo "Start time: $(date)"
echo "Host: $(hostname)"
echo "Alignment: $ALIGNMENT"
echo "Tree: $TREE_FILE"
echo "Output: $OUTPUT_FILE"
echo "SRV: $SRV"
echo "Code: $CODE"
echo "Branches: $BRANCHES"
echo "Syn rate classes: ${SYN_RATES:-<default>}"
echo "Multiple hits option: ${MULTIPLE_HITS:-<default>}"
echo "HyPhy threads: $HYPHY_CPUS"
echo "Apptainer image: $SINGULARITY_IMAGE"
echo "Bind path: $BIND_PATH"

module load "$APPTAINER_MODULE"

HYPHY_CMD=(apptainer exec --bind "$BIND_PATH" "$SINGULARITY_IMAGE" hyphy "CPU=$HYPHY_CPUS" absrel --alignment "$ALIGNMENT" --tree "$TREE_FILE" --srv "$SRV" --output "$OUTPUT_FILE")

if [[ -n "$CODE" ]]; then
    HYPHY_CMD+=(--code "$CODE")
fi

if [[ -n "$BRANCHES" ]]; then
    HYPHY_CMD+=(--branches "$BRANCHES")
fi

if [[ -n "$SYN_RATES" ]]; then
    HYPHY_CMD+=(--syn-rates "$SYN_RATES")
fi

if [[ -n "$MULTIPLE_HITS" ]]; then
    HYPHY_CMD+=(--multiple-hits "$MULTIPLE_HITS")
fi

if [[ ${#EXTRA_ARGS[@]} -gt 0 ]]; then
    HYPHY_CMD+=("${EXTRA_ARGS[@]}")
fi

echo ""
echo "Running command:"
printf '  %q' "${HYPHY_CMD[@]}"
echo ""

"${HYPHY_CMD[@]}"

echo "HyPhy finished at $(date)"
echo "Results stored in $OUTPUT_FILE"
echo "==========================================="
