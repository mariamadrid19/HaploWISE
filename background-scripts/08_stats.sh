#!/bin/bash -l
#SBATCH --cluster=wice
#SBATCH --job-name=popgen_compare
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --time=24:00:00
#SBATCH -A lp_svbelleghem
#SBATCH -o /scratch/leuven/357/vsc35707/popgen/scripts/logs/popgen_compare.%A_%a.out
#SBATCH --array=0-98%10

set -euo pipefail

# =========================================================
# 1. SETTINGS
# =========================================================

BASE="/scratch/leuven/357/vsc35707/popgen"
cd "$BASE"

REFNAME="Pchal_Bar_LW"

CALLS_DIR="${BASE}/final-calls"
ALLSITES_DIR="${BASE}/all-sites-vcfs/v2"
OUTDIR="${BASE}/final-stats/comparison_v2_missing50"

POPSFILE="${BASE}/popfile.txt"
SCRIPT="${BASE}/popgenWindows_egglib.py"

PYTHON="/data/leuven/357/vsc35707/miniconda3/bin/python"

mkdir -p "$OUTDIR"

# =========================================================
# 2. ARRAY TASK
# =========================================================

# 11 chromosomes x 3 datasets x 3 population comparisons
#
# 9 jobs per chromosome
# 99 jobs in total

TASK="${SLURM_ARRAY_TASK_ID}"

CHR_INDEX=$((TASK / 9 + 1))
DATASET_INDEX=$(((TASK % 9) / 3))
PAIR_INDEX=$((TASK % 3))

DATASETS=(
    "snp_only"
    "allsites_noimpute"
    "allsites_imputed"
)

DATASET="${DATASETS[$DATASET_INDEX]}"

pop1=(
    B_NIE_T
    F_GUE_T
    S_BAR_T
)

pop2=(
    B_DUD_S
    F_GUE_S
    S_CET_S
)

POP_IDS=(0 1 4)
POP_ID="${POP_IDS[$PAIR_INDEX]}"

POP1="${pop1[$PAIR_INDEX]}"
POP2="${pop2[$PAIR_INDEX]}"

# =========================================================
# 3. SELECT INPUT
# =========================================================

case "$DATASET" in

    snp_only)
        CALLS_FILE="${CALLS_DIR}/${REFNAME}.chr_${CHR_INDEX}.H.calls.gz"
        ;;

    allsites_noimpute)
        CALLS_FILE="${ALLSITES_DIR}/${REFNAME}.chr_${CHR_INDEX}.noimpute.allsites.H.calls.gz"
        ;;

    allsites_imputed)
        CALLS_FILE="${ALLSITES_DIR}/${REFNAME}.chr_${CHR_INDEX}.imputed.allsites.H.calls.gz"
        ;;

    *)
        echo "ERROR: Unknown dataset $DATASET" >&2
        exit 1
        ;;

esac

DATASET_OUT="${OUTDIR}/${DATASET}"
mkdir -p "$DATASET_OUT"

OUTFILE="${DATASET_OUT}/${REFNAME}.chr_${CHR_INDEX}.pop${POP_ID}.stats"

echo "======================================"
echo "Chromosome: CHR${CHR_INDEX}"
echo "Dataset: ${DATASET}"
echo "Comparison: ${POP1} vs ${POP2}"
echo "Array task: ${TASK}"
echo "Input: ${CALLS_FILE}"
echo "Output: ${OUTFILE}"
echo "======================================"

# =========================================================
# 4. VALIDATE INPUTS
# =========================================================

for FILE in "$CALLS_FILE" "$POPSFILE" "$SCRIPT"; do
    if [[ ! -s "$FILE" ]]; then
        echo "ERROR: Missing input: $FILE" >&2
        exit 1
    fi
done

echo "Checking compressed file integrity..."

gzip -t "$CALLS_FILE"

for POP in "$POP1" "$POP2"; do

    N=$(awk -v p="$POP" '$2 == p {n++} END {print n+0}' "$POPSFILE")

    if [[ "$N" -eq 0 ]]; then
        echo "ERROR: No samples assigned to $POP" >&2
        exit 1
    fi

    echo "$POP: $N individuals"

done

# =========================================================
# 5. RUN POPULATION GENOMIC STATISTICS
# =========================================================

echo "Running population genomic statistics..."

"$PYTHON" "$SCRIPT" \
    -w 25000 \
    -s 12500 \
    --minSites 250 \
    --maxMissing 0.5 \
    -T "${SLURM_CPUS_PER_TASK}" \
    --windType coordinate \
    -f phased \
    -g "$CALLS_FILE" \
    --popsFile "$POPSFILE" \
    -o "${OUTFILE}.tmp" \
    -p "$POP1" \
    -p "$POP2" \
    -eggB FstWC,Dxy \
    -eggW Pi,D

# =========================================================
# 6. VALIDATE OUTPUT
# =========================================================

if [[ ! -s "${OUTFILE}.tmp" ]]; then
    echo "ERROR: Output missing or empty" >&2
    exit 1
fi

N_WINDOWS=$(awk 'END {print NR-1}' "${OUTFILE}.tmp")

if [[ "$N_WINDOWS" -le 0 ]]; then
    echo "ERROR: No windows in output" >&2
    exit 1
fi

mv "${OUTFILE}.tmp" "$OUTFILE"

echo "======================================"
echo "COMPLETED"
echo "Chromosome: CHR${CHR_INDEX}"
echo "Dataset: ${DATASET}"
echo "Comparison: ${POP1} vs ${POP2}"
echo "Windows: ${N_WINDOWS}"
echo "Output: ${OUTFILE}"
echo "======================================"
