#!/bin/bash -l
#SBATCH --cluster=wice
#SBATCH --job-name=popgen_pixy
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH -A lp_svbelleghem
#SBATCH -o /scratch/leuven/357/vsc35707/popgen/scripts/logs/popgen_pixy.%A_%a.out
#SBATCH --array=0-65%15

set -euo pipefail

# =========================================================
# 1. SETTINGS
# =========================================================

BASE="/scratch/leuven/357/vsc35707/popgen"

cd "$BASE"

REFNAME="Pchal_Bar_LW"

REF="${BASE}/genomes/Pchalceus_LW_final.fasta"

ALLSITES_DIR="${BASE}/all-sites-vcfs/v2"

OUTDIR="${BASE}/final-stats/pixy"

POPSFILE="${BASE}/popfile.txt"

WINDOW=25000
STEP=12500

THREADS="${SLURM_CPUS_PER_TASK}"

mkdir -p "$OUTDIR"

# =========================================================
# 2. ACTIVATE CONDA ENVIRONMENT
# =========================================================

source /data/leuven/357/vsc35707/miniconda3/etc/profile.d/conda.sh

conda activate pixy

echo "Pixy executable:"
which pixy

echo "Pixy version:"
pixy --version

# Confirm correct version

VERSION=$(pixy --version 2>&1)
if [[ ! "$VERSION" =~ (^|[^0-9])2\.2\.6([^0-9]|$) ]]; then
    echo "ERROR: Expected pixy 2.2.6, found $VERSION" >&2
    exit 1
fi

# =========================================================
# 3. ARRAY TASK
# =========================================================

# 11 chromosomes x 2 datasets x 3 population comparisons
#
# 6 jobs per chromosome
# 66 jobs in total

TASK="${SLURM_ARRAY_TASK_ID}"

CHR_INDEX=$((TASK / 6 + 1))
DATASET_INDEX=$(((TASK % 6) / 3))
PAIR_INDEX=$((TASK % 3))

CHROM="CHR${CHR_INDEX}"

DATASETS=(
    "allsites_noimpute"
    "allsites_imputed"
)

DATASET="${DATASETS[$DATASET_INDEX]}"

# T = tidal = SW
# S = seasonal = LW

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

REGIONS=(
    Belgium
    France
    Spain_Barbate
)

# Preserve original population indices

POP_IDS=(0 1 4)

POP1="${pop1[$PAIR_INDEX]}"
POP2="${pop2[$PAIR_INDEX]}"

REGION="${REGIONS[$PAIR_INDEX]}"
POP_ID="${POP_IDS[$PAIR_INDEX]}"

# =========================================================
# 4. SELECT INPUT VCF
# =========================================================

case "$DATASET" in

    allsites_noimpute)

        VCF="${ALLSITES_DIR}/${REFNAME}.chr_${CHR_INDEX}.noimpute.allsites.vcf.gz"

        ;;

    allsites_imputed)

        VCF="${ALLSITES_DIR}/${REFNAME}.chr_${CHR_INDEX}.imputed.allsites.vcf.gz"

        ;;

    *)

        echo "ERROR: Unknown dataset $DATASET" >&2
        exit 1

        ;;

esac

DATASET_OUT="${OUTDIR}/${DATASET}"

mkdir -p "$DATASET_OUT"

PREFIX="${REFNAME}.chr_${CHR_INDEX}.pop${POP_ID}"

echo "======================================"
echo "Chromosome: ${CHROM}"
echo "Dataset: ${DATASET}"
echo "Region: ${REGION}"
echo "Comparison: ${POP1} vs ${POP2}"
echo "Array task: ${TASK}"
echo "Input: ${VCF}"
echo "Output: ${DATASET_OUT}/${PREFIX}"
echo "======================================"

# =========================================================
# 5. VALIDATE INPUTS
# =========================================================

for FILE in "$VCF" "$POPSFILE" "${REF}.fai"; do

    if [[ ! -s "$FILE" ]]; then

        echo "ERROR: Missing input: $FILE" >&2
        exit 1

    fi

done

# Pixy 2.2.6 accepts CSI and TBI indexes

if [[ ! -s "${VCF}.csi" && ! -s "${VCF}.tbi" ]]; then

    echo "ERROR: VCF index missing" >&2
    exit 1

fi

# =========================================================
# 6. CREATE TASK-SPECIFIC TEMPORARY DIRECTORY
# =========================================================

TMPDIR_TASK=$(mktemp -d "${DATASET_OUT}/.pixy_${TASK}.XXXXXX")

trap 'rm -rf "$TMPDIR_TASK"' EXIT

PAIR_POPFILE="${TMPDIR_TASK}/populations.txt"

BEDFILE="${TMPDIR_TASK}/windows.bed"

# =========================================================
# 7. CREATE POPULATION FILE
# =========================================================

# Pixy calculates all possible pairwise comparisons
# between populations included in its population file.
#
# Therefore, only include the two populations required
# for this particular comparison.

awk -v p1="$POP1" -v p2="$POP2" '
BEGIN {
    OFS="\t"
}
$2 == p1 || $2 == p2 {
    print $1, $2
}
' "$POPSFILE" > "$PAIR_POPFILE"

for POP in "$POP1" "$POP2"; do

    N=$(awk -v p="$POP" '
        $2 == p {n++}
        END {print n+0}
    ' "$PAIR_POPFILE")

    if [[ "$N" -eq 0 ]]; then

        echo "ERROR: No samples assigned to $POP" >&2
        exit 1

    fi

    echo "$POP: $N individuals"

done

echo "Population file:"
cat "$PAIR_POPFILE"

# =========================================================
# 8. CREATE SLIDING WINDOWS
# =========================================================

# 25 kb windows
# 12.5 kb step
# 50% overlap
#
# Pixy 2.2.6 uses standard BED coordinates:
# 0-based, half-open intervals.

CHR_LENGTH=$(awk -v chr="$CHROM" '
    $1 == chr {
        print $2
        exit
    }
' "${REF}.fai")

if [[ -z "$CHR_LENGTH" ]]; then

    echo "ERROR: Chromosome not found in reference index"
    exit 1

fi

echo "Chromosome length: ${CHR_LENGTH}"

awk \
    -v chr="$CHROM" \
    -v len="$CHR_LENGTH" \
    -v win="$WINDOW" \
    -v step="$STEP" '

BEGIN {

    OFS="\t"

    for (start=0; start<len; start+=step) {

        end=start+win

        if (end>len) {
            end=len
        }

        print chr, start, end

    }

}
' > "$BEDFILE"

echo "Number of windows: $(wc -l < "$BEDFILE")"

echo "First windows:"
head "$BEDFILE"

echo "Last windows:"
tail "$BEDFILE"

# =========================================================
# 9. RUN PIXY
# =========================================================

echo "Running pixy..."

pixy \
    --stats pi dxy fst tajima_d watterson_theta \
    --vcf "$VCF" \
    --populations "$PAIR_POPFILE" \
    --bed_file "$BEDFILE" \
    --chromosomes "$CHROM" \
    --fst_type wc \
    --fst_components \
    --tajima_components \
    --n_cores "$THREADS" \
    --output_folder "$TMPDIR_TASK" \
    --output_prefix "$PREFIX"

# =========================================================
# 10. VALIDATE OUTPUT
# =========================================================

STATS=(
    pi
    dxy
    fst
    tajima_d
    watterson_theta
)

for STAT in "${STATS[@]}"; do

    FILE="${TMPDIR_TASK}/${PREFIX}_${STAT}.txt"

    if [[ ! -s "$FILE" ]]; then

        echo "ERROR: Missing output: $FILE" >&2
        exit 1

    fi

    N_ROWS=$(awk 'END {print NR-1}' "$FILE")

    if [[ "$N_ROWS" -le 0 ]]; then

        echo "ERROR: No results for $STAT" >&2
        exit 1

    fi

    echo "$STAT: $N_ROWS rows"

done

# =========================================================
# 11. SAVE RESULTS
# =========================================================

for STAT in "${STATS[@]}"; do

    mv "${TMPDIR_TASK}/${PREFIX}_${STAT}.txt" \
       "${DATASET_OUT}/${PREFIX}_${STAT}.txt"

done

# Save population and window definitions

mv "$PAIR_POPFILE" \
   "${DATASET_OUT}/${PREFIX}.populations.txt"

mv "$BEDFILE" \
   "${DATASET_OUT}/${PREFIX}.windows.bed"

echo "======================================"
echo "COMPLETED"
echo "Chromosome: ${CHROM}"
echo "Dataset: ${DATASET}"
echo "Region: ${REGION}"
echo "Comparison: ${POP1} vs ${POP2}"
echo "Output: ${DATASET_OUT}/${PREFIX}"
echo "======================================"
