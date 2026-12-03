#!/bin/bash -l
#SBATCH --cluster=wice
#SBATCH --job-name=fix_RG_dedup
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH -A lp_svbelleghem
#SBATCH -o /scratch/leuven/357/vsc35707/popgen/scripts/logs/fix_RG_dedup.%A_%a.out
#SBATCH --array=1-123%20

set -euo pipefail

# =========================================================
# 1. Environment
# =========================================================

source /data/leuven/357/vsc35707/miniconda3/etc/profile.d/conda.sh
conda activate variant_tools

module load picard/3.4.0-Java-17

THREADS="${SLURM_CPUS_PER_TASK:-4}"

BAM_DIR="/scratch/leuven/357/vsc35707/popgen/bams"
REFNAME="Pchal_Bar_LW"

# =========================================================
# 2. Fixed sample list
# =========================================================

samples=(
GC129388 GC129389 GC129390 GC129391 GC129392
GC129393 GC129394 GC129395 GC129396 GC129397
GC129398 GC129399 GC129400 GC129401 GC129402
GC129403 GC129404 GC129405 GC129406 GC129407
GC129408 GC129409 GC129410 GC129411 GC129412
GC129413 GC129414 GC129415 GC129416 GC129417
GC129418 GC129419 GC129420 GC129421 GC129422
GC129423 GC129424 GC129425 GC129426 GC129427
GC129428 GC129429 GC129430 GC129431 GC129432
GC129433 GC129434 GC129435 GC129437 GC129438
GC129439 GC129440 GC136078 GC136079 GC136080
GC136081 GC136082 GC136083 GC136084 GC136085
GC136086 GC136087 GC136088 GC136089 GC136090
GC136091 GC136092 GC136093 GC136094 GC136095
GC136096 GC136097 GC136098 GC136099 GC136100
GC136101 GC136102 GC136103 GC136104 GC136105
GC136106 GC136107 GC136108 GC136109 GC136110
GC136111 GC136112 GC136113 GC136114 GC136115
GC136116 GC136117 GC136118 GC136119 GC136120
GC136121 GC136122 GC136123 GC136124 GC136125
GC136126 GC136127 GC136128
SW_01 SW_02 SW_03 SW_04 SW_05
SW_06 SW_07 SW_08 SW_09 SW_10
LW_01 LW_02 LW_03 LW_04 LW_05
LW_06 LW_07 LW_08 LW_09 LW_10
)

ID=$((SLURM_ARRAY_TASK_ID - 1))
SAMPLE="${samples[$ID]}"

# =========================================================
# 3. File paths
# =========================================================

SORTED_BAM="${BAM_DIR}/${SAMPLE}.${REFNAME}.filtered.sorted.bam"

RG_BAM="${BAM_DIR}/${SAMPLE}.${REFNAME}.filtered.sorted.RG.bam"

DEDUP_BAM="${BAM_DIR}/${SAMPLE}.${REFNAME}.filtered.sorted.dedup.bam"

DEDUP_INDEX="${DEDUP_BAM}.bai"

METRICS="${BAM_DIR}/${SAMPLE}.${REFNAME}.dup_metrics.txt"

# Use a task-specific temporary directory.
TMPDIR_SAMPLE="${BAM_DIR}/temp_${SAMPLE}_${SLURM_JOB_ID}"

mkdir -p "$TMPDIR_SAMPLE"

# Temporary outputs are written in the BAM directory
# so that final renaming occurs on the same filesystem.

RG_TMP="${RG_BAM}.tmp.${SLURM_JOB_ID}"
DEDUP_TMP="${DEDUP_BAM}.tmp.${SLURM_JOB_ID}"

# =========================================================
# 4. Cleanup function
# =========================================================

cleanup() {
    rm -f "$RG_TMP"
    rm -f "$DEDUP_TMP"
    rm -f "${DEDUP_TMP}.bai"
    rm -rf -- "$TMPDIR_SAMPLE"
}

trap cleanup EXIT

echo "========================================"
echo "Sample: $SAMPLE"
echo "Array task: $SLURM_ARRAY_TASK_ID"
echo "Job ID: $SLURM_JOB_ID"
echo "========================================"

# =========================================================
# 5. Validation functions
# =========================================================

# Validate a BAM's structure, read-group header,
# sample identity, and coordinate sorting.

validate_rg_bam() {

    local bam="$1"
    local header
    local rg_count
    local rg_line

    if [[ ! -s "$bam" ]]; then
        return 1
    fi

    # Basic BAM integrity
    if ! samtools quickcheck -v "$bam"; then
        return 1
    fi

    # Read header
    if ! header=$(samtools view -H "$bam"); then
        return 1
    fi

    # Require coordinate sorting
    if ! grep -q '^@HD.*SO:coordinate' <<< "$header"; then
        echo "WARNING: BAM is not marked coordinate-sorted."
        return 1
    fi

    # Require exactly one read-group header
    rg_count=$(grep -c '^@RG' <<< "$header" || true)

    if [[ "$rg_count" -ne 1 ]]; then
        echo "WARNING: Expected one @RG record, found $rg_count"
        return 1
    fi

    rg_line=$(grep '^@RG' <<< "$header")

    # Check RGID and RGSM
    if ! grep -Fqx "ID:${SAMPLE}" <(
        tr '\t' '\n' <<< "$rg_line"
    ); then
        echo "WARNING: Incorrect RGID"
        return 1
    fi

    if ! grep -Fqx "SM:${SAMPLE}" <(
        tr '\t' '\n' <<< "$rg_line"
    ); then
        echo "WARNING: Incorrect RGSM"
        return 1
    fi

    # Check required read-group metadata
    if ! grep -Fqx "PL:ILLUMINA" <(
        tr '\t' '\n' <<< "$rg_line"
    ); then
        echo "WARNING: Incorrect RGPL"
        return 1
    fi

    return 0
}

# =========================================================
# 6. Check completed deduplicated BAM
# =========================================================

echo "Checking for existing deduplicated BAM..."

if [[ -s "$DEDUP_BAM" && -s "$DEDUP_INDEX" ]]; then

    if validate_rg_bam "$DEDUP_BAM"; then

        echo "Valid deduplicated BAM and index already exist."

        # Verify index is readable
        if samtools idxstats "$DEDUP_BAM" > /dev/null; then
            echo "Skipping completed sample: $SAMPLE"
            exit 0
        fi

    fi

    echo "WARNING: Existing final BAM or index failed validation."
    echo "Will regenerate deduplicated BAM."

fi

# =========================================================
# 7. Check existing RG BAM
# =========================================================

echo "Checking existing RG BAM..."

if validate_rg_bam "$RG_BAM"; then

    echo "Existing RG BAM is valid."
    echo "Skipping AddOrReplaceReadGroups."

else

    echo "RG BAM missing, incomplete, or invalid."
    echo "Recreating read groups from sorted BAM."

    # Check original sorted BAM
    if [[ ! -s "$SORTED_BAM" ]]; then
        echo "ERROR: Missing sorted BAM: $SORTED_BAM" >&2
        exit 1
    fi

    if ! samtools quickcheck -v "$SORTED_BAM"; then
        echo "ERROR: Invalid sorted BAM: $SORTED_BAM" >&2
        exit 1
    fi

    # -----------------------------------------------------
    # Add read groups
    # -----------------------------------------------------

    java -Xmx8g \
        -Djava.io.tmpdir="$TMPDIR_SAMPLE" \
        -jar "$EBROOTPICARD/picard.jar" AddOrReplaceReadGroups \
        I="$SORTED_BAM" \
        O="$RG_TMP" \
        RGID="$SAMPLE" \
        RGLB="lib1" \
        RGPL="ILLUMINA" \
        RGPU="$SAMPLE" \
        RGSM="$SAMPLE" \
        SORT_ORDER=coordinate \
        TMP_DIR="$TMPDIR_SAMPLE"

    # Validate before replacing existing RG BAM
    if ! validate_rg_bam "$RG_TMP"; then
        echo "ERROR: Newly created RG BAM failed validation." >&2
        exit 1
    fi

    mv -f "$RG_TMP" "$RG_BAM"

    echo "RG BAM successfully created: $RG_BAM"

fi

# =========================================================
# 8. Remove PCR duplicates
# =========================================================

echo "Removing PCR duplicates: $SAMPLE"

java -Xmx8g \
    -Djava.io.tmpdir="$TMPDIR_SAMPLE" \
    -jar "$EBROOTPICARD/picard.jar" MarkDuplicates \
    I="$RG_BAM" \
    O="$DEDUP_TMP" \
    REMOVE_DUPLICATES=true \
    M="$METRICS" \
    ASSUME_SORTED=true \
    TMP_DIR="$TMPDIR_SAMPLE"

# Validate deduplicated BAM
if ! validate_rg_bam "$DEDUP_TMP"; then
    echo "ERROR: Deduplicated BAM failed validation." >&2
    exit 1
fi

echo "Deduplication completed."

# =========================================================
# 9. Index deduplicated BAM
# =========================================================

echo "Indexing deduplicated BAM..."

samtools index \
    -@ "$THREADS" \
    "$DEDUP_TMP"

if [[ ! -s "${DEDUP_TMP}.bai" ]]; then
    echo "ERROR: BAM index was not created." >&2
    exit 1
fi

# Verify index is readable
samtools idxstats "$DEDUP_TMP" > /dev/null

# =========================================================
# 10. Move validated files into final location
# =========================================================

mv -f "$DEDUP_TMP" "$DEDUP_BAM"
mv -f "${DEDUP_TMP}.bai" "$DEDUP_INDEX"

echo "========================================"
echo "Successfully completed sample: $SAMPLE"
echo "Final BAM: $DEDUP_BAM"
echo "Final index: $DEDUP_INDEX"
echo "========================================"
