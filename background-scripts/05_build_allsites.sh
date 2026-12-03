#!/bin/bash -l
#SBATCH --cluster=wice
#SBATCH --job-name=allsites
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=64G
#SBATCH --time=72:00:00
#SBATCH -A lp_svbelleghem
#SBATCH -o /scratch/leuven/357/vsc35707/popgen/scripts/logs/allsites.%A_%a.out

#SBATCH --array=1-11%3

set -euo pipefail

# =========================================================
# SETTINGS
# =========================================================

BASE="/scratch/leuven/357/vsc35707/popgen"
cd "$BASE"

THREADS="${SLURM_CPUS_PER_TASK:-12}"

REFNAME="Pchal_Bar_LW"
REF="${BASE}/genomes/Pchalceus_LW_final.fasta"

BAM_DIR="${BASE}/bams"
VCF_DIR="${BASE}/vcfs"
OUT_DIR="${BASE}/all-sites-vcfs"
SCRIPT="${BASE}/scripts/merge_allsites_v2.py"

mkdir -p "$OUT_DIR"

CHROM="CHR${SLURM_ARRAY_TASK_ID}"
CHR_NUM="${SLURM_ARRAY_TASK_ID}"

PREFIX="${VCF_DIR}/${REFNAME}.chr_${CHR_NUM}"
OUT_PREFIX="${OUT_DIR}/${REFNAME}.chr_${CHR_NUM}"

ALLSITES="${OUT_PREFIX}.raw.allsites.vcf.gz"

BEAGLE="${PREFIX}.beagle.vcf.gz"
PHASED="${PREFIX}.phased.vcf.gz"

MERGED_DIR="${OUT_DIR}/v2"

mkdir -p "$MERGED_DIR"

MERGED_PREFIX="${MERGED_DIR}/${REFNAME}.chr_${CHR_NUM}"

IMPUTED="${MERGED_PREFIX}.imputed.allsites.vcf.gz"
NOIMPUTE="${MERGED_PREFIX}.noimpute.allsites.vcf.gz"

MIN_DP=10
MIN_GQ=30

# =========================================================
# ENVIRONMENT
# =========================================================

module load BCFtools/1.12-GCC-10.3.0

source /data/leuven/357/vsc35707/miniconda3/etc/profile.d/conda.sh
conda activate variant_tools

command -v bcftools
command -v samtools

python3.11 -c "import pysam"

# =========================================================
# INPUT VALIDATION
# =========================================================

echo "======================================"
echo "Chromosome: $CHROM"
echo "Building two all-sites VCF datasets"
echo "======================================"

for FILE in "$REF" "${REF}.fai" \
            "$BEAGLE" "$PHASED" "$SCRIPT"; do
    if [[ ! -s "$FILE" ]]; then
        echo "ERROR: Missing file: $FILE" >&2
        exit 1
    fi
done

# Check that reference contains the chromosome.
awk -v chr="$CHROM" '
    $1 == chr {found=1}
    END {exit !found}
' "${REF}.fai"

# =========================================================
# BAM LIST
# =========================================================

# Read the samples directly from the phased VCF.
# This preserves exactly the original sample order.

mapfile -t SAMPLES < <(
    bcftools query -l "$PHASED"
)

if [[ "${#SAMPLES[@]}" -ne 123 ]]; then
    echo "ERROR: Expected 123 samples." >&2
    exit 1
fi

ALL_LIST=()

for SAMPLE in "${SAMPLES[@]}"; do

    BAM="${BAM_DIR}/${SAMPLE}.${REFNAME}.filtered.sorted.dedup.bam"

    if [[ ! -s "$BAM" ]]; then
        echo "ERROR: Missing BAM: $BAM" >&2
        exit 1
    fi

    if [[ ! -s "${BAM}.bai" ]]; then
        echo "ERROR: Missing BAM index: ${BAM}.bai" >&2
        exit 1
    fi

    ALL_LIST+=("$BAM")
done

echo "Validated ${#ALL_LIST[@]} BAM files."


# =========================================================
# STEP 1: ALL-SITES CALLING
# =========================================================

# bcftools mpileup emits covered positions by default.
# bcftools call -m -A -f GQ retains reference-only
# positions as well as variant positions.
#
# Sites without coverage will not be invented as 0/0.
# Uncovered reference positions may be absent.


if [[ ! -s "$ALLSITES" ]] ||
   ! bcftools index -n "$ALLSITES" >/dev/null 2>&1; then

    echo "Calling all sites for $CHROM..."

    TMP_ALLSITES="${OUT_PREFIX}.raw.allsites.tmp.vcf.gz"

    bcftools mpileup \
        -Ou \
        --threads "$THREADS" \
        --fasta-ref "$REF" \
        --regions "$CHROM" \
        --annotate FORMAT/DP,FORMAT/AD \
        "${ALL_LIST[@]}" |
    bcftools call \
        --multiallelic-caller \
        -A \
        --annotate GQ \
        -Oz \
        -o "$TMP_ALLSITES"

    bcftools index -f -c "$TMP_ALLSITES"

    mv "$TMP_ALLSITES" "$ALLSITES"
    mv "${TMP_ALLSITES}.csi" "${ALLSITES}.csi"

else
    echo "Existing indexed all-sites VCF found."
fi

# =========================================================
# STEP 2: COMBINE PHASED SNPS AND INVARIANT SITES
# =========================================================

echo "Combining invariant calls with phased SNPs..."

python3.11 "$SCRIPT" \
    --allsites "$ALLSITES" \
    --beagle "$BEAGLE" \
    --phased "$PHASED" \
    --imputed "$IMPUTED" \
    --noimpute "$NOIMPUTE" \
    --min-dp "$MIN_DP"

# =========================================================
# STEP 3: INDEX OUTPUTS
# =========================================================

bcftools index -f -c "$IMPUTED"
bcftools index -f -c "$NOIMPUTE"

# =========================================================
# STEP 4: BASIC VALIDATION
# =========================================================

for FILE in "$IMPUTED" "$NOIMPUTE"; do

    bcftools view -h "$FILE" >/dev/null

    N_SAMPLES=$(bcftools query -l "$FILE" | wc -l)

    if [[ "$N_SAMPLES" -ne 123 ]]; then
        echo "ERROR: Wrong sample count in $FILE" >&2
        exit 1
    fi

    echo "Validated: $FILE"
done

echo "======================================"
echo "$CHROM COMPLETED"
echo "Imputed:    $IMPUTED"
echo "Nonimputed: $NOIMPUTE"
echo "======================================"
