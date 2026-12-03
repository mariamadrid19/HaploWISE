#!/bin/bash -l
#SBATCH --cluster=wice
#SBATCH --job-name=convert_allsites
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=24:00:00
#SBATCH -A lp_svbelleghem
#SBATCH -o /scratch/leuven/357/vsc35707/popgen/scripts/logs/convert_allsites.%A_%a.out
#SBATCH --array=0-21%4

set -euo pipefail

module load BCFtools/1.12-GCC-10.3.0

# =========================================================
# 1. SETTINGS
# =========================================================

BASE="/scratch/leuven/357/vsc35707/popgen"
REFNAME="Pchal_Bar_LW"
DIR="${BASE}/all-sites-vcfs/v2"

PYTHON="/data/leuven/357/vsc35707/miniconda3/bin/python3.11"

cd "$BASE"

# =========================================================
# 2. ARRAY TASK
# =========================================================

# 11 chromosomes x 2 datasets

DATASETS=(noimpute imputed)

CHR=$((SLURM_ARRAY_TASK_ID / 2 + 1))
DATASET_INDEX=$((SLURM_ARRAY_TASK_ID % 2))

DATASET="${DATASETS[$DATASET_INDEX]}"

INPUT="${DIR}/${REFNAME}.chr_${CHR}.${DATASET}.allsites.vcf.gz"

OUTPUT="${DIR}/${REFNAME}.chr_${CHR}.${DATASET}.allsites.H.calls.gz"

echo "======================================"
echo "Chromosome: CHR${CHR}"
echo "Dataset: ${DATASET}"
echo "Array task: ${SLURM_ARRAY_TASK_ID}"
echo "Input: ${INPUT}"
echo "Output: ${OUTPUT}"
echo "======================================"

# =========================================================
# 3. VALIDATE INPUT
# =========================================================

if [[ ! -s "$INPUT" ]]; then
    echo "ERROR: Missing input: $INPUT" >&2
    exit 1
fi

if [[ ! -s "${INPUT}.csi" ]]; then
    echo "ERROR: Missing VCF index" >&2
    exit 1
fi

EXPECTED_SITES=$(bcftools index -n "$INPUT")
EXPECTED_SAMPLES=$(bcftools query -l "$INPUT" | wc -l)

echo "Expected positions: $EXPECTED_SITES"
echo "Expected samples: $EXPECTED_SAMPLES"

if [[ "$EXPECTED_SAMPLES" -ne 123 ]]; then
    echo "ERROR: Expected 123 samples"
    exit 1
fi

# =========================================================
# 4. CONVERT VCF
# =========================================================

echo "Converting ${DATASET} CHR${CHR}..."

"$PYTHON" parseVCF.py \
    --skipIndels \
    -i "$INPUT" |
awk -v OFS="\t" '
NR == 1 {
    for (i = 1; i <= NF; i++) {
        gsub(/^.*\//, "", $i)
        gsub(/\.Pchal_Bar_LW\.filtered\.sorted\.dedup\.bam$/, "", $i)
    }
}
{ print }
' | gzip -c > "${OUTPUT}.tmp"

# =========================================================
# 5. VALIDATE CONVERTED FILE
# =========================================================

echo "Checking gzip integrity..."

gzip -t "${OUTPUT}.tmp"

echo "Validating sample and position counts..."

gzip -dc "${OUTPUT}.tmp" |
awk -v expected_sites="$EXPECTED_SITES" \
    -v expected_samples="$EXPECTED_SAMPLES" '
NR == 1 {
    samples = NF - 2
}
END {
    positions = NR - 1

    print "Samples:", samples
    print "Expected samples:", expected_samples
    print "Positions:", positions
    print "Expected positions:", expected_sites

    if (samples != expected_samples || positions != expected_sites) {
        print "ERROR: Unexpected sample or position count"
        exit 1
    }

    print "PASS: Conversion validated"
}'

# Only rename after successful validation

mv "${OUTPUT}.tmp" "$OUTPUT"

# =========================================================
# 6. FINAL SUMMARY
# =========================================================

echo "======================================"
echo "CONVERSION COMPLETED"
echo "Chromosome: CHR${CHR}"
echo "Dataset: ${DATASET}"
echo "Samples: ${EXPECTED_SAMPLES}"
echo "Positions: ${EXPECTED_SITES}"
echo "Output: ${OUTPUT}"
echo "======================================"
