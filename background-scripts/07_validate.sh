#!/bin/bash -l
#SBATCH --cluster=wice
#SBATCH --partition=batch_sapphirerapids
#SBATCH --job-name=validate_allsites
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH -A lp_svbelleghem
#SBATCH -o /scratch/leuven/357/vsc35707/popgen/scripts/logs/validate_allsites.%A_%a.out
#SBATCH --array=1-11%4

set -euo pipefail

module load BCFtools/1.12-GCC-10.3.0

BASE="/scratch/leuven/357/vsc35707/popgen"
cd "$BASE"

CHR_NUM="${SLURM_ARRAY_TASK_ID}"
CHROM="CHR${CHR_NUM}"

PREFIX="Pchal_Bar_LW"
DIR="${BASE}/all-sites-vcfs/v2"
VCF_DIR="${BASE}/vcfs"
REF_FAI="${BASE}/genomes/Pchalceus_LW_final.fasta.fai"

IMP="${DIR}/${PREFIX}.chr_${CHR_NUM}.imputed.allsites.vcf.gz"
NOIMP="${DIR}/${PREFIX}.chr_${CHR_NUM}.noimpute.allsites.vcf.gz"

BEAGLE="${VCF_DIR}/${PREFIX}.chr_${CHR_NUM}.beagle.vcf.gz"
PHASED="${VCF_DIR}/${PREFIX}.chr_${CHR_NUM}.phased.vcf.gz"

echo "========================================"
echo "VALIDATING ${CHROM}"
echo "========================================"

# --------------------------------------------------
# 1. Check files and indexes
# --------------------------------------------------

echo "1. Checking files..."

for FILE in "$IMP" "$NOIMP" "$BEAGLE" "$PHASED"; do
    if [[ ! -s "$FILE" ]]; then
        echo "FAIL: Missing or empty file: $FILE"
        exit 1
    fi
done

for FILE in "$IMP" "$NOIMP"; do
    if [[ ! -s "${FILE}.csi" ]]; then
        echo "FAIL: Missing index: ${FILE}.csi"
        exit 1
    fi
done

[[ -s "$REF_FAI" ]] || {
    echo "FAIL: Missing reference FASTA index"
    exit 1
}

echo "PASS: Files and indexes exist"

# --------------------------------------------------
# 2. Check compressed file integrity
# --------------------------------------------------

echo "2. Checking gzip integrity..."

for FILE in "$IMP" "$NOIMP" "$BEAGLE" "$PHASED"; do
    echo "  Testing: $(basename "$FILE")"

    if ! gzip -t "$FILE"; then
        echo "FAIL: Corrupted or unreadable compressed VCF: $FILE"
        exit 1
    fi
done

echo "PASS: All compressed files readable"

# --------------------------------------------------
# 3. Check sample names and order
# --------------------------------------------------

echo "3. Checking samples..."

SAMPLES_IMP=$(bcftools query -l "$IMP")
SAMPLES_NOIMP=$(bcftools query -l "$NOIMP")
SAMPLES_BEAGLE=$(bcftools query -l "$BEAGLE")
SAMPLES_PHASED=$(bcftools query -l "$PHASED")

if [[ "$SAMPLES_IMP" != "$SAMPLES_NOIMP" ||
      "$SAMPLES_IMP" != "$SAMPLES_BEAGLE" ||
      "$SAMPLES_IMP" != "$SAMPLES_PHASED" ]]; then
    echo "FAIL: Sample names or order differ"
    exit 1
fi

N_SAMPLES=$(bcftools query -l "$IMP" | wc -l)

if [[ "$N_SAMPLES" -ne 123 ]]; then
    echo "FAIL: Expected 123 samples, found $N_SAMPLES"
    exit 1
fi

echo "PASS: 123 identical samples in identical order"

# --------------------------------------------------
# 4. Check record counts
# --------------------------------------------------

echo "4. Checking record counts..."

N_IMP=$(bcftools index -n "$IMP")
N_NOIMP=$(bcftools index -n "$NOIMP")

if [[ "$N_IMP" -ne "$N_NOIMP" ]]; then
    echo "FAIL: Imputed and non-imputed record counts differ"
    exit 1
fi

echo "PASS: $N_IMP records in each merged VCF"

# --------------------------------------------------
# 5. Check identical genomic sites
# --------------------------------------------------

echo "5. Comparing genomic sites..."

TMP_DIR=$(mktemp -d "${SLURM_TMPDIR:-/tmp}/validate_${CHROM}.XXXXXX")

trap 'rm -rf "$TMP_DIR"' EXIT

# Explicitly check bcftools exit status.
bcftools query \
    -f '%CHROM\t%POS\t%REF\t%ALT\n' \
    "$IMP" |
    sha256sum > "$TMP_DIR/imp_sites.sha"

bcftools query \
    -f '%CHROM\t%POS\t%REF\t%ALT\n' \
    "$NOIMP" |
    sha256sum > "$TMP_DIR/noimp_sites.sha"

HASH_IMP=$(cut -d' ' -f1 "$TMP_DIR/imp_sites.sha")
HASH_NOIMP=$(cut -d' ' -f1 "$TMP_DIR/noimp_sites.sha")

if [[ "$HASH_IMP" != "$HASH_NOIMP" ]]; then
    echo "FAIL: Imputed and non-imputed genomic sites differ"
    exit 1
fi

echo "PASS: Identical genomic positions and alleles"

# --------------------------------------------------
# 6. Verify original SNP genotypes
# --------------------------------------------------

echo "6. Comparing original SNP genotypes..."

FMT='%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n'

# Non-imputed

echo "  Checking non-imputed SNPs..."

bcftools query -f "$FMT" "$PHASED" |
    sha256sum > "$TMP_DIR/phased.sha"

bcftools view -v snps -Ou "$NOIMP" |
    bcftools query -f "$FMT" |
    sha256sum > "$TMP_DIR/noimp_snps.sha"

HASH_ORIGINAL=$(cut -d' ' -f1 "$TMP_DIR/phased.sha")
HASH_MERGED=$(cut -d' ' -f1 "$TMP_DIR/noimp_snps.sha")

if [[ "$HASH_ORIGINAL" != "$HASH_MERGED" ]]; then
    echo "FAIL: Non-imputed SNP genotypes differ"
    echo "Original hash: $HASH_ORIGINAL"
    echo "Merged hash:   $HASH_MERGED"
    exit 1
fi

echo "PASS: Non-imputed SNP genotypes preserved"

# Imputed

echo "  Checking imputed SNPs..."

bcftools query -f "$FMT" "$BEAGLE" |
    sha256sum > "$TMP_DIR/beagle.sha"

bcftools view -v snps -Ou "$IMP" |
    bcftools query -f "$FMT" |
    sha256sum > "$TMP_DIR/imp_snps.sha"

HASH_ORIGINAL=$(cut -d' ' -f1 "$TMP_DIR/beagle.sha")
HASH_MERGED=$(cut -d' ' -f1 "$TMP_DIR/imp_snps.sha")

if [[ "$HASH_ORIGINAL" != "$HASH_MERGED" ]]; then
    echo "FAIL: Imputed SNP genotypes differ"
    echo "Original hash: $HASH_ORIGINAL"
    echo "Merged hash:   $HASH_MERGED"
    exit 1
fi

echo "PASS: Imputed SNP genotypes preserved"

# --------------------------------------------------
# 7. Check coordinates and invariant genotypes
# --------------------------------------------------

echo "7. Checking positions and invariant calls..."

CHR_LEN=$(
    awk -v chr="$CHROM" '$1 == chr {print $2}' "$REF_FAI"
)

if [[ -z "$CHR_LEN" ]]; then
    echo "FAIL: Chromosome not found in reference FASTA index"
    exit 1
fi

# Check the non-imputed VCF.
# Since genomic sites are identical in both outputs,
# coordinate validation applies to both.

bcftools query \
    -f '%CHROM\t%POS\t%ALT[\t%GT]\n' \
    "$NOIMP" |
awk -v chr="$CHROM" -v len="$CHR_LEN" '
BEGIN {
    prev = 0
    errors = 0
    total = 0
    invariant = 0
}
{
    if ($1 != chr || $2 < 1 || $2 <= prev || $2 > len) {
        errors++
        if (errors <= 5) {
            print "ERROR: Invalid coordinate:", $1, $2
        }
    }

    prev = $2

    if ($3 == ".") {
        invariant++

        for (i = 4; i <= NF; i++) {
            if ($i != "0/0" && $i != "./." &&
                $i != "0|0" && $i != ".|.") {
                errors++
                if (errors <= 5) {
                    print "ERROR: Invalid invariant genotype:", $2, $i
                }
            }
        }
    }

    total++
}
END {
    print "Total positions:", total
    print "Invariant positions:", invariant
    print "Validation errors:", errors

    if (errors > 0) {
        exit 1
    }
}'

echo "PASS: Coordinates and invariant genotypes valid"

# --------------------------------------------------
# 8. Final summary
# --------------------------------------------------

echo "========================================"
echo "${CHROM}: ALL CHECKS PASSED"
echo "========================================"
