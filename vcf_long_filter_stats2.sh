#!/bin/bash
#PBS -N nanopore_vcf_unfiltered_stats
#PBS -l select=1:ncpus=8:mem=32gb:scratch_local=70gb
#PBS -l walltime=00:10:00
#PBS -j oe

set -euo pipefail

THREADS=8
SAMPLE_NAME="SRR39919499"

PROJECT_DIR="/storage/plzen1/home/pavlinap/tymovy_projekt"

VCF_DIR="$PROJECT_DIR/vg_variantcall_nanopore2"
CONTAINER_DIR="$PROJECT_DIR/containers2"

mkdir -p "$CONTAINER_DIR"

module load singularity 2>/dev/null || module load apptainer 2>/dev/null || true

[ -f "$CONTAINER_DIR/bcftools.sif" ] || \
    singularity pull "$CONTAINER_DIR/bcftools.sif" \
    docker://quay.io/biocontainers/bcftools:1.19--h8b25389_1

WORKDIR="${SCRATCHDIR:?SCRATCHDIR is not set}/vcf_unfiltered_${SAMPLE_NAME}"

mkdir -p "$WORKDIR/tmp" "$WORKDIR/input" "$WORKDIR/out"

export TMPDIR="$WORKDIR/tmp"
export TMP="$TMPDIR"
export TEMP="$TMPDIR"

clean_scratch() {
    echo "=== Cleaning up SCRATCHDIR ==="
    rm -rf "$WORKDIR"
}
trap clean_scratch EXIT


echo "=== 1. Copying original VCF ==="

if [ ! -f "$VCF_DIR/${SAMPLE_NAME}.vcf" ]; then
    echo "ERROR: VCF file not found:"
    echo "$VCF_DIR/${SAMPLE_NAME}.vcf"
    exit 1
fi

cp "$VCF_DIR/${SAMPLE_NAME}.vcf" "$WORKDIR/input/"

cd "$WORKDIR"


echo "=== 2. Calculating bcftools statistics (UNFILTERED) ==="

singularity exec -B /storage,"$SCRATCHDIR" "$CONTAINER_DIR/bcftools.sif" \
    bcftools stats \
    --threads "$THREADS" \
    "$WORKDIR/input/${SAMPLE_NAME}.vcf" \
    > "$WORKDIR/out/${SAMPLE_NAME}_unfiltered_bcftools_stats.txt"


echo "=== 3. Counting variant types (UNFILTERED) ==="

singularity exec -B /storage,"$SCRATCHDIR" "$CONTAINER_DIR/bcftools.sif" \
    bcftools view -H "$WORKDIR/input/${SAMPLE_NAME}.vcf" | \

awk '
BEGIN {
    snps=0;
    indels=0;
    sv_ins=0;
    sv_del=0;
    other=0;
    total=0;
}
{
    n = split($5, alts, ",");

    for (i=1; i<=n; i++) {

        total++;

        ref_len = length($4);
        alt_len = length(alts[i]);
        diff = alt_len - ref_len;

        if (ref_len == 1 && alt_len == 1) {
            snps++;
        } else if (alts[i] ~ /^<.*>$/ || alts[i] ~ /^\*/) {
            other++;
        } else if (diff >= 50) {
            sv_ins++;
        } else if (diff <= -50) {
            sv_del++;
        } else if (ref_len > 0 && alt_len > 0) {
            indels++;
        } else {
            other++;
        }
    }
}
END {
    print "=== UNFILTERED NANOpore VARIANT CALLING ===";
    print "Total variants: " total;
    print "SNPs: " snps;
    print "Indels (<50 bp): " indels;
    print "Large insertions (>=50 bp): " sv_ins;
    print "Large deletions (>=50 bp): " sv_del;
    print "Other variants (symbolic/complex): " other;
    print "Total large indels: " sv_ins + sv_del;
}
' > "$WORKDIR/out/${SAMPLE_NAME}_unfiltered_variant_counts.txt"


echo "=== 4. Copying statistics ==="

cp "$WORKDIR/out/${SAMPLE_NAME}_unfiltered_"*.txt "$VCF_DIR/"

echo "=== DONE ==="

echo "Results:"
echo "$VCF_DIR/${SAMPLE_NAME}_unfiltered_bcftools_stats.txt"
echo "$VCF_DIR/${SAMPLE_NAME}_unfiltered_variant_counts.txt"
