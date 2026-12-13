#!/bin/bash
#PBS -N athal_nanopore_linear_vcf
#PBS -l select=1:ncpus=16:mem=64gb:scratch_local=100gb
#PBS -l walltime=08:00:00
#PBS -j oe

set -euo pipefail

THREADS=8
SAMPLE_NAME="SRR39919499"

PROJECT_DIR="/storage/plzen1/home/pavlinap/tymovy_projekt"

LINEAR_DIR="$PROJECT_DIR/linear_mapping_nanopore_fixed"
VCF_DIR="$PROJECT_DIR/variants_nanopore_fixed"
CONTAINER_DIR="$PROJECT_DIR/containers2"

REF_FASTA="$PROJECT_DIR/Col0_nuclear.fna"
INPUT_BAM="$LINEAR_DIR/${SAMPLE_NAME}_linear_Col0.bam"

if [ ! -f "$REF_FASTA" ] || [ ! -f "$INPUT_BAM" ]; then
    echo "ERROR: Missing input FASTA or BAM."
    echo "Reference: $REF_FASTA"
    echo "BAM: $INPUT_BAM"
    exit 1
fi

mkdir -p "$CONTAINER_DIR" "$VCF_DIR"


module load singularity 2>/dev/null || module load apptainer 2>/dev/null || true


[ -f "$CONTAINER_DIR/bcftools.sif" ] || \
    singularity pull "$CONTAINER_DIR/bcftools.sif" \
    docker://quay.io/biocontainers/bcftools:1.19--h8b25389_1


WORKDIR="${SCRATCHDIR:?SCRATCHDIR is not set}/nanopore_linear_vcf_${SAMPLE_NAME}"

mkdir -p "$WORKDIR/tmp" "$WORKDIR/input" "$WORKDIR/out"

export TMPDIR="$WORKDIR/tmp"
export TMP="$TMPDIR"
export TEMP="$TMPDIR"

clean_scratch() {
    echo "=== Cleaning up SCRATCHDIR ==="
    rm -rf "$WORKDIR"
}

trap clean_scratch EXIT


echo "=== 1. Copying input data to SCRATCHDIR ==="

cp "$REF_FASTA" "$WORKDIR/input/Col0.fa"
cp "$INPUT_BAM" "$WORKDIR/input/${SAMPLE_NAME}_linear_Col0.bam"
if [ -f "${INPUT_BAM}.bai" ]; then
    cp "${INPUT_BAM}.bai" "$WORKDIR/input/${SAMPLE_NAME}_linear_Col0.bam.bai"
fi

cd "$WORKDIR"


echo "=== 2. Linear variant calling, filtering and normalization ==="

singularity exec -B /storage,"$SCRATCHDIR" "$CONTAINER_DIR/bcftools.sif" \
    bcftools mpileup --threads "$THREADS" -Ou \
    -f "$WORKDIR/input/Col0.fa" \
    -a FORMAT/DP,FORMAT/AD \
    "$WORKDIR/input/${SAMPLE_NAME}_linear_Col0.bam" | \

singularity exec -B /storage,"$SCRATCHDIR" "$CONTAINER_DIR/bcftools.sif" \
    bcftools call --threads "$THREADS" -mv -Ou | \

singularity exec -B /storage,"$SCRATCHDIR" "$CONTAINER_DIR/bcftools.sif" \
    bcftools view --threads "$THREADS" \
    -c 1 \
    -i 'QUAL>=20 && FMT/DP>=10' \
    -Oz -o "$WORKDIR/out/${SAMPLE_NAME}_linear.filtered.vcf.gz"


singularity exec -B /storage,"$SCRATCHDIR" "$CONTAINER_DIR/bcftools.sif" \
    bcftools index --threads "$THREADS" -t \
    "$WORKDIR/out/${SAMPLE_NAME}_linear.filtered.vcf.gz"

echo "=== 3. Calculating statistics ==="

singularity exec -B /storage,"$SCRATCHDIR" "$CONTAINER_DIR/bcftools.sif" \
    bcftools stats --threads "$THREADS" \
    "$WORKDIR/out/${SAMPLE_NAME}_linear.filtered.vcf.gz" \
    > "$WORKDIR/out/${SAMPLE_NAME}_linear_filtered_bcftools_stats.txt"


singularity exec -B /storage,"$SCRATCHDIR" "$CONTAINER_DIR/bcftools.sif" \
    bcftools view -H "$WORKDIR/out/${SAMPLE_NAME}_linear.filtered.vcf.gz" | \

awk 'BEGIN {
    snps=0;
    indels=0;
    sv_ins=0;
    sv_del=0
}
{
    ref_len = length($4);
    alt_len = length($5);
    diff = alt_len - ref_len;

    if (ref_len == 1 && alt_len == 1) {
        snps++;
    } else if (diff >= 50) {
        sv_ins++;
    } else if (diff <= -50) {
        sv_del++;
    } else {
        indels++;
    }
}
END {
    print "=== LINEAR NANOpore CALLING (QUAL >= 20, DP >= 10) ===";
    print "Total variants: " snps + indels + sv_ins + sv_del;
    print "SNPs: " snps;
    print "Indels (<50 bp): " indels;
    print "Large insertions (>=50 bp): " sv_ins;
    print "Large deletions (>=50 bp): " sv_del;
    print "Total large indels: " sv_ins + sv_del;
}' > "$WORKDIR/out/${SAMPLE_NAME}_linear_filtered_variant_counts.txt"


cp "$WORKDIR/out/${SAMPLE_NAME}_linear.filtered.vcf.gz"* "$VCF_DIR/"

cp "$WORKDIR/out/${SAMPLE_NAME}_linear_filtered_"*.txt "$VCF_DIR/"
