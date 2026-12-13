#!/bin/bash
#PBS -N 05b_linear_vcf_call
#PBS -l select=1:ncpus=8:mem=16gb:scratch_local=50gb
#PBS -l walltime=01:00:00
#PBS -j oe

set -euo pipefail

# === ACTIVATE SHARED TEAM ENVIRONMENT (reads_runtime) ===
PROJECT_DIR="/storage/plzen1/home/pavlinap/tymovy_projekt"
export PATH="$PROJECT_DIR/tools/reads_runtime/bin:$PATH"

# Verify that bcftools and samtools are executable
for TOOL in bcftools samtools; do
    if ! command -v "$TOOL" >/dev/null 2>&1; then
        echo "ERROR: '$TOOL' is not executable in $PROJECT_DIR/tools/reads_runtime/bin"
        exit 1
    fi
done

echo "Using bcftools: $(which bcftools)"
bcftools --version | head -n 1

# === CONFIGURATION ===
THREADS=8
SAMPLE_NAME="SRR33482131"

LINEAR_DIR="$PROJECT_DIR/03b_linear_mapping_Col0"
VCF_DIR="$PROJECT_DIR/05b_linear_variants_Col0"

REF_FASTA="$PROJECT_DIR/Col0_nuclear.fna"
INPUT_BAM="$LINEAR_DIR/${SAMPLE_NAME}_linear_Col0_nuclear.sorted.bam"

# Verify input reference and aligned BAM exist
if [ ! -f "$REF_FASTA" ]; then
    echo "ERROR: Reference FASTA not found at $REF_FASTA"
    exit 1
fi

if [ ! -f "$INPUT_BAM" ]; then
    echo "ERROR: Sorted BAM file not found at $INPUT_BAM"
    exit 1
fi

mkdir -p "$VCF_DIR"

# Fast local working directory on compute node SCRATCHDIR
WORKDIR="${SCRATCHDIR:?SCRATCHDIR is not set}/linear_vcf_nuc_${SAMPLE_NAME}"
mkdir -p "$WORKDIR/tmp" "$WORKDIR/input" "$WORKDIR/out"

export TMPDIR="$WORKDIR/tmp"
export TMP="$TMPDIR"
export TEMP="$TMPDIR"

clean_scratch() {
    echo "=== Cleaning up SCRATCHDIR ==="
    rm -rf "$WORKDIR"
}
trap clean_scratch EXIT

echo "=== 1. Staging reference FASTA and sorted BAM to SCRATCHDIR ==="
cp "$REF_FASTA" "$WORKDIR/input/Col0_nuclear.fa"
if [ -f "${REF_FASTA}.fai" ]; then
    cp "${REF_FASTA}.fai" "$WORKDIR/input/Col0_nuclear.fa.fai"
else
    samtools faidx "$WORKDIR/input/Col0_nuclear.fa"
fi

cp "$INPUT_BAM" "$WORKDIR/input/sample.bam"
if [ -f "${INPUT_BAM}.bai" ]; then
    cp "${INPUT_BAM}.bai" "$WORKDIR/input/sample.bam.bai"
else
    samtools index -@ "$THREADS" "$WORKDIR/input/sample.bam"
fi

cd "$WORKDIR"

echo "=== 2. Running linear variant calling and normalization (RAW output) ==="
# --check-ref s fixes non-standard IUPAC ambiguity bases (e.g., M, S in TAIR10.1) to N
bcftools mpileup --threads "$THREADS" -Ou \
    -f "$WORKDIR/input/Col0_nuclear.fa" \
    -a FORMAT/DP,FORMAT/AD \
    "$WORKDIR/input/sample.bam" | \
bcftools call --threads "$THREADS" -mv -Ou | \
bcftools norm --threads "$THREADS" -m -any --check-ref s -f "$WORKDIR/input/Col0_nuclear.fa" \
    -Oz -o "$WORKDIR/out/${SAMPLE_NAME}_linear_nuclear.raw.norm.vcf.gz"

bcftools index --threads "$THREADS" -t "$WORKDIR/out/${SAMPLE_NAME}_linear_nuclear.raw.norm.vcf.gz"

echo "=== 3. Filtering variants (QUAL >= 20, DP >= 10) ==="
bcftools view --threads "$THREADS" \
    -c 1 -i 'QUAL>=20 && FMT/DP>=10' \
    "$WORKDIR/out/${SAMPLE_NAME}_linear_nuclear.raw.norm.vcf.gz" \
    -Oz -o "$WORKDIR/out/${SAMPLE_NAME}_linear_nuclear.filtered.vcf.gz"

bcftools index --threads "$THREADS" -t "$WORKDIR/out/${SAMPLE_NAME}_linear_nuclear.filtered.vcf.gz"

echo "=== 4. Computing variant statistics (RAW vs. FILTERED) ==="
bcftools stats --threads "$THREADS" "$WORKDIR/out/${SAMPLE_NAME}_linear_nuclear.filtered.vcf.gz" \
    > "$WORKDIR/out/${SAMPLE_NAME}_linear_nuclear_filtered_bcftools_stats.txt"

count_variants() {
    local VCF_FILE=$1
    local LABEL=$2
    bcftools view -H "$VCF_FILE" | \
    awk -v lbl="$LABEL" 'BEGIN {snps=0; indels=0; sv_ins=0; sv_del=0}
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
        tot = snps + indels + sv_ins + sv_del;
        sv_tot = sv_ins + sv_del;
        printf "=== %s ===\n", lbl;
        printf "Total variants: %d (100.00%%)\n", tot;
        printf "SNPs: %d (%.2f%%)\n", snps, (tot>0 ? (snps/tot)*100 : 0);
        printf "Small indels (<50 bp): %d (%.2f%%)\n", indels, (tot>0 ? (indels/tot)*100 : 0);
        printf "Structural variants (>=50 bp): %d (%.2f%%)\n", sv_tot, (tot>0 ? (sv_tot/tot)*100 : 0);
        printf "  - SV Insertions (>=50 bp): %d (%.2f%%)\n", sv_ins, (tot>0 ? (sv_ins/tot)*100 : 0);
        printf "  - SV Deletions (>=50 bp): %d (%.2f%%)\n\n", sv_del, (tot>0 ? (sv_del/tot)*100 : 0);
    }'
}

SUMMARY_FILE="$WORKDIR/out/${SAMPLE_NAME}_linear_nuclear_variant_counts.txt"
count_variants "$WORKDIR/out/${SAMPLE_NAME}_linear_nuclear.raw.norm.vcf.gz" "LINEAR VARIANT CALLING - RAW (normalized)" > "$SUMMARY_FILE"
count_variants "$WORKDIR/out/${SAMPLE_NAME}_linear_nuclear.filtered.vcf.gz" "LINEAR VARIANT CALLING - FILTERED (QUAL >= 20, DP >= 10)" >> "$SUMMARY_FILE"

echo "=== 5. Copying VCFs and summary reports to $VCF_DIR ==="
cp "$WORKDIR/out/${SAMPLE_NAME}_linear_nuclear.raw.norm.vcf.gz"* "$VCF_DIR/"
cp "$WORKDIR/out/${SAMPLE_NAME}_linear_nuclear.filtered.vcf.gz"* "$VCF_DIR/"
cp "$WORKDIR/out/${SAMPLE_NAME}_linear_nuclear_"*.txt "$VCF_DIR/"

cat "$SUMMARY_FILE"
echo "=== Linear variant calling completed successfully. Results saved in: $VCF_DIR ==="
