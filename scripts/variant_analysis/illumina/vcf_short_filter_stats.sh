#!/bin/bash
#PBS -N athal_vcf_filter
#PBS -l select=1:ncpus=8:mem=16gb:scratch_local=50gb
#PBS -l walltime=02:00:00
#PBS -j oe

set -euo pipefail

# === CONFIGURATION ===
THREADS=8
SAMPLE_NAME="ERR17884526"

PROJECT_DIR="/storage/plzen1/home/pavlinap/tymovy_projekt"
VCF_DIR="$PROJECT_DIR/variants"
CONTAINER_DIR="$PROJECT_DIR/containers"

mkdir -p "$CONTAINER_DIR"

module load singularity 2>/dev/null || module load apptainer 2>/dev/null || true

# Automaticke stiahnutie bcftools obrazu, ak este neexistuje
[ -f "$CONTAINER_DIR/bcftools.sif" ] || singularity pull "$CONTAINER_DIR/bcftools.sif" docker://quay.io/biocontainers/bcftools:1.19--h8b25389_1

WORKDIR="${SCRATCHDIR:?SCRATCHDIR is not set}/vcf_filter_${SAMPLE_NAME}"
mkdir -p "$WORKDIR/tmp" "$WORKDIR/input" "$WORKDIR/out"

export TMPDIR="$WORKDIR/tmp"
export TMP="$TMPDIR"
export TEMP="$TMPDIR"

clean_scratch() {
    echo "=== Cleaning up SCRATCHDIR ==="
    rm -rf "$WORKDIR"
}
trap clean_scratch EXIT

echo "=== 1. Kopirovanie suroveho VCF na SCRATCHDIR ==="
cp "$VCF_DIR/${SAMPLE_NAME}.vcf.gz" "$WORKDIR/input/"

cd "$WORKDIR"

echo "=== 2. Filtrovanie a normalizacia variantov (bcftools) ==="
# -c 1: ponecha len pozicie s aspon jednou variantnou alelou
# QUAL>=20 && FMT/DP>=10: standardny filter kvality a pokrytia pre ~40x WGS
# norm -m -any: rozdeli multialelicke varianty na samostatne riadky
singularity exec -B /storage,"$SCRATCHDIR" "$CONTAINER_DIR/bcftools.sif" \
    bcftools view --threads "$THREADS" -c 1 -i 'QUAL>=20 && FMT/DP>=10' \
    "$WORKDIR/input/${SAMPLE_NAME}.vcf.gz" -Ou | \
singularity exec -B /storage,"$SCRATCHDIR" "$CONTAINER_DIR/bcftools.sif" \
    bcftools norm --threads "$THREADS" -m -any \
    -Oz -o "$WORKDIR/out/${SAMPLE_NAME}.filtered.vcf.gz"

singularity exec -B /storage,"$SCRATCHDIR" "$CONTAINER_DIR/bcftools.sif" \
    bcftools index --threads "$THREADS" -t "$WORKDIR/out/${SAMPLE_NAME}.filtered.vcf.gz"

echo "=== 3. Vypocet detailnych statistik (bcftools stats) ==="
singularity exec -B /storage,"$SCRATCHDIR" "$CONTAINER_DIR/bcftools.sif" \
    bcftools stats --threads "$THREADS" "$WORKDIR/out/${SAMPLE_NAME}.filtered.vcf.gz" \
    > "$WORKDIR/out/${SAMPLE_NAME}_filtered_bcftools_stats.txt"

# Prehladne rozdelenie po filtracii (SNPs, male indely, SV inzercie a SV delecie)
singularity exec -B /storage,"$SCRATCHDIR" "$CONTAINER_DIR/bcftools.sif" \
    bcftools view -H "$WORKDIR/out/${SAMPLE_NAME}.filtered.vcf.gz" | \
    awk 'BEGIN {snps=0; indels=0; sv_ins=0; sv_del=0}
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
        print "=== PREHLAD PO FILTRACII (QUAL >= 20, DP >= 10) ===";
        print "Celkovy pocet variantov: " snps + indels + sv_ins + sv_del;
        print "SNPs: " snps;
        print "Indels (<50 bp): " indels;
        print "SVs celkom (>=50 bp): " sv_ins + sv_del;
        print "  - SV Inzercie (>=50 bp): " sv_ins;
        print "  - SV Delecie (>=50 bp): " sv_del;
    }' > "$WORKDIR/out/${SAMPLE_NAME}_filtered_variant_counts.txt"

echo "=== 4. Kopirovanie vysledkov do variants/ ==="
cp "$WORKDIR/out/${SAMPLE_NAME}.filtered.vcf.gz"* "$VCF_DIR/"
cp "$WORKDIR/out/${SAMPLE_NAME}_filtered_"*.txt "$VCF_DIR/"

echo "=== Hotovo! ==="
