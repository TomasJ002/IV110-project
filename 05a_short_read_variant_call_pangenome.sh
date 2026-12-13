#!/bin/bash
#PBS -N 05a_pangenome_vcf_call
#PBS -l select=1:ncpus=16:mem=64gb:scratch_local=100gb
#PBS -l walltime=08:00:00
#PBS -j oe

set -euo pipefail

# === ACTIVATE SHARED TEAM ENVIRONMENTS (Cactus vg + .venv + reads_runtime) ===
PROJECT_DIR="/storage/plzen1/home/pavlinap/tymovy_projekt"
export PATH="$PROJECT_DIR/tools/cactus-bin-v3.3.0/bin:$PROJECT_DIR/.venv/bin:$PROJECT_DIR/tools/reads_runtime/bin:$PATH"

# Verify required tools are executable
for TOOL in vg bcftools samtools python3; do
    if ! command -v "$TOOL" >/dev/null 2>&1; then
        echo "ERROR: '$TOOL' is not executable in PATH"
        exit 1
    fi
done

echo "Using vg:       $(which vg)"
vg version | head -n 1
echo "Using bcftools: $(which bcftools)"
bcftools --version | head -n 1

# === CONFIGURATION ===
THREADS=16
# Critical on MetaCentrum nodes so OpenMP inside vg uses all requested CPUs
export OMP_NUM_THREADS=$THREADS

SAMPLE_NAME="SRR33482131"
# Set to 0 to match linear bcftools mpileup (no pre-filtering by MAPQ before variant calling)
MIN_MAPQ=0

PANGENOME_GRAPH="$PROJECT_DIR/pangenome_ref_Col0/athal.gbz"
MAPPED_DIR="$PROJECT_DIR/03a_pangenome_mapping_Col0"
INPUT_GAM="$MAPPED_DIR/${SAMPLE_NAME}.gam"
REF_FASTA="$PROJECT_DIR/Col0_nuclear.fna"

VCF_DIR="$PROJECT_DIR/05a_pangenome_variants_Col0"

# Verify input files exist before staging
for FILE in "$PANGENOME_GRAPH" "$INPUT_GAM" "$REF_FASTA"; do
    if [ ! -f "$FILE" ]; then
        echo "ERROR: Required file not found: $FILE"
        exit 1
    fi
done

mkdir -p "$VCF_DIR"

# Fast local working directory on compute node SCRATCHDIR
WORKDIR="${SCRATCHDIR:?SCRATCHDIR is not set}/vg_call_${SAMPLE_NAME}_Col0"
mkdir -p "$WORKDIR/tmp" "$WORKDIR/input" "$WORKDIR/out"

export TMPDIR="$WORKDIR/tmp"
export TMP="$TMPDIR"
export TEMP="$TMPDIR"

clean_scratch() {
    echo "=== Cleaning up SCRATCHDIR ==="
    rm -rf "$WORKDIR"
}
trap clean_scratch EXIT

echo "=== 1. Staging pangenome graph, GAM alignment, and reference FASTA to SCRATCHDIR ==="
cp "$PANGENOME_GRAPH" "$WORKDIR/input/athal.gbz"
cp "$INPUT_GAM" "$WORKDIR/input/${SAMPLE_NAME}.gam"
cp "$REF_FASTA" "$WORKDIR/input/Col0_nuclear.fa"
if [ -f "${REF_FASTA}.fai" ]; then
    cp "${REF_FASTA}.fai" "$WORKDIR/input/Col0_nuclear.fa.fai"
else
    samtools faidx "$WORKDIR/input/Col0_nuclear.fa"
fi

cd "$WORKDIR"

echo "=== 2. Computing GAM alignment statistics (vg stats) ==="
vg stats -a "$WORKDIR/input/${SAMPLE_NAME}.gam" \
    > "$WORKDIR/out/${SAMPLE_NAME}_pangenome_gam_stats.txt"
cat "$WORKDIR/out/${SAMPLE_NAME}_pangenome_gam_stats.txt"

echo "=== 3. Computing graph read support with vg pack (MIN_MAPQ=$MIN_MAPQ, $THREADS threads) ==="
vg pack \
    -x "$WORKDIR/input/athal.gbz" \
    -g "$WORKDIR/input/${SAMPLE_NAME}.gam" \
    -Q "$MIN_MAPQ" \
    -t "$THREADS" \
    -o "$WORKDIR/out/${SAMPLE_NAME}.pack"

echo "=== 4. Calling pangenome variants with vg call ($THREADS threads) ==="
vg call \
    -k "$WORKDIR/out/${SAMPLE_NAME}.pack" \
    -s "$SAMPLE_NAME" \
    -t "$THREADS" \
    "$WORKDIR/input/athal.gbz" \
    > "$WORKDIR/out/${SAMPLE_NAME}_pangenome_Col0.raw.vcf"

bgzip -@ "$THREADS" -c "$WORKDIR/out/${SAMPLE_NAME}_pangenome_Col0.raw.vcf" \
    > "$WORKDIR/out/${SAMPLE_NAME}_pangenome_Col0.raw.vcf.gz"
bcftools index --threads "$THREADS" -t "$WORKDIR/out/${SAMPLE_NAME}_pangenome_Col0.raw.vcf.gz"

echo "=== 4b. Harmonizing VCF contig names to match Col0_nuclear.fna ==="
python3 -c '
import re, sys

fai_by_len = {}
fai_names = set()
with open(sys.argv[1]) as f:
    for line in f:
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 2:
            name, length = parts[0], int(parts[1])
            fai_names.add(name)
            fai_by_len.setdefault(length, []).append(name)

vcf_contigs = []
with open(sys.argv[2]) as f:
    for line in f:
        if not line.startswith("##"):
            break
        m = re.match(r"^##contig=<ID=([^,>]+),length=(\d+)", line)
        if m:
            vcf_contigs.append((m.group(1), int(m.group(2))))

with open(sys.argv[3], "w") as out:
    for cid, clen in vcf_contigs:
        if cid in fai_names:
            continue
        matches = fai_by_len.get(clen, [])
        if len(matches) == 1:
            out.write(f"{cid}\t{matches[0]}\n")
            print(f"Mapping VCF contig {cid} ({clen} bp) -> {matches[0]}")
        else:
            sys.stderr.write(f"ERROR: Could not uniquely match VCF contig {cid} (length {clen}) in FAI\n")
            sys.exit(1)
' "$WORKDIR/input/Col0_nuclear.fa.fai" \
  "$WORKDIR/out/${SAMPLE_NAME}_pangenome_Col0.raw.vcf" \
  "$WORKDIR/out/chr_rename.txt"

if [ -s "$WORKDIR/out/chr_rename.txt" ]; then
    bcftools annotate --threads "$THREADS" \
        --rename-chrs "$WORKDIR/out/chr_rename.txt" \
        "$WORKDIR/out/${SAMPLE_NAME}_pangenome_Col0.raw.vcf.gz" \
        -Oz -o "$WORKDIR/out/${SAMPLE_NAME}_pangenome_Col0.raw.renamed.vcf.gz"
    mv "$WORKDIR/out/${SAMPLE_NAME}_pangenome_Col0.raw.renamed.vcf.gz" \
       "$WORKDIR/out/${SAMPLE_NAME}_pangenome_Col0.raw.vcf.gz"
    bcftools index -f --threads "$THREADS" -t "$WORKDIR/out/${SAMPLE_NAME}_pangenome_Col0.raw.vcf.gz"
fi

echo "=== 5. Normalizing multi-allelic sites (bcftools norm) ==="
bcftools norm --threads "$THREADS" -m -any --check-ref s -f "$WORKDIR/input/Col0_nuclear.fa" \
    "$WORKDIR/out/${SAMPLE_NAME}_pangenome_Col0.raw.vcf.gz" \
    -Oz -o "$WORKDIR/out/${SAMPLE_NAME}_pangenome_Col0.raw.norm.vcf.gz"

bcftools index --threads "$THREADS" -t "$WORKDIR/out/${SAMPLE_NAME}_pangenome_Col0.raw.norm.vcf.gz"

echo "=== 6. Filtering variants (QUAL >= 20, DP >= 10) ==="
bcftools view --threads "$THREADS" \
    -c 1 -i 'QUAL>=20 && FMT/DP>=10' \
    "$WORKDIR/out/${SAMPLE_NAME}_pangenome_Col0.raw.norm.vcf.gz" \
    -Oz -o "$WORKDIR/out/${SAMPLE_NAME}_pangenome_Col0.filtered.vcf.gz"

bcftools index --threads "$THREADS" -t "$WORKDIR/out/${SAMPLE_NAME}_pangenome_Col0.filtered.vcf.gz"

echo "=== 7. Computing variant statistics (RAW vs. FILTERED) ==="
bcftools stats --threads "$THREADS" "$WORKDIR/out/${SAMPLE_NAME}_pangenome_Col0.filtered.vcf.gz" \
    > "$WORKDIR/out/${SAMPLE_NAME}_pangenome_Col0_filtered_bcftools_stats.txt"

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

SUMMARY_FILE="$WORKDIR/out/${SAMPLE_NAME}_pangenome_Col0_variant_counts.txt"
count_variants "$WORKDIR/out/${SAMPLE_NAME}_pangenome_Col0.raw.norm.vcf.gz" "PANGENOME VARIANT CALLING - RAW (normalized)" > "$SUMMARY_FILE"
count_variants "$WORKDIR/out/${SAMPLE_NAME}_pangenome_Col0.filtered.vcf.gz" "PANGENOME VARIANT CALLING - FILTERED (QUAL >= 20, DP >= 10)" >> "$SUMMARY_FILE"

echo "=== 8. Copying pack, VCFs, and summary reports to $VCF_DIR ==="
cp "$WORKDIR/out/${SAMPLE_NAME}.pack" "$VCF_DIR/"
cp "$WORKDIR/out/${SAMPLE_NAME}_pangenome_gam_stats.txt" "$VCF_DIR/"
cp "$WORKDIR/out/${SAMPLE_NAME}_pangenome_Col0.raw.norm.vcf.gz"* "$VCF_DIR/"
cp "$WORKDIR/out/${SAMPLE_NAME}_pangenome_Col0.filtered.vcf.gz"* "$VCF_DIR/"
cp "$WORKDIR/out/${SAMPLE_NAME}_pangenome_Col0_"*.txt "$VCF_DIR/"

cat "$SUMMARY_FILE"
echo "=== Pangenome variant calling completed successfully. Results saved in: $VCF_DIR ==="
