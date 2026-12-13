#!/bin/bash
#PBS -N 03a_map_pangenome_Col0
#PBS -l select=1:ncpus=16:mem=64gb:scratch_local=100gb
#PBS -l walltime=12:00:00
#PBS -j oe

set -euo pipefail

# === ACTIVATE SHARED TEAM ENVIRONMENTS (Cactus vg + .venv + reads_runtime) ===
PROJECT_DIR="/storage/plzen1/home/pavlinap/tymovy_projekt"
export PATH="$PROJECT_DIR/tools/cactus-bin-v3.3.0/bin:$PROJECT_DIR/.venv/bin:$PROJECT_DIR/tools/reads_runtime/bin:$PATH"

if ! command -v vg >/dev/null 2>&1; then
    echo "ERROR: 'vg' is not executable in $PROJECT_DIR/tools/cactus-bin-v3.3.0/bin or $PROJECT_DIR/.venv/bin"
    exit 1
fi

echo "Using vg: $(which vg)"
vg version | head -n 1

# === CONFIGURATION ===
THREADS=16
# Required on MetaCentrum nodes so OpenMP inside vg uses all requested CPUs instead of 1
export OMP_NUM_THREADS=$THREADS

SAMPLE_NAME="SRR33482131"

# Pangenome built with Col-0 as the reference backbone
PANGENOME_DIR="$PROJECT_DIR/pangenome_ref_Col0"
FASTQ_DIR="$PROJECT_DIR/02_short_read_trimmed"

# Output directory and files
OUTDIR="$PROJECT_DIR/03a_pangenome_mapping_Col0"
GAM_OUT="$OUTDIR/${SAMPLE_NAME}.gam"
STATS_RAW="$OUTDIR/${SAMPLE_NAME}_vg_stats.txt"
STATS_SUMMARY="$OUTDIR/${SAMPLE_NAME}_pangenome_mapping_summary.tsv"

mkdir -p "$OUTDIR"

# Verify all required inputs and prebuilt pangenome indices exist before staging
for FILE in \
    "$FASTQ_DIR/${SAMPLE_NAME}_1_trimmed.fastq.gz" \
    "$FASTQ_DIR/${SAMPLE_NAME}_2_trimmed.fastq.gz" \
    "$PANGENOME_DIR/athal.gbz" \
    "$PANGENOME_DIR/athal.dist" \
    "$PANGENOME_DIR/athal.shortread.withzip.min" \
    "$PANGENOME_DIR/athal.shortread.zipcodes"; do
    if [ ! -f "$FILE" ]; then
        echo "ERROR: Required file not found: $FILE"
        exit 1
    fi
done

# Fast local working directory on compute node SCRATCHDIR
WORKDIR="${SCRATCHDIR:?SCRATCHDIR is not set}/giraffe_mapping_${SAMPLE_NAME}_Col0"
mkdir -p "$WORKDIR/tmp" "$WORKDIR/input" "$WORKDIR/out"

export TMPDIR="$WORKDIR/tmp"
export TMP="$TMPDIR"
export TEMP="$TMPDIR"

# Cleanup function executed on exit or unexpected failure
clean_scratch() {
    echo "=== Cleaning up SCRATCHDIR ==="
    rm -rf "$WORKDIR"
}
trap clean_scratch EXIT

echo "=== 1. Staging Col-0 pangenome indices and trimmed FASTQ files to SCRATCHDIR ==="
cp "$PANGENOME_DIR/athal.gbz" "$WORKDIR/input/"
cp "$PANGENOME_DIR/athal.dist" "$WORKDIR/input/"
cp "$PANGENOME_DIR/athal.shortread.withzip.min" "$WORKDIR/input/"
cp "$PANGENOME_DIR/athal.shortread.zipcodes" "$WORKDIR/input/"

cp "$FASTQ_DIR/${SAMPLE_NAME}_1_trimmed.fastq.gz" "$WORKDIR/input/"
cp "$FASTQ_DIR/${SAMPLE_NAME}_2_trimmed.fastq.gz" "$WORKDIR/input/"

echo "=== 2. Running vg giraffe mapping against pangenome_ref_Col0 ($THREADS threads) ==="
vg giraffe \
    -Z "$WORKDIR/input/athal.gbz" \
    -d "$WORKDIR/input/athal.dist" \
    -m "$WORKDIR/input/athal.shortread.withzip.min" \
    -z "$WORKDIR/input/athal.shortread.zipcodes" \
    -f "$WORKDIR/input/${SAMPLE_NAME}_1_trimmed.fastq.gz" \
    -f "$WORKDIR/input/${SAMPLE_NAME}_2_trimmed.fastq.gz" \
    -t "$THREADS" \
    > "$WORKDIR/out/${SAMPLE_NAME}.gam"

echo "=== 3. Copying GAM alignment to project output directory ==="
cp "$WORKDIR/out/${SAMPLE_NAME}.gam" "$GAM_OUT"

echo "=== 4. Computing standard vg stats ==="
vg stats -a "$GAM_OUT" > "$STATS_RAW"
cat "$STATS_RAW"

echo "=== 5. Computing unified alignment metrics (Total, Mapped, MAPQ >= 30, Mean MAPQ) ==="
vg view -aj "$GAM_OUT" | python3 -c '
import sys, json

total = mapped = mapq30 = mapq_sum = perfect = 0

for line in sys.stdin:
    aln = json.loads(line)
    total += 1
    path = aln.get("path")
    if path and path.get("mapping"):
        mapped += 1
        mq = aln.get("mapping_quality", 0)
        mapq_sum += mq
        if mq >= 30:
            mapq30 += 1
        if aln.get("identity", 0.0) == 1.0:
            perfect += 1

mapped_pct = (mapped / total * 100) if total else 0.0
mapq30_pct = (mapq30 / total * 100) if total else 0.0
perfect_pct = (perfect / total * 100) if total else 0.0
mean_mapq = (mapq_sum / mapped) if mapped else 0.0

with open(sys.argv[1], "w") as out:
    out.write("Method\tTotal_Reads\tMapped_Reads\tMapped_Pct\tMAPQ_ge_30\tMAPQ_ge_30_Pct\tMean_MAPQ\tPerfect_Matches_Pct\n")
    out.write(f"Pangenome_Col0_vg_giraffe\t{total}\t{mapped}\t{mapped_pct:.2f}\t{mapq30}\t{mapq30_pct:.2f}\t{mean_mapq:.2f}\t{perfect_pct:.2f}\n")
' "$STATS_SUMMARY"

cat "$STATS_SUMMARY"
echo "=== Mapping completed successfully. Output: $GAM_OUT ==="
