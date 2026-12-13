#!/bin/bash
#PBS -N athal_longread_idx
#PBS -l select=1:ncpus=16:mem=64gb:scratch_local=50gb
#PBS -l walltime=06:00:00
#PBS -j oe
#
# Builds the vg giraffe LONG-READ indexes for the clipped Minigraph-Cactus graph
# in pangenome/ (Cactus only built the short-read ones with --giraffe clip).
#
# vg giraffe creates missing indexes itself the first time it runs with a preset,
# so we map a small test set (1000 ONT reads) with "-b r10" next to a copy of
# athal.gbz + athal.dist. The indexes giraffe generates are then copied into
# pangenome/. Existing files there are never overwritten (cp -n).
#
# Run from the project folder:   qsub pangenome_longread_index.sh
#
# Output (new files only):
#   pangenome/athal.longread.*            long-read minimizer + zipcode indexes
#   pangenome/logs/longread_index_test.txt  vg stats of the 1000 test reads

set -euo pipefail

cd "$PBS_O_WORKDIR" || exit 1
source "$PBS_O_WORKDIR/.venv/bin/activate"

# === CONFIGURATION ===
THREADS=16
NAME=athal
PG="$PBS_O_WORKDIR/pangenome"
READS="$PBS_O_WORKDIR/sekvence/filtlong2/SRR39919499_filtered.fastq.gz"  # Col-0 ONT, filtered
N_READS=1000
PRESET=r10                 # giraffe long-read preset (ONT R10)

WORKDIR="${SCRATCHDIR:?SCRATCHDIR is not set}/longread_idx"
mkdir -p "$WORKDIR/idx" "$WORKDIR/tmp"
export TMPDIR="$WORKDIR/tmp"
export TMP="$TMPDIR"
export TEMP="$TMPDIR"

# Copy back new index files when the job exits (also on failure); never overwrite
save_results() {
    for f in "$WORKDIR"/idx/*; do
        [[ -f "$f" ]] || continue
        b=$(basename "$f")
        case "$b" in
            "$NAME.gbz"|"$NAME.dist") continue ;;   # copies of the inputs
        esac
        if [[ -e "$PG/$b" ]]; then
            echo "SKIP (already exists): pangenome/$b"
        else
            cp -n "$f" "$PG/$b" && echo "NEW: pangenome/$b"
        fi
    done
    [[ -s "$WORKDIR/test_stats.txt" && ! -e "$PG/logs/longread_index_test.txt" ]] \
        && cp -n "$WORKDIR/test_stats.txt" "$PG/logs/longread_index_test.txt"
    true
}
trap save_results EXIT

echo "=== Checking tools and inputs ==="
command -v vg
vg version | head -n 1
for f in "$PG/$NAME.gbz" "$PG/$NAME.dist" "$READS"; do
    [[ -s "$f" ]] || { echo "ERROR: missing $f" >&2; exit 1; }
done
if ls "$PG"/"$NAME".longread.* >/dev/null 2>&1; then
    echo "Long-read indexes already exist in pangenome/, nothing to do:"
    ls -l "$PG"/"$NAME".longread.*
    exit 0
fi

echo "=== Copying graph and distance index to scratch ==="
cp "$PG/$NAME.gbz" "$PG/$NAME.dist" "$WORKDIR/idx/"
echo "Before: $(ls "$WORKDIR/idx" | paste -sd' ' -)"

echo "=== Taking the first $N_READS reads as a test set ==="
# process substitution: zcat being cut off by head does not fail the job
head -n $(( N_READS * 4 )) < <(zcat "$READS") > "$WORKDIR/test_reads.fq"
echo "Test reads: $(( $(wc -l < "$WORKDIR/test_reads.fq") / 4 ))"

echo "=== vg giraffe -b $PRESET (builds the missing long-read indexes) ($(date)) ==="
cd "$WORKDIR"
vg giraffe \
    -Z "idx/$NAME.gbz" \
    -b "$PRESET" \
    -f test_reads.fq \
    -t "$THREADS" \
    > test.gam
echo "After:  $(ls "$WORKDIR/idx" | paste -sd' ' -)"

echo "=== Sanity check: mapping statistics of the test reads ==="
{
    echo "# vg giraffe -b $PRESET, first $N_READS reads of $(basename "$READS")"
    echo "# $(vg version | head -n 1)   $(date)"
    vg stats -a test.gam
} | tee test_stats.txt

echo "=== Finished ($(date)) ==="
