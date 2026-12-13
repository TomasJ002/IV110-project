#!/bin/bash
#PBS -N athal_pansketch_ctrl
#PBS -l select=1:ncpus=16:mem=64gb:scratch_local=50gb
#PBS -l walltime=02:00:00
#PBS -j oe
#
# Control for the cross-tool table in pansketch_compare/ (MC full vs PGGB, four strategies).
# Question: is the low RandomWalks Jaccard (0.0158) caused by the two tools' different graph
# layout, or simply by sampling only ~2 Mb (200 walks x 10 kb) of a ~170 Mb pangenome?
#
#   A. All four strategies on two Minigraph-Cactus graphs with the SAME sequence
#      (HaplotypePaths J = 1 in pansketch_compare/haplotype_paths.tsv):
#        MC_full vs refCol0_full   same tool, same reference (rebuild), near-identical layout
#        MC_full vs refCan0_full   same tool, different reference
#   (A same-graph, two-seed RandomWalks baseline was tried in the first run, job 26399824,
#    but pansketch refuses to compare sketches with different walk seeds by design; dropped.)
#
# If these give RandomWalks J about as low as MC vs PGGB, the number reflects sampling, not layout.
# Same binary and thesis parameters as pansketch_compare.sh.
#
# Run from the project folder:   qsub pansketch_control.sh
# Others: qsub -v OUTDIR=pansketch_control_$USER pansketch_control.sh
#
# Output: $OUTDIR (default pansketch_compare/control/)
#   control.csv        all rows: graph_a, graph_b, strategy, jaccard, containments, ...
#   logs/, provenance.txt

set -euo pipefail

cd "$PBS_O_WORKDIR" || exit 1

# === CONFIGURATION ===
THREADS=16
OUTDIR="${OUTDIR:-pansketch_compare/control}"
[[ "$OUTDIR" == /* ]] || OUTDIR="$PBS_O_WORKDIR/$OUTDIR"
PANSKETCH="$PBS_O_WORKDIR/pansketch_compare/bin/pansketch"

# Thesis study parameters (identical to pansketch_compare.sh)
K=21
SKETCH_SIZE=5000
WALK_COUNT=200
WALK_BP_LIMIT=10000
WALK_NODE_LIMIT=100000
WALK_SEED=67
WINDOW=200
HLL_PRECISION=12
COMMON=(--k "$K" --sketch-size "$SKETCH_SIZE" --walk-count "$WALK_COUNT"
        --walk-bp-limit "$WALK_BP_LIMIT" --walk-node-safety-limit "$WALK_NODE_LIMIT"
        --variant-window-size "$WINDOW" --hll-precision "$HLL_PRECISION")
FLAGS=("${COMMON[@]}" --walk-seed "$WALK_SEED")

declare -A GRAPH=(
    [MC_full]=pangenome/athal.full.gfa.gz
    [refCol0_full]=pangenome_ref_Col0/athal.full.gfa.gz
    [refCan0_full]=pangenome_ref_Can0/athal.full.gfa.gz
)

WORKDIR="${SCRATCHDIR:?SCRATCHDIR is not set}/pansketch_ctrl"
mkdir -p "$WORKDIR/gfa" "$WORKDIR/log" "$WORKDIR/tmp" "$WORKDIR/sk"
if ! mkdir -p "$OUTDIR" 2>/dev/null || [[ ! -w "$OUTDIR" ]]; then
    echo "ERROR: cannot write to $OUTDIR." >&2
    echo "       Use your own output folder:  qsub -v OUTDIR=pansketch_control_$USER pansketch_control.sh" >&2
    exit 1
fi
export TMPDIR="$WORKDIR/tmp"
export TMP="$TMPDIR"
export TEMP="$TMPDIR"

save_results() {
    [[ -s "$WORKDIR/control.csv" ]] && cp -a "$WORKDIR/control.csv" "$OUTDIR/"
    mkdir -p "$OUTDIR/logs"
    cp -a "$WORKDIR"/log/. "$OUTDIR/logs/" 2>/dev/null || true
    chmod -R a+rX "$OUTDIR" 2>/dev/null || true
    true
}
trap save_results EXIT

echo "=== Checking binary and inputs ==="
[[ -x "$PANSKETCH" ]] || { echo "ERROR: $PANSKETCH not found" >&2; exit 1; }
for label in "${!GRAPH[@]}"; do
    [[ -s "${GRAPH[$label]}" ]] || { echo "ERROR: missing ${GRAPH[$label]} ($label)" >&2; exit 1; }
done
TIMER=""
/usr/bin/time -v true >/dev/null 2>&1 && TIMER="/usr/bin/time -v"

{
    echo "date            $(date -Is)"
    echo "host            $(hostname)"
    echo "user            $USER"
    echo "outdir          $OUTDIR"
    echo "pansketch       $("$PANSKETCH" --version 2>&1 | head -1)"
    echo "commit          $(cat "$(dirname "$PANSKETCH")/COMMIT" 2>/dev/null || echo unknown)"
    echo "binary_sha256   $(sha256sum "$PANSKETCH" | cut -d' ' -f1)"
    echo "k $K  sketch_size $SKETCH_SIZE  walk_count $WALK_COUNT  walk_bp_limit $WALK_BP_LIMIT"
    echo "walk_node_limit $WALK_NODE_LIMIT  walk_seed $WALK_SEED  window $WINDOW  hll $HLL_PRECISION"
    for label in $(printf '%s\n' "${!GRAPH[@]}" | sort); do
        echo "graph  $label  ${GRAPH[$label]}  sha256 $(sha256sum "${GRAPH[$label]}" | cut -d' ' -f1)"
    done
} > "$OUTDIR/provenance.txt"
cat "$OUTDIR/provenance.txt"

echo "=== 1. Decompressing graphs to scratch ($(date)) ==="
for label in "${!GRAPH[@]}"; do
    zcat "${GRAPH[$label]}" > "$WORKDIR/gfa/$label.gfa" &
done
wait
ls -l "$WORKDIR/gfa"

echo "=== 2. Running the two dist-all comparisons in parallel ($(date)) ==="
pids=()
for b in refCol0_full refCan0_full; do
    $TIMER "$PANSKETCH" dist-all "$WORKDIR/gfa/MC_full.gfa" "$WORKDIR/gfa/$b.gfa" "${FLAGS[@]}" \
        --csv-out "$WORKDIR/tmp/all_$b.csv" > "$WORKDIR/log/dist_all_MC_full_$b.log" 2>&1 &
    pids+=($!)
done
fail=0
for p in "${pids[@]}"; do wait "$p" || fail=1; done
(( fail == 0 )) || { echo "ERROR: a pansketch run failed, see logs/" >&2; exit 1; }

echo "=== 3. Collecting results ($(date)) ==="
head -n 1 "$WORKDIR/tmp/all_refCol0_full.csv" | sed 's/^/graph_a,graph_b,/' > "$WORKDIR/control.csv"
for b in refCol0_full refCan0_full; do
    tail -n +2 "$WORKDIR/tmp/all_$b.csv" | sed "s/^/MC_full,$b,/" >> "$WORKDIR/control.csv"
done
column -s, -t "$WORKDIR/control.csv" | cut -c1-150

echo "=== Finished ($(date)) ==="
