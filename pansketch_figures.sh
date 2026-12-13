#!/bin/bash
#PBS -N pansketch_figures
#PBS -l select=1:ncpus=1:mem=2gb
#PBS -l walltime=00:20:00
#PBS -j oe
#
# Figure for the final presentation from the existing pansketch results (no sketching):
#   pansketch_compare/cross_tool.csv        MC full vs PGGB, four strategies   (pansketch_compare.sh)
#   pansketch_compare/control/control.csv   MC full vs Col0 rebuild / Can0 reference (pansketch_control.sh)
# Output: pansketch_compare/figures/01_same_sequence_different_layout.png
#
# Run from the project folder:  qsub pansketch_figures.sh   (a minute)
# Only Filip can write to pansketch_compare/; others can set their own folder:
#   qsub -v FIGDIR=pansketch_figures_$USER pansketch_figures.sh
# Maintainer: Filip (xbartek1)

set -euo pipefail

PROJECT_DIR="${PBS_O_WORKDIR:-/storage/plzen1/home/pavlinap/tymovy_projekt}"
cd "$PROJECT_DIR" || exit 1
source "$PROJECT_DIR/.venv/bin/activate"
export PYTHONPATH="$HOME/pylibs${PYTHONPATH:+:$PYTHONPATH}"
export MPLCONFIGDIR="${SCRATCHDIR:-/tmp}/mpl_$USER"

FIGDIR="${FIGDIR:-pansketch_compare/figures}"
mkdir -p "$FIGDIR"
trap 'chmod -R a+rX "$FIGDIR" 2>/dev/null || true' EXIT

python3 - "$FIGDIR" <<'PY'
import sys, csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

figdir = sys.argv[1]
rows = list(csv.DictReader(open("pansketch_compare/cross_tool.csv")))
rows += list(csv.DictReader(open("pansketch_compare/control/control.csv")))
J = {(r["graph_a"], r["graph_b"], r["strategy"]): float(r["jaccard"]) for r in rows}

# Top to bottom: the same pipeline rebuilt, another backbone, another tool.
pairs = [("refCol0_full", "Same pipeline rebuilt\n(Col-0 backbone again)"),
         ("refCan0_full", "Other backbone\n(Can-0)"),
         ("PGGB",         "Other tool\n(PGGB)")]
# Colours as in the thesis (Figure 2.1).
strategies = [("HaplotypePaths", "#2A78D6", "o", +0.22),
              ("SegmentUnion",   "#EB6834", "s",  0.00),
              ("VariantWindows", "#1BAF7A", "^", -0.22)]

plt.rcParams.update({"font.size": 15, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.spines.left": False})
f, ax = plt.subplots(figsize=(12, 5.2))
for i, (b, label) in enumerate(pairs):
    y = len(pairs) - 1 - i
    for s, col, m, dy in strategies:
        v = J[("MC_full", b, s)]
        ax.plot(v, y + dy, m, color=col, ms=13, zorder=3)
        ax.annotate("1" if v == 1 else f"{v:.4f}".rstrip("0"), (v, y + dy),
                    xytext=(-12, 0), textcoords="offset points", ha="right", va="center",
                    color=col, fontsize=14)
    if i:
        ax.axhline(y + 0.5, color="#dddddd", lw=1, zorder=0)
ax.set_yticks(range(len(pairs)), [l for _, l in pairs][::-1])
ax.tick_params(axis="y", length=0)
ax.set_xlim(0.6, 1.02)
ax.set_ylim(-0.5, len(pairs) - 0.5)
ax.set_xlabel("Jaccard similarity to the Minigraph-Cactus graph (k = 21, 5,000 hashes)")
ax.grid(axis="x", color="#eeeeee", zorder=0)
handles = [plt.Line2D([], [], ls="", marker=m, color=c, ms=11) for _, c, m, _ in strategies]
f.legend(handles, [s for s, *_ in strategies], loc="upper center", ncol=3, frameon=False)
f.tight_layout(rect=(0, 0, 1, 0.91))
out = f"{figdir}/01_same_sequence_different_layout.png"
f.savefig(out, dpi=200)
print("wrote", out)
for b, _ in pairs:
    print(b, {s: J[("MC_full", b, s)] for s, *_ in strategies},
          "RandomWalks", J[("MC_full", b, "RandomWalks")])
PY
