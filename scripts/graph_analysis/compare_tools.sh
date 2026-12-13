#!/bin/bash
#PBS -N compare_tools
#PBS -l select=1:ncpus=4:mem=8gb:scratch_local=10gb
#PBS -l walltime=01:00:00
#PBS -j oe
#
# Compares the Minigraph-Cactus graph (pangenome/) with the PGGB graph (pangenome_pggb/):
# variants per accession vs Col0, counted the same way for both (as graph_stats.sh steps 4-5).
# The VCFs are normalized afresh from pangenome/athal.vcf.gz and pangenome_pggb/athal.vcf.gz
# (graph_stats/athal.norm.vcf.gz from 11 Nov is truncated: its BGZF end block is missing).
#
# Run from the project folder:  qsub compare_tools.sh   (about 10 min)
# Redraw the figure only (seconds, from the existing tables):  PLOT_ONLY=1 bash compare_tools.sh
# Output: compare_tools/  (table + figure for the final presentation)

set -euo pipefail

# === ENVIRONMENT ===
PROJECT_DIR="${PBS_O_WORKDIR:-/storage/plzen1/home/pavlinap/tymovy_projekt}"
cd "$PROJECT_DIR" || exit 1
source "$PROJECT_DIR/.venv/bin/activate"
export PYTHONPATH="$HOME/pylibs${PYTHONPATH:+:$PYTHONPATH}"

OUT=compare_tools
mkdir -p "$OUT/figures"
TMP="${SCRATCHDIR:-$OUT}/tmp_compare_tools"
mkdir -p "$TMP"
trap 'rm -rf "$TMP"; chmod -R a+rX "$OUT" 2>/dev/null || true' EXIT

THREADS="${PBS_NCPUS:-4}"
declare -A VCF=( [MC]=pangenome/athal.vcf.gz [PGGB]=pangenome_pggb/athal.vcf.gz )
declare -A NORM=( [MC]="$TMP/MC.norm.vcf.gz" [PGGB]="$TMP/PGGB.norm.vcf.gz" )

if [[ "${PLOT_ONLY:-0}" != 1 ]]; then
echo "=== 0. Normalize both VCFs (split multi-allelic sites, as graph_stats.sh step 4) ==="
{
    echo -e "tool\trecords\tSNPs\tindels\tSVs_ge50"
    for t in MC PGGB; do
        [[ -s "${VCF[$t]}" ]] || { echo "ERROR: missing ${VCF[$t]}" >&2; exit 1; }
        bcftools norm -m -any --threads "$THREADS" "${VCF[$t]}" -Oz -o "${NORM[$t]}"
        bcftools index -t "${NORM[$t]}"
        sn=$(bcftools stats "${NORM[$t]}" | awk -F'\t' '$1=="SN"{v[$3]=$4} END{print v["number of records:"]"\t"v["number of SNPs:"]"\t"v["number of indels:"]}')
        sv=$(bcftools view -H -i 'abs(strlen(ALT)-strlen(REF))>=50' "${NORM[$t]}" | wc -l)
        echo -e "$t\t$sn\t$sv"
    done
} | tee "$OUT/00_totals.tsv"
echo "(MC should match graph_stats/04_summary_numbers.tsv: 2,472,552 records, 1,822,539 SNPs, 426,674 indels)"

# ---------------------------------------------------------------------------
echo "=== 1. Per-accession SNPs / indels / SVs vs Col0, both tools ==="
# Same logic as graph_stats.sh step 5: subset the sample first, then keep its ALT genotypes.
{
    echo -e "tool\tsample\tSNPs\tIndels_lt50\tSVs_ge50"
    for t in MC PGGB; do
        for s in $(bcftools query -l "${NORM[$t]}"); do
            bcftools view -s "$s" -Ou "${NORM[$t]}" \
                | bcftools view -i 'GT="alt"' -Ob -o "$TMP/$t.$s.bcf"
            snp=$(bcftools view -v snps -H "$TMP/$t.$s.bcf" | wc -l)
            ind=$(bcftools view -v indels -i 'abs(strlen(ALT)-strlen(REF))<50' -H "$TMP/$t.$s.bcf" | wc -l)
            sv=$(bcftools view -i 'abs(strlen(ALT)-strlen(REF))>=50' -H "$TMP/$t.$s.bcf" | wc -l)
            echo -e "$t\t$s\t$snp\t$ind\t$sv"
            rm -f "$TMP/$t.$s.bcf"
        done
    done
} | tee "$OUT/01_per_sample_counts.tsv"
fi

# ---------------------------------------------------------------------------
echo "=== 2. Figure ==="
python3 - "$OUT" <<'EOF'
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = sys.argv[1]
plt.rcParams.update({"font.size": 15, "axes.spines.top": False, "axes.spines.right": False})
c = pd.read_csv(f"{out}/01_per_sample_counts.tsv", sep="\t")
w = c.pivot(index="sample", columns="tool")
order = w[("SNPs", "MC")].sort_values(ascending=False).index    # most divergent first
w = w.loc[order]

# Relative difference PGGB vs MC per accession, and whether the ranking is the same
rows = []
for col in ["SNPs", "Indels_lt50", "SVs_ge50"]:
    mc, pg = w[(col, "MC")], w[(col, "PGGB")]
    rows.append({"type": col, "MC_sum_over_accessions": int(mc.sum()), "PGGB_sum_over_accessions": int(pg.sum()),
                 "diff_pct": 100 * (pg.sum() - mc.sum()) / mc.sum(),
                 "same_ranking": list(mc.sort_values().index) == list(pg.sort_values().index)})
S = pd.DataFrame(rows)
S.to_csv(f"{out}/02_summary.tsv", sep="\t", index=False, float_format="%.1f")
print(S.to_string(index=False))

f, axes = plt.subplots(1, 3, figsize=(13, 4.6))
x = np.arange(len(order))
bw = 0.38
for ax, col, title, scale, unit in zip(
        axes, ["SNPs", "Indels_lt50", "SVs_ge50"], ["SNPs", "Indels (<50 bp)", "SVs (≥50 bp)"],
        [1e3, 1e3, 1e3], ["thousands", "thousands", "thousands"]):
    ax.bar(x - bw / 2, w[(col, "MC")] / scale, bw, label="Minigraph-Cactus", color="#1f3dbf")
    ax.bar(x + bw / 2, w[(col, "PGGB")] / scale, bw, label="PGGB", color="#9aa8e6")
    ax.set_xticks(x)
    ax.set_xticklabels(order, rotation=45, ha="right")
    ax.set_title(title)
    ax.set_ylabel(f"Variants vs Col-0 ({unit})" if col == "SNPs" else "")
h, l = axes[0].get_legend_handles_labels()
f.legend(h, l, loc="upper center", ncol=2, frameon=False)
f.tight_layout(rect=(0, 0, 1, 0.92))
f.savefig(f"{out}/figures/01_mc_vs_pggb_per_accession.png", dpi=200, bbox_inches="tight")
print("Figure written to", f"{out}/figures/01_mc_vs_pggb_per_accession.png")
EOF

echo "=== Done ==="
ls -1 "$OUT" "$OUT/figures"
