#!/bin/bash
#PBS -N pangenome_stats
#PBS -l select=1:ncpus=8:mem=16gb
#PBS -l walltime=02:00:00
#PBS -j oe
#
# Evaluation of the A. thaliana pangenome built by pangenome.sh
# or by pangenome_ref.sh (Minigraph-Cactus, 8 accessions, any reference).
#
# Run as a job:       qsub graph_stats.sh
# Or interactively:   bash graph_stats.sh   (on a compute node, not the login node)
#
# All tables go to graph_stats/, all figures to graph_stats/figures/.

set -euo pipefail

# === ENVIRONMENT ===
PROJECT_DIR="${PBS_O_WORKDIR:-/storage/plzen1/home/pavlinap/tymovy_projekt}"
cd "$PROJECT_DIR" || exit 1
source "$PROJECT_DIR/.venv/bin/activate"

# === CONFIGURATION ===
THREADS="${PBS_NCPUS:-8}"
# Which pangenome to evaluate. Default: the Col0 graph from pangenome.sh.
# For a graph from pangenome_ref.sh:  qsub -v PG=pangenome_ref_Can0 graph_stats.sh
PG="${PG:-pangenome}"
NAME=athal                        # --outName used in pangenome.sh / pangenome_ref.sh
if [[ "$PG" == "pangenome" ]]; then
    OUT=graph_stats               # keeps the original location for the Col0 run
else
    OUT="$PG/graph_stats"
fi
# Reference of this graph (written by pangenome_ref.sh; Col0 otherwise)
REF=$(cat "$PG/REFERENCE.txt" 2>/dev/null || echo Col0)
FIG="$OUT/figures"
TMP="$OUT/tmp"
mkdir -p "$OUT" "$FIG" "$TMP"

FULL_GBZ="$PG/$NAME.full.gbz"     # full graph
CLIP_GBZ="$PG/$NAME.gbz"          # clipped graph (used for mapping)
CLIP_GFA="$PG/$NAME.gfa.gz"       # clipped graph, GFA
VCF="$PG/$NAME.vcf.gz"            # variants vs the reference
NORM="$OUT/$NAME.norm.vcf.gz"     # VCF with multi-allelic sites split

echo "=== Checking tools and inputs ==="
for tool in vg bcftools panacus python3; do command -v "$tool"; done
for f in "$FULL_GBZ" "$CLIP_GBZ" "$CLIP_GFA" "$VCF"; do
    [[ -s "$f" ]] || { echo "ERROR: missing $f" >&2; exit 1; }
done

# Non-reference accessions = the samples in the VCF (the reference is not one)
mapfile -t samples < <(bcftools query -l "$VCF")
echo "Graph: $PG   Reference: $REF   Samples in VCF: ${samples[*]}"
# Plotting libraries go into a personal folder, because the shared .venv
# belongs to another user and is not writable for everyone.
PYLIBS="$HOME/pylibs"
export PYTHONPATH="$PYLIBS${PYTHONPATH:+:$PYTHONPATH}"
python3 -c "import pandas, matplotlib, numpy" 2>/dev/null \
    || pip install --quiet --target "$PYLIBS" pandas matplotlib numpy

# ---------------------------------------------------------------------------
echo "=== 1. Input check: chromosomes kept per assembly (expect 5) ==="
grep -c KEEP "$PG"/logs/*.kept.txt | tee "$OUT/01_input_chromosomes.txt"

# ---------------------------------------------------------------------------
echo "=== 2. Graph size: full vs clipped ==="
{
    echo -e "graph\tnodes\tedges\tlength_bp"
    for pair in "full:$FULL_GBZ" "clipped:$CLIP_GBZ"; do
        label="${pair%%:*}"; file="${pair#*:}"
        vg stats -lz "$file" \
            | awk -v n="$label" '{v[$1]=$2} END{print n"\t"v["nodes"]"\t"v["edges"]"\t"v["length"]}'
    done
} | tee "$OUT/02_graph_size.tsv"

# ---------------------------------------------------------------------------
echo "=== 3. Sequence of each accession retained in the clipped graph ==="
# The reference is stored as the reference path, so it is not listed by -H.
{
    echo -e "sample\tbp_in_clipped_graph"
    vg paths -x "$CLIP_GBZ" -H -E \
        | awk '{split($1,a,"#"); s[a[1]]+=$2} END{for(k in s) print k"\t"s[k]}' \
        | sort
} | tee "$OUT/03_bp_per_sample.tsv"

# ---------------------------------------------------------------------------
echo "=== 4. VCF: normalize and overall statistics ==="
bcftools norm -m -any --threads "$THREADS" "$VCF" -Oz -o "$NORM"
bcftools stats -s - "$NORM" > "$OUT/04_bcftools_stats.txt"

grep "^SN" "$OUT/04_bcftools_stats.txt" | cut -f3,4 | tee "$OUT/04_summary_numbers.tsv"
grep "^TSTV" "$OUT/04_bcftools_stats.txt" | cut -f5 | sed 's/^/Ts\/Tv\t/' | tee -a "$OUT/04_summary_numbers.tsv"

n_sv=$(bcftools view -H -i 'abs(strlen(ALT)-strlen(REF))>=50' "$NORM" | wc -l)
echo -e "SVs (>=50 bp):\t$n_sv" | tee -a "$OUT/04_summary_numbers.tsv"

# Per-sample haploid genotype counts (ref / alt / missing)
{
    echo -e "sample\thap_ref\thap_alt\tmissing"
    grep "^PSC" "$OUT/04_bcftools_stats.txt" | cut -f3,12,13,14
} | tee "$OUT/04_per_sample_genotypes.tsv"

# ---------------------------------------------------------------------------
echo "=== 5. Per-accession SNPs / indels / SVs vs $REF ==="
# Subset the sample FIRST, then filter on its genotype (filtering with -s in the
# same command would test GT across all samples).
{
    echo -e "sample\tSNPs\tIndels_lt50\tSVs_ge50"
    for s in "${samples[@]}"; do
        bcftools view -s "$s" -Ou "$NORM" \
            | bcftools view -i 'GT="alt"' -Ob -o "$TMP/$s.bcf"
        snp=$(bcftools view -v snps -H "$TMP/$s.bcf" | wc -l)
        ind=$(bcftools view -v indels -i 'abs(strlen(ALT)-strlen(REF))<50' -H "$TMP/$s.bcf" | wc -l)
        sv=$(bcftools view -i 'abs(strlen(ALT)-strlen(REF))>=50' -H "$TMP/$s.bcf" | wc -l)
        echo -e "$s\t$snp\t$ind\t$sv"
        rm -f "$TMP/$s.bcf"
    done
} | tee "$OUT/05_per_sample_counts.tsv"

# ---------------------------------------------------------------------------
echo "=== 6. Indel/SV length distribution and allele-sharing spectrum ==="
# Length difference ALT-REF for every length-changing variant (negative = deletion)
bcftools query -f '%REF\t%ALT\n' "$NORM" \
    | awk -F'\t' '{d=length($2)-length($1); if(d!=0) print d}' > "$OUT/06_indel_lengths.txt"

# In how many of the non-reference accessions is each variant present?
# All of them = the reference is the odd one out.
{
    echo -e "n_accessions_with_alt\tn_variants"
    bcftools query -f '[%GT\t]\n' "$NORM" \
        | awk -F'\t' '{c=0; for(i=1;i<=NF;i++) if($i=="1") c++; print c}' \
        | sort -n | uniq -c | awk '{print $2"\t"$1}'
} | tee "$OUT/06_allele_sharing.tsv"

# ---------------------------------------------------------------------------
echo "=== 7. Pangenome growth curve (clipped graph, grouped by accession) ==="
# quorum 0 = pangenome (in >=1 genome), quorum 1 = core (in all genomes); -a adds Heaps' alpha
panacus growth -S -c bp -l 1,1 -q 0,1 -a -t "$THREADS" "$CLIP_GFA" > "$OUT/07_growth_clip.tsv"
cat "$OUT/07_growth_clip.tsv"

# ---------------------------------------------------------------------------
echo "=== 8. Figures ==="
python3 - "$OUT" "$FIG" "$REF" "${#samples[@]}" <<'EOF'
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out, fig, ref, nsamp = sys.argv[1:5]
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})

# Figure 1: growth curve -------------------------------------------------------
rows = []
for line in open(f"{out}/07_growth_clip.tsv"):
    p = line.rstrip("\n").split("\t")
    if len(p) >= 3 and p[0].isdigit():
        rows.append([int(p[0]), float(p[1]), float(p[2])])
g = pd.DataFrame(rows, columns=["n", "pan", "core"])
g = g[g.n > 0]
f, ax = plt.subplots(figsize=(6, 4.5))
ax.plot(g.n, g.pan / 1e6, "o-", label="Pangenome (in ≥1 genome)")
ax.plot(g.n, g.core / 1e6, "o-", label="Core (in all genomes)")
ax.set_xlabel("Number of genomes")
ax.set_ylabel("Sequence (Mb)")
ax.set_title(f"Pangenome growth (clipped graph, reference {ref})")
ax.set_xticks(g.n)
ax.legend()
f.savefig(f"{fig}/01_growth_curve.png", dpi=200, bbox_inches="tight")

# Figure 2: per-accession variant counts --------------------------------------
c = pd.read_csv(f"{out}/05_per_sample_counts.tsv", sep="\t").sort_values("SNPs", ascending=False)
f, axes = plt.subplots(1, 3, figsize=(13, 4))
for ax, col, title in zip(axes, ["SNPs", "Indels_lt50", "SVs_ge50"],
                          ["SNPs", "Indels (<50 bp)", "SVs (≥50 bp)"]):
    ax.bar(c["sample"], c[col])
    ax.set_title(title)
    ax.tick_params(axis="x", rotation=45)
axes[0].set_ylabel(f"Variants vs {ref}")
f.suptitle(f"Variants per accession relative to {ref}")
f.tight_layout()
f.savefig(f"{fig}/02_variants_per_accession.png", dpi=200, bbox_inches="tight")

# Figure 3: indel / SV length distribution -------------------------------------
L = np.loadtxt(f"{out}/06_indel_lengths.txt", dtype=int, ndmin=1)
ins, dels = L[L > 0], -L[L < 0]
top = max(ins.max() if ins.size else 1, dels.max() if dels.size else 1)
bins = np.unique(np.logspace(0, np.log10(top + 1), 60).astype(int))
f, ax = plt.subplots(figsize=(7, 4.5))
ax.hist([ins, dels], bins=bins, histtype="step", linewidth=1.5,
        label=[f"Insertions (n={ins.size:,})", f"Deletions (n={dels.size:,})"])
ax.axvline(50, color="grey", linestyle="--")
ax.text(55, ax.get_ylim()[1] * 0.3, "50 bp (SV threshold)", color="grey")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel("Variant length (bp)")
ax.set_ylabel("Number of variants")
ax.set_title(f"Indel and SV length distribution (vs {ref})")
ax.legend()
f.savefig(f"{fig}/03_length_distribution.png", dpi=200, bbox_inches="tight")

# Figure 4: allele-sharing spectrum ----------------------------------------------
s = pd.read_csv(f"{out}/06_allele_sharing.tsv", sep="\t")
s = s[s.n_accessions_with_alt > 0]
f, ax = plt.subplots(figsize=(6, 4.5))
ax.bar(s.n_accessions_with_alt, s.n_variants / 1e3)
ax.set_xlabel(f"Number of non-reference accessions carrying the variant (of {nsamp})")
ax.set_ylabel("Variants (thousands)")
ax.set_title(f"Allele sharing ({nsamp} = {ref} carries the rare allele)")
ax.set_xticks(s.n_accessions_with_alt)
f.savefig(f"{fig}/04_allele_sharing.png", dpi=200, bbox_inches="tight")

print("Figures written to", fig)
EOF

rm -rf "$TMP"
echo "=== Done. Tables in $OUT/, figures in $FIG/ ==="
ls -1 "$OUT" "$FIG"
