#!/bin/bash
#PBS -N compare_refs
#PBS -l select=1:ncpus=1:mem=4gb
#PBS -l walltime=00:30:00
#PBS -j oe
#
# Compares the 8 pangenomes built by pangenome_ref.sh (one per reference),
# using the tables graph_stats.sh wrote into pangenome_ref_<REF>/graph_stats/.
#
# Run:  qsub compare_refs.sh      (or: bash compare_refs.sh, takes seconds)
# Output: compare_refs/  (tables + figures)

set -euo pipefail

# === ENVIRONMENT ===
PROJECT_DIR="${PBS_O_WORKDIR:-/storage/plzen1/home/pavlinap/tymovy_projekt}"
cd "$PROJECT_DIR" || exit 1
source "$PROJECT_DIR/.venv/bin/activate"
export PYTHONPATH="$HOME/pylibs${PYTHONPATH:+:$PYTHONPATH}"

OUT=compare_refs
mkdir -p "$OUT/figures"

# ---------------------------------------------------------------------------
echo "=== 1. Did every run finish and get evaluated? ==="
{
    echo -e "reference\tstatus\tref_chromosomes_named_Chr1-5\tvcf_contigs"
    for d in pangenome_ref_*/; do
        d=${d%/}; ref=${d#pangenome_ref_}
        missing=()
        for f in athal.gbz athal.dist athal.min athal.full.gbz athal.vcf.gz REFERENCE.txt \
                 graph_stats/02_graph_size.tsv graph_stats/05_per_sample_counts.tsv \
                 graph_stats/07_growth_clip.tsv; do
            [[ -s "$d/$f" ]] || missing+=("$f")
        done
        status=OK; (( ${#missing[@]} )) && status="MISSING: ${missing[*]}"
        nchr=$( (awk '$2=="KEEP" && $3 ~ /^Chr[1-5]$/' "$d/logs/$ref.kept.txt" 2>/dev/null || true) | wc -l)
        contigs=$(bcftools view -h "$d/athal.vcf.gz" 2>/dev/null \
                  | grep '^##contig' | sed 's/.*ID=\([^,>]*\).*/\1/' | paste -sd, - || true)
        echo -e "$ref\t$status\t$nchr\t${contigs:-?}"
    done
} | tee "$OUT/01_run_check.tsv"

# ---------------------------------------------------------------------------
echo "=== 2. Reproducibility: original Col0 graph vs pangenome_ref_Col0 ==="
if [[ -s graph_stats/02_graph_size.tsv && -s pangenome_ref_Col0/graph_stats/02_graph_size.tsv ]]; then
    paste graph_stats/02_graph_size.tsv pangenome_ref_Col0/graph_stats/02_graph_size.tsv \
        | tee "$OUT/02_reproducibility.tsv"
    echo "(left = pangenome/, right = pangenome_ref_Col0/; the numbers should match)"
else
    echo "skipped: one of the two graph_stats folders is missing"
fi

# ---------------------------------------------------------------------------
echo "=== 3. Comparison table and figures ==="
python3 - "$OUT" <<'EOF'
import glob, os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = sys.argv[1]
fig = f"{out}/figures"
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
ORDER = ["Col0", "Can0", "Tac0", "Neo6", "Lerik1", "Ker5", "UKID93", "IPPal0"]

rows, snp = [], {}
for d in sorted(glob.glob("pangenome_ref_*")):
    st = f"{d}/graph_stats"
    if not os.path.isfile(f"{st}/02_graph_size.tsv"):
        continue
    ref = d[len("pangenome_ref_"):]
    if os.path.isfile(f"{d}/REFERENCE.txt"):
        ref = open(f"{d}/REFERENCE.txt").read().strip()
    r = {"reference": ref}

    gs = pd.read_csv(f"{st}/02_graph_size.tsv", sep="\t").set_index("graph")
    r["full_Mb"] = gs.loc["full", "length_bp"] / 1e6
    r["clipped_Mb"] = gs.loc["clipped", "length_bp"] / 1e6
    r["clipped_nodes_M"] = gs.loc["clipped", "nodes"] / 1e6

    sn = {}
    for line in open(f"{st}/04_summary_numbers.tsv"):
        p = [x.strip() for x in line.rstrip("\n").split("\t")]
        if len(p) >= 2:
            sn[p[0]] = p[1]
    r["SNPs"] = int(sn.get("number of SNPs:", 0))
    r["indels"] = int(sn.get("number of indels:", 0))
    r["SVs_ge50"] = int(sn.get("SVs (>=50 bp):", 0))
    r["TsTv"] = float(sn.get("Ts/Tv", "nan"))

    g = [line.split("\t") for line in open(f"{st}/07_growth_clip.tsv")]
    g = [(int(p[0]), float(p[1]), float(p[2])) for p in g if p[0].isdigit() and len(p) >= 3]
    n, pan, core = max(g)
    r["pan_Mb"] = pan / 1e6
    r["core_Mb"] = core / 1e6
    r["added_by_last_genome_Mb"] = (pan - sorted(g)[-2][1]) / 1e6
    rows.append(r)

    c = pd.read_csv(f"{st}/05_per_sample_counts.tsv", sep="\t")
    snp[ref] = dict(zip(c["sample"], c["SNPs"]))

if not rows:
    sys.exit("No pangenome_ref_*/graph_stats folders found")

T = pd.DataFrame(rows)
T["reference"] = pd.Categorical(T["reference"], [x for x in ORDER if x in set(T.reference)] +
                                sorted(set(T.reference) - set(ORDER)))
T = T.sort_values("reference")
T.to_csv(f"{out}/03_summary_by_reference.tsv", sep="\t", index=False, float_format="%.2f")
print(T.to_string(index=False, float_format=lambda v: f"{v:.2f}"))

# Accession x reference SNP matrix (rows = accession, columns = reference)
M = pd.DataFrame(snp)
names = [x for x in ORDER if x in set(M.index) | set(M.columns)]
names += sorted((set(M.index) | set(M.columns)) - set(names))
M = M.reindex(index=names, columns=names)
M.to_csv(f"{out}/04_snp_matrix.tsv", sep="\t", float_format="%.0f")

# Symmetry check: SNPs(A vs ref B) should be close to SNPs(B vs ref A)
pairs = []
for i, a in enumerate(names):
    for b in names[i + 1:]:
        x, y = M.loc[a, b], M.loc[b, a]
        if np.isfinite(x) and np.isfinite(y):
            pairs.append({"A": a, "B": b, "A_vs_refB": int(x), "B_vs_refA": int(y),
                          "ratio": x / y})
P = pd.DataFrame(pairs)
P.to_csv(f"{out}/05_snp_symmetry.tsv", sep="\t", index=False, float_format="%.3f")
if len(P):
    print("\nSNP symmetry ratio (1.00 = same count whichever accession is the reference):")
    print(P["ratio"].describe().to_string(float_format=lambda v: f"{v:.3f}"))

# Figure 1: graph size, pan and core per reference ------------------------------
f, ax = plt.subplots(figsize=(8, 4.5))
x = np.arange(len(T))
w = 0.27
ax.bar(x - w, T.full_Mb, w, label="Full graph")
ax.bar(x, T.clipped_Mb, w, label="Clipped graph (= pangenome)")
ax.bar(x + w, T.core_Mb, w, label="Core (in all 8)")
ax.set_xticks(x)
ax.set_xticklabels(T.reference.astype(str), rotation=45, ha="right")
ax.set_ylabel("Sequence (Mb)")
ax.set_xlabel("Reference used for construction")
ax.set_title("Pangenome size depending on the reference")
ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.01, 0.5))
f.savefig(f"{fig}/01_size_by_reference.png", dpi=200, bbox_inches="tight")

# Figure 2: pairwise SNP heatmap ------------------------------------------------
V = M.values / 1e3
f, ax = plt.subplots(figsize=(7, 6))
im = ax.imshow(V, cmap="viridis")
ax.set_xticks(range(len(names)))
ax.set_xticklabels(names, rotation=45, ha="right")
ax.set_yticks(range(len(names)))
ax.set_yticklabels(names)
ax.set_xlabel("Reference")
ax.set_ylabel("Accession")
mid = np.nanmean(V)
for i in range(len(names)):
    for j in range(len(names)):
        if np.isfinite(V[i, j]):
            ax.text(j, i, f"{V[i, j]:.0f}", ha="center", va="center", fontsize=8,
                    color="white" if V[i, j] < mid else "black")
f.colorbar(im, ax=ax, label="SNPs (thousands)")
ax.set_title("SNPs between accessions (accession vs reference)")
ax.spines[:].set_visible(False)
f.savefig(f"{fig}/02_snp_heatmap.png", dpi=200, bbox_inches="tight")

# Figure 3: symmetry scatter ----------------------------------------------------
if len(P):
    f, ax = plt.subplots(figsize=(5.5, 5.5))
    ax.scatter(P.A_vs_refB / 1e3, P.B_vs_refA / 1e3)
    lo = min(P.A_vs_refB.min(), P.B_vs_refA.min()) / 1e3 * 0.95
    hi = max(P.A_vs_refB.max(), P.B_vs_refA.max()) / 1e3 * 1.05
    ax.plot([lo, hi], [lo, hi], "--", color="grey", label="same count both ways")
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.set_xlabel("SNPs of A with B as reference (thousands)")
    ax.set_ylabel("SNPs of B with A as reference (thousands)")
    ax.set_title("Does the choice of reference change SNP counts?")
    ax.legend(frameon=False)
    f.savefig(f"{fig}/03_snp_symmetry.png", dpi=200, bbox_inches="tight")

print("\nTables and figures written to", out)
EOF

echo "=== Done ==="
ls -1 "$OUT" "$OUT/figures"
