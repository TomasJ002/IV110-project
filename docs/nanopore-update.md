# Nanopore source update (15 December 2026)

Three newly discovered scripts are included **byte-for-byte** from the shared MetaCentrum project. These are **source snapshots, not validated or connected workflow stages**. The pre-existing 30 scripts remain unchanged.

| Repository path | Role | Status |
| --- | --- | --- |
| `scripts/read_mapping/nanopore/longread_mapping_stats.sh` | Graph-vs-linear long-read alignment statistics | Needs fix and path verification |
| `scripts/variant_analysis/nanopore/variant_call_long_linear_fixed.sh` | BCFtools linear long-read calls, normalization, QUAL/DP filtering | Syntax checked; compute execution not tested |
| `scripts/variant_analysis/nanopore/variant_comparison_nanopore.sh` | Per-method counts, intersections, QUAL/DP and variant density | Syntax checked; VCF coordinate compatibility not validated |

## Integration blockers

1. `longread_mapping_stats.sh` registers `trap 'clean_scratch' EXIT` but never defines the function; an EXIT trap failure is expected.
2. The preserved `graphaligner.sh` outputs `graphaligner2/SRR39919499.gam`, but the new mapping-statistics script and preserved `vg_call_nanopore.sh` require `graphaligner/SRR39919499.gam`. Confirm which GAM is authoritative; do not silently substitute files.
3. The statistics script labels linear alignment as `BWA-MEM`, but the preserved `map_long_linear_ref.sh` runs **minimap2 -ax map-ont**. Fix the label before publishing interpretation.
4. Check whether `vg surject -D long` yields the intended reference path and whether graph BAM and linear BAM are measuring comparable read populations.
5. The comparison script assumes that the graph and linear VCFs use identical coordinate systems, chromosome names and compatible normalized alleles. Direct `bcftools isec` results are not scientifically interpretable before establishing this. The graph RAW input is called `SRR39919499.vcf`, not obviously normalized; the script describes it as `RAW_normalized`.
6. The preserved `vg_call_nanopore.sh` writes a raw `.vcf` but the comparison script requires an indexed `.filtered.vcf.gz` in `vg_variantcall_nanopore2/`. Identify the exact step creating that file (possibly an existing postprocessing script).
7. Some existing scripts invoke `clean_scratch` without defining it. Validate scratch cleanup in every branch.
8. The `bcftools norm --check-ref s` comment claims ambiguous reference bases are rewritten to N; that description is misleading. Confirm intended reference behavior and validate sample genotype depth filtering.
9. The source scripts have fixed sample IDs, directories, modules, and tool runtimes. Terra/Galaxy cannot directly reuse these PBS files.

## Planned dependency graph (not yet enabled)

```text
ONT QC + Filtlong
  |- GraphAligner => graph GAM => vg pack/call => graph filtered VCF
  |- minimap2    => linear BAM => bcftools variant_call_long_linear_fixed.sh
  |                                    |
  +---- graph BAM surjection + both BAMs => longread_mapping_stats.sh
       graph filtered VCF + linear filtered VCF => variant_comparison_nanopore.sh
```

The MetaCentrum orchestrator, Terra WDL, and Galaxy workflow are deliberately **not changed** in this source-only update. They require the blockers above to be resolved before wiring in executable Nanopore stages.

### Validation performed
- Full archive extraction succeeded.
- All three new shell scripts passed `bash -n`.
- SHA-256 manifest updated and verified locally.
- No HPC execution, functional VCF concordance test, Terra run or Galaxy import performed.
