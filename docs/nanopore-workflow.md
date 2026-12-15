# Nanopore workflow integration — 15 December 2026

The three new source files are preserved byte-for-byte in `scripts/` and indexed in `scripts/MANIFEST.csv`:

- `read_mapping/nanopore/longread_mapping_stats.sh`
- `variant_analysis/nanopore/variant_call_long_linear_fixed.sh`
- `variant_analysis/nanopore/variant_comparison_nanopore.sh`

## Proposed common dependency graph

`Nanopore input -> Filtlong -> {GraphAligner, minimap2} -> mapping statistics; GraphAligner -> vg pack/call -> bcftools filtering; minimap2 -> bcftools mpileup/call/norm/filter; both VCFs -> variant comparison`.

The report from the original experiment used sample SRR39919499. Platform adapters are intentionally separate from originals.

## MetaCentrum

`workflows/metacentrum/submit.py --nanopore-only` produces an **offline scheduling plan** (requires project directory, `.venv`, and prebuilt `pangenome/athal.gbz`, `pangenome/athal.gfa.gz`, and `Col0_nuclear.fna`). It does **not** schedule jobs unless `--submit` is passed. Submission of Nanopore jobs is deliberately blocked pending correction of the following source defects:

1. `graphaligner.sh` publishes its GAM under `graphaligner2/` but both `vg_call_nanopore.sh` and `longread_mapping_stats.sh` read from `graphaligner/`.
2. `graphaligner.sh`, `vg_call_nanopore.sh`, and `longread_mapping_stats.sh` call `clean_scratch` without a definition in the exported versions.
3. Several original scripts reference the project by absolute path and assume specific `SCRATCHDIR` and source formats.
4. Graph construction in `pangenome_ref.sh` and Nanopore map inputs under `pangenome/` are not necessarily the same graph build.
5. The graph source may have version-dependent `vg` options and mapping-output compatibility requirements.

The MetaCentrum Illumina branch remains unchanged. Prior to actual Nanopore execution, reconcile the scripts and verify all generated files and datasets; then enable submission only after running dry-run and validating an end-to-end test. Never assume a successful `bash -n` means runtime correctness.

## Terra

`workflows/terra/arabidopsis_nanopore.wdl` is a cloud-native **WDL 1.0 draft**. It accepts a prebuilt nuclear reference, GBZ graph, uncompressed GFA, and gzipped Nanopore FASTQ. It contains distinct QC, filtering, parallel GraphAligner/minimap2 mapping, mapping report, graph/linear variant calling, and filtered-VCF count comparison tasks. All container strings are required user inputs: each image must be built and checked for the exact commands used in its tasks. Actual Terra execution, input sizing and reference index compatibility are not validated. The mapping statistics task produces raw tool reports, not the exact specialized unique-read and perfect-alignment table computed by the original Bash script.

## Galaxy

`workflows/galaxy/arabidopsis_nanopore.gxwf.yml` is a **Galaxy Format2 planning scaffold**. Every `REPLACE_WITH_*` tool must be mapped to a real target Galaxy instance and corresponding actual input/output port names, then imported and executed. It is not asserted to be currently importable.

## Variant comparison caveat

`variant_comparison_nanopore.sh` performs exact `bcftools isec` in the MetaCentrum experiment. Exact intersection and concordance are only scientifically interpretable if reference sequences, coordinate systems, contig names, and normalization match. Terra/Galaxy drafts intentionally compare category/total counts only until this condition is established. QUAL >=20 and DP >=10 filters are applied where implemented, but matching original filtering semantics should be validated with a small test VCF.
