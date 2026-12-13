# Authoritative Illumina processing sequence

The six main scripts are preserved byte-for-byte in `scripts/`:

1. `01_short_read_qc.sh`: raw FastQC and MultiQC.
2. `02_short_read_trim_qc.sh`: fastp, post-trim FastQC and MultiQC.
3. `03a_short_read_map_pangenome.sh` and `03b_short_read_map_linear.sh`: two concurrent paths.
4. `04_short_read_mapping_stats.sh`: waits for both alignments.
5. `05a_short_read_variant_call_pangenome.sh` and `05b_short_read_variant_call_linear.sh`: independent per-mapping callers.
6. Optional `06_short_read_variant_comparison.sh`: waits for both variant calls.

The assembly/graph construction branch is a prerequisite to graph mapping,
not part of the six read-processing scripts.

MetaCentrum: PBS dependency orchestrator submits unchanged scripts.
Terra: portable WDL task-level adaptation, not yet tested and not feature-equivalent.
Galaxy: stage-mapped YAML scaffold, requiring server-specific tools and validation.

**Cross-platform equivalence is an engineering target, not a validated result.**
