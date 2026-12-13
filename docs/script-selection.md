# Script selection and provenance

Selected source code was copied byte-for-byte from `pangenome_scripts_20261213_131751.tar.gz` into functional English-language directories. Original filenames were retained. `scripts/MANIFEST.csv` maps each chosen script to its original relative path and SHA-256.

## Selection principles

1. Keep substantive QC, Minigraph-Cactus/PGGB, graph analysis, Illumina/ONT processing, graph/linear mapping, and variant calling/comparison scripts.
2. Prefer the integrated numbered Illumina series over earlier standalone or duplicate jobs.
3. Remove explicitly old, broken or exploratory variants from the main workflow package.
4. Exclude permission and package installation jobs, downloads, scratch-generated PGGB `.params.yml` files, and tiny one-off helper commands.
5. Do not silently rewrite research scripts; paths within scripts may still refer to the original HPC project layout.

## Omitted from the curated package

- **Administration:** `chmod_project.pbs`, `install_reads.pbs`, `download.sh`, `stahovani`.
- **Superseded/duplicate/experimental:** `pangenome.sh`, `graph_stats_old.sh`, `graph_stats_pylibs.sh`, `map_short_linear_ref.sh`, `map_short_linear_ref_1.sh`, `map_short_linear_ref_2.sh`, `variant_call_short_linear.sh`, `variant_call_short_linear_zle.sh`, `short_read_trim_qc.sh`, `pangenome_mapping.sh`, `pangenome_mapping.sh`, and alternative `illumina_sekvencie/` and `sekvence/` processing jobs.
- **Generated configs:** `pangenome_pggb/chromosomes/Chr*/...params.yml` (refer to ephemeral scratch paths).
- **One-off/unclear:** `a`, `vgstats`, `short_read_unify_stats.sh`, `unified_stats_lepsie_snad.sh`.

The source archive remains a separate historical snapshot. This is a selection for workflow construction, **not** evidence that excluded scientific scripts are invalid. Review selection with the project team before declaring a final reproducibility release.
