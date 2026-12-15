# Galaxy Illumina adaptation scaffold

The Format2 YAML models the six original Illumina stages and optional VCF
comparison. It is **not yet importable as a working workflow**: tool IDs,
ports, index requirements, parameters and graph-specific wrappers must be
resolved for the target Galaxy server.

Order: FastQC → fastp + FastQC → graph Giraffe / linear BWA-MEM → mapping stats
→ graph vg pack/call / linear bcftools → optional variant comparison.

Before importing: install/identify each tool in the target Galaxy instance;
replace every `REPLACE_WITH_...` token; match tool input/output port names;
pass appropriate reference indexes; validate with Planemo and a small dataset.
Do not use the scaffold as evidence of a finished Galaxy execution.

### Nanopore adaptation scaffold

`arabidopsis_nanopore.gxwf.yml` adds the Nanopore analysis branch. It contains deliberately unresolved Galaxy tool IDs and ports; the target instance must be configured before this can be imported and run. See `docs/nanopore-workflow.md`.
