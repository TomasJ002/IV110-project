# Galaxy Project — workflow draft

`arabidopsis_workflow.gxwf.yml` is a **Galaxy Workflow Format 2 source template**, not a verified importable `.ga` export. It captures the actual source QC/trimming branch:

paired Illumina FASTQs → FastQC raw → fastp paired trimming → FastQC trimmed.

This draft references generic `fastqc` and `fastp` tool IDs and provisional `input_1`, `input_2`, `output_1`, `output_2` parameter/output names. They **must** be checked against the exact tool versions installed on the intended Galaxy server (e.g. usegalaxy.eu) before conversion/import. There is deliberately **no fabricated `.ga` file**.

To finish: (1) choose the target Galaxy instance, (2) install/select FastQC, fastp, MultiQC, BWA-MEM, SAMtools, bcftools, vg and required custom graph tooling, (3) use the GUI workflow editor to wire the real installed tool fields, (4) export the tested workflow as `.ga`, (5) add a smoke-test history and record tool versions.

The full graph-building and variant-calling branches from `original/tymovy_projekt` are planned in `docs/workflow-map.md`. On public Galaxy instances, Cactus/PGGB/GraphAligner availability varies and cannot be presumed.

Reference: https://galaxyproject.github.io/gxformat2/v19_09.html
