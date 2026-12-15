# Nanopore integration into the existing workflows

This version uses **one workflow per platform**:

- `workflows/metacentrum/submit.py`: existing PBS dependency orchestrator with `--with-nanopore` and `--nanopore-only`. Nanopore submission is intentionally blocked pending GAM directory, missing cleanup-function and VCF compatibility fixes.
- `workflows/terra/arabidopsis_reads.wdl`: unified `ArabidopsisReadAnalysis` with conditional Illumina and Nanopore branches. Prebuilt indexes are supplied as inputs; cloud execution is not yet validated.
- `workflows/galaxy/arabidopsis_workflow.gxwf.yml`: both branches, with namespaced step IDs, as a non-import-tested adaptation scaffold.

The scientific scripts in `scripts/` are source snapshots, unchanged. We do not automatically equate graph/linear VCF coordinates. The Nanopore comparison stage currently reports counts and not exact concordance in Terra.
