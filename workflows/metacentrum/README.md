# MetaCentrum — PBS/Torque workflow

This **dependency orchestration** uses the *original, unmodified* PBS scripts from `scripts/` (English-language functional directories). It calls `qsub` from the login node, setting `afterok` dependencies. It is not a Nextflow implementation: preserving the validated site's original PBS resource directives is safer than silently translating them.

## Run

From the cloned repository (not from the project data directory):

```bash
python3 workflows/metacentrum/submit.py --project /storage/plzen1/home/pavlinap/tymovy_projekt
python3 workflows/metacentrum/submit.py --project /storage/plzen1/home/pavlinap/tymovy_projekt --submit
# Optional chromosome-parallel PGGB branch:
python3 workflows/metacentrum/submit.py --project /storage/plzen1/home/pavlinap/tymovy_projekt --with-pggb --submit
```

**Prerequisite:** The scripts execute in `$PBS_O_WORKDIR`, with absolute dataset paths hardcoded to `/storage/plzen1/home/pavlinap/tymovy_projekt`; that project must contain the same original assemblies, nuclear Col-0 FASTA, .venv, reads, and tools. Set the working directory via `qsub -d`. The scripts are not automatically copied into the project. Verify that PBS's `PBS_O_WORKDIR` resolves to the data project on your cluster. No data are included in Git.

**Known critical check:** `pangenome_ref.sh` outputs `pangenome_ref_Col0`, while the graph QC `graph_stats.sh` may default to `pangenome`. Confirm the `PG` setting and required outputs for your installed script version before submitting the full plan. `pggb.sh` uses per-chromosome `CHR` and `MODE=combine`; its combined outputs are not automatically substituted for Cactus in the read-mapping branch.

**Nanopore:** ONT scripts use inconsistent input and container locations (`sekvence/filtlong1`, `sekvence/filtlong2`, `nanopore_sekvencie`). They are retained under `original/` but deliberately **not automatically submitted** until the correct input path and filtration protocol are reconciled. The same applies to PanSketch comparisons.

**Validation:** `python -m py_compile workflows/metacentrum/submit.py`. Dry-run before --submit. Neither biological execution nor PBS acceptance has been verified here.

The orchestrator uses `cwd=--project` for `qsub` so PBS sets `PBS_O_WORKDIR` to the data project. It injects `PG=pangenome_ref_Col0` into the graph-statistics job to match the selected reference output.
