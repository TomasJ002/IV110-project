# MetaCentrum Illumina orchestration

`submit.py` submits the original PBS scripts and uses `afterok` dependencies.
It does not rewrite the six source scripts and therefore assumes their hardcoded
project paths, the single `SRR33482131` sample and their installed runtimes.

Dry-run the Illumina-only branch (requires an existing Col-0 graph):

```bash
python3 workflows/metacentrum/submit.py --illumina-only --project /storage/plzen1/home/pavlinap/tymovy_projekt
```

To submit jobs, add `--submit --record my_illumina_jobs.json`.
The full default graph includes QC, Cactus construction and Illumina processing.
Do not rerun expensive assembly construction without checking whether the
outputs already exist. Run validation on a small dataset before production.

Sequence: raw QC → trim+QC → graph/linear mapping → mapping stats;
each mapped branch independently feeds its variant caller; final comparison
waits for both variant callers. Comparison is optional via `--target`.

### Nanopore planned branch (dry-run only)

```bash
python3 workflows/metacentrum/submit.py --nanopore-only --project /storage/plzen1/home/pavlinap/tymovy_projekt
```

This plans Nanopore QC/filtering, parallel graph+linear mapping, mapping statistics, graph variant calling+filtering, linear variant calling (fixed source), and comparison. **Nanopore PBS submission is deliberately disabled** due to known original script errors. See `docs/nanopore-workflow.md`.
