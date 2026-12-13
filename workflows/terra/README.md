# Terra — WDL workflow

`arabidopsis_reads.wdl` is a cloud-native **working draft** of the Illumina branch of the original scripts: fastp trimming, parallel linear (BWA/SAMtools) and pangenome (vg Giraffe) mapping, and linear bcftools calling. It consumes **prebuilt** nuclear reference and Cactus Giraffe indexes. No original project files or paths are assumed.

## Before running

1. Upload the FASTQs, Col-0 nuclear reference and its `.fai` and BWA index files, plus `.gbz`, `.dist`, `.min`, `.zipcodes`, to a Terra workspace bucket.
2. Supply *verified immutable Docker images* containing `bwa` + `samtools`, `vg`, and `bcftools` respectively. The provided fastp image is a **placeholder**: verify its existence/version or replace it too; pin digests for reproducibility.
3. Set all required inputs in Terra's workflow input form or prepare a JSON mapping file URI inputs to `gs://` paths.
4. Check cloud billing, quota, and disk requirements. First test on a small read subset.

No cloud execution has been performed. The Terra graph variant-calling and graph-building stages remain to be implemented/validated; matching variant calls across graph/linear algorithms is a research analysis problem, not an automatic direct equivalence.

See official Terra WDL workflow guidance: https://support.terra.bio/hc/en-us/articles/360036379771-Overview-Running-workflows-in-Terra
