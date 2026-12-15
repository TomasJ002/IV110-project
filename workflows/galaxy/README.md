# Galaxy — unified Illumina and Nanopore template

`arabidopsis_workflow.gxwf.yml` contains both branches of read processing in one Galaxy Format2-style YAML scaffold, using `nanopore_` prefixes for Nanopore step IDs. The two branches share `nuclear_reference`, but read inputs are distinct. Illumina and Nanopore mapping/variant-analysis steps connect to their own upstream outputs.

**Not production-importable as supplied.** Placeholder `REPLACE_WITH_...` tool IDs and ports must be mapped to tools installed on the intended Galaxy server, and the structure must be validated with a Galaxy workflow parser and server import/test. The VCF comparison steps must not be interpreted as exact variant concordance unless coordinate and reference conventions are verified.
