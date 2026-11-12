# Gide reference audit — before external scoring

The deposited Kallisto files contain 246,624 distinct versioned ENST targets.
The accompanying index-building repository names GENCODE v38 as a default, but
the observed target identifiers require a different release.

| Annotation checked | Exact versioned targets matched in the first file |
|---|---:|
| GENCODE v38 | 231,952 / 246,624 (94.05%) |
| GENCODE v39 | 244,228 / 246,624 (99.03%) |
| GENCODE v40 | 246,624 / 246,624 (100%) |

GENCODE v40 also contains exactly 246,624 transcript entries. The preparation
script requires the same complete, unique target set in every run before summing
transcript TPM by gene. No ID-version stripping, missing-transcript zero filling
or performance-based choice of reference was used. Exact identifier compatibility
supports the mapping; it does not independently establish the precise original
index sequence/checksum or rerun the alignments.

This is a correction of an input-reference assumption, made before model fitting
and any external performance evaluation. The locked candidate genes, cohort
roles, response mappings, models, CV and primary comparisons remain unchanged.

Reference: https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_40/gencode.v40.annotation.gtf.gz
Downloaded file checksum is in `config/source_manifest_v1.json` and the data
preparation audit. The earlier annotation downloads are retained locally as
provenance of the failed compatibility checks.
