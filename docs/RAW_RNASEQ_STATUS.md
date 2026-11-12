# Gide raw RNA-seq processing status

Status recorded November 11, 2026 (US Eastern). This is a progress record, not a report
of completed Salmon results.

## Completed expression analysis

The four-cohort results in `EXTERNAL_RESULTS_V1.md` use deposited expression data.
For Gide, transcript-level Kallisto TPM was mapped to genes using GENCODE v40.
This supports the current external evaluation but does not complete the raw-read
processing described in the proposal.

## Raw-read work in progress

The ENA manifest contains 73 pretreatment paired-end libraries (146 author-submitted
FASTQ files; 682,380,928,825 compressed bytes). Seventy-two have linked clinical records
and belong to the frozen evaluation population. The remaining pretreatment sample
will undergo technical QC but will not receive an invented response label.

The course cluster is connected. Separate pinned environments for Salmon 1.10.3,
FastQC 0.12.1, fastp 0.23.4, MultiQC 1.25.1 and tximport 1.34.0 have passed version/import
checks. Two outcome-blind pilot libraries are downloading with size/MD5 verification;
GENCODE reference acquisition is in progress, and index construction is queued behind
successful reference verification. No raw-read-derived AUC is available yet.

Next steps are full paired-read integrity checks, FastQC review, a documented
preprocessing decision, pilot quantification and resource checks, then the full batch.
The prepared workflow and frozen snapshots are kept in an isolated run directory.
They will be added with execution evidence once the pilot has passed.

## How the update will be evaluated

The new TPM matrix will be scored using the same frozen model, candidate definitions,
17,219-gene universe and clinical endpoints. Missing model-universe genes stop scoring;
parameters will not be changed to improve Gide AUC. Existing Hugo, Riaz and Liu predictions
will remain unchanged. Gide statistics and the four-cohort multiple-testing adjustment
will be recomputed and reported as a separate processing version.

Because Gide outcomes have already been evaluated, the Salmon rerun is a processing
sensitivity analysis on the same cohort, not a new independent validation cohort.
The processed-data checkpoint will remain available for comparison.

## Midterm discussion

The completed analysis tests whether the single-cell-derived signal transfers to bulk
cohorts. The raw-read workflow remains a pending proposal deliverable. At the check-in,
confirm whether the completed processed-data validation is sufficient for the midterm
and agree on the timeline for adding the raw-processing comparison. Do not describe
the raw workflow as finished or present pilot-only performance as full-cohort validation.
