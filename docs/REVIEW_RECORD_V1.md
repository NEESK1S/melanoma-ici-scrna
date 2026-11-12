# Independent review record — Nov 11, 2026

Three separate AI reviewers examined the extension at the user's request. Their
reviews were independent checks of data, methods, and reproduction; they are not
human peer review or proof that every possible error has been excluded.

## Data and clinical linkage

- Checked actual GEO response metadata, duplicate Hugo Pt27 biopsies, Riaz UNK
  exclusions, Liu timing categories, and Gide treatment-prefixed patient IDs.
- Independently read the published Gide RData object: all 90 exported rows and
  11 clinical columns agree. All 55 overlapping RECIST records and 52 binary
  labels agree with PredictIO. Durable-SD positive/negative PFS values are
  consistent with the six-month benefit convention.
- Independently checked original Liu TPM versus cBio mirror: all 2,522,608
  abundances agree within relative tolerance 1e-6, zeros match, and clinical
  patient/sample IDs correspond exactly. Confirmed CCL5 and its listed aliases
  are absent. Original symbols avoid 257 mirror label changes and five duplicates.
- Scanned raw Sade-Feldman input: no malformed widths, empty numeric entries,
  NA, NaN or Inf in the expected 16,291-cell expression columns.

## Methods and numerical inference

- Checked outer patient LOOCV, inner repeated 3-fold tuning, training-only scaling,
  frozen numeric model serialization, and absence of external refitting.
- Prescoring fixes: froze external metadata as well as features; handled zero
  DeLong variance without falsely reporting p=0; checked the derived clinical
  export checksum; documented a consistent 17-gene proxy amendment.
- Eleven synthetic tests passed, including independent jackknife-based DeLong
  comparison, exhaustive small-sample paired-bootstrap checks, degenerate tests,
  patient aggregation, gene mapping, held-out-label isolation and portable prediction.

## Actual output checks after scoring

- All 23 public inputs and the derived clinical export match recorded checksums.
- Model, plan, universe, implementation and clinical/feature hashes agree.
- All 265 candidate-patient predictions reproduce from the frozen numeric rules.
- All 48 metric rows across eight predefined views match sklearn AUROC/AP.
- Independently regenerated primary-model and proxy bootstrap intervals in all
  four cohorts, using 2,000 paired stratified draws; AUROC/AP and delta intervals agree.
- All four DeLong tests match independent calculations; BH agrees with independent
  scipy/statsmodels implementations.
- Plan amendment 03:04:06 UTC → model freeze 03:06:43 → evaluation 03:07:41,
  Nov 12 UTC (Nov 11 US Eastern). No external performance preceded the freeze.

## Interpretation retained

No evidence of improvement is not equivalence. Unadjusted pointwise intervals
are not multiplicity-adjusted intervals. Scores are uncalibrated rankings;
extremely small Liu scores show why probability claims are inappropriate.
The nine candidates are known markers, not novel discoveries. Independent-study
data and a similarity screen do not prove participant disjointness. The separate
raw-FASTQ NGS exercise remains unperformed.

Human team review of the extension remains pending. No submission or remote push
was performed by this workflow.
