# Analysis plan v1.1 — amended before fitting and external scoring

This is an exploratory course-project implementation, not a preregistered clinical
validation. Existing single-cell discovery results were already inspected. The
machine-readable rules are in `config/analysis_v1.json`; their hash and the gene
universe will be included in the frozen model manifest before any external AUC.

**Prescoring data-availability amendment.** CCL5 is absent from both the Liu
original supplementary TPM matrix and the cBioPortal mirror. The comparator and
secondary model therefore use the **same 17 available Ayers genes in all five
cohorts**, with negative CD276 and 16 positive genes. There is no zero imputation.
This is explicitly a modified proxy, not the complete 18-gene score or published
weighted assay. The initial plan/lock are preserved in `config/archive/`; the
new lock records the reason and timestamp before any model fitting or external
score. Primary nine-gene candidates and all four external cohort roles are unchanged.

Liu expression now comes from original Supplementary Data 2. Its 121 profiles
match the cBio mirror (Patient/Sample ID prefix, identical zero pattern, all
abundances agreeing within relative tolerance 1e-6); original gene names avoid
mirror renaming/duplicate-symbol artifacts. cBio supplies clinical metadata.

## Question and implementation

Can a compact, immune-state-informed expression signature developed in the
Sade-Feldman pretreatment patients transfer to four independent-study bulk cohorts
and improve discrimination over an inflammation-score proxy?

The first implementation uses the **nine candidate genes already present in the
team's memory-like/exhaustion annotation config**. They were not selected from
external response associations. This limits the predictor count with n=19 and
tests transfer of the existing biological hypothesis; it does not discover new
genes. L1 regression may retain fewer than the proposal's planned 5–20 genes;
we will report that outcome rather than force a desired signature size.

Primary model: nine-gene L1 logistic regression. Secondary, explicitly exploratory
model: an Ayers signed-rank proxy plus memory and exhaustion mean-rank scores,
with the same training protocol. Both models and all fixed baselines are reported;
external performance will not be used to select a winner for further retuning.

## Scale and model validation

- Reconstruct linear TPM from the deposited single-cell log2(TPM+1), then average
  within pretreatment patient. The archived mean-log matrix remains preserved as
  a recovery check; it is not silently reused as equivalent to mean linear TPM.
- Map symbols using the downloaded NCBI gene-info snapshot. Map Gide transcripts
  through GENCODE v40. The pipeline README default v38 did not match the actual
  quantification targets; the v40 versioned transcript set matches exactly. This
  input correction was made before model fitting or external scoring (see
  `REFERENCE_AUDIT_V1.md`) and does not change candidate genes or modeling rules.
- Fix a shared assayed-gene universe by identifier availability alone. Rank each
  patient independently within that universe, with average ranks for ties.
- All candidate selection by regularization, scaling and C tuning stay inside
  the training folds. Outer leave-one-patient-out predictions are aggregated for
  a discovery estimate; the final fit uses all 19 discovery patients only.
- Report fold-specific C and coefficient stability. No clinical calibration claim,
  and no naive bootstrap CI presented as full training uncertainty for overlapping
  leave-one-out fits.

## External inclusion and endpoints

All four cohorts remain validation cohorts. Hugo's duplicate Pt27 biopsies are
averaged at the normalized-expression level before ranking. Riaz's unknown
outcomes are excluded, not assigned nonresponse. Liu primary analysis uses
Pre-PD1 biopsies and excludes Mixed Response. A predefined broader-timing Liu
analysis is reported separately. Gide primary analysis retains the original
clinical-benefit grouping (including durable SD); RECIST grouping and treatment
strata are predefined secondary views of the same predictions. No pooled AUC
across incompatible cohort endpoints is reported.

Gide clinical information is taken from the published PASS-ON data object and
cross-checked against the 55 overlapping PredictIO records. All overlapping RECIST
categories and available binary benefit labels agree. One ENA pretreatment sample,
`ipiPD1_38_PRE`, is absent from this clinical object and will be logged as excluded.

## Baselines and uncertainty

Fixed baselines: TCF7 rank, CD8A rank, mean memory rank minus mean exhaustion rank,
and an **Ayers17 available-gene proxy** (16 positive genes and negative CD276, equal
magnitude signed-rank weights; CCL5 unavailable). The proxy is not the full 18-gene
profile or published regression-weighted assay and
must be named accordingly. The earlier unsigned mean-z score is only retained in
the archived discovery/recovery checks.

For each external cohort report n, responders/nonresponders, AUROC, average
precision (AP, not trapezoidal PR area), and patient-stratified bootstrap intervals.
Compare primary-model AUROC with the fixed Ayers proxy using a paired DeLong test
and BH adjustment over the four cohort comparisons. Bootstrap model-minus-baseline
differences use the same resampled patients for both scores. These intervals
condition on the frozen model and do not capture all discovery-training uncertainty.
For a nonzero AUC difference with zero empirical DeLong variance, the test is
undefined rather than p=0. Undefined comparisons retain their place in the
four-test BH family using internal p=1, with their reported p and q left undefined.

All positive, null and negative results will be retained. Cohort overlap cannot
be ruled out from generic local patient IDs; document provenance and an expression
similarity screen, and do not equate that screen with genetic identity verification.

## Scope and sources

Using deposited Kallisto outputs enables the Gide expression-validation analysis.
It is **not** completion of the separate planned FASTQ → Salmon NGS exercise.

- Sade-Feldman et al. (2018): https://pmc.ncbi.nlm.nih.gov/articles/PMC6641984/
- Gide et al. (2019): https://doi.org/10.1016/j.ccell.2019.01.003
- PASS-ON data provenance: https://github.com/dukekuang/PASS-ON-codes
- PredictIO Gide record: https://predictio.ca/dataset/20
- Liu et al. (2019): https://pmc.ncbi.nlm.nih.gov/articles/PMC6898788/
- Ayers et al. (2017): https://www.jci.org/articles/view/91190
- Nested CV: https://scikit-learn.org/stable/auto_examples/model_selection/plot_nested_cross_validation_iris.html

AI-assisted implementation used the scikit-learn and statistical-analysis skills.
Software-workflow reference: Kassis T, Agarwal V, He Y, Patel D, Brueckner AM (2026).
Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents.
https://doi.org/10.48550/arXiv.2609.00065. Human team review remains required before
claiming the work as reviewed or submitting the final report.
