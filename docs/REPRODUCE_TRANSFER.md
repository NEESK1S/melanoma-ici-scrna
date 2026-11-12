# Reproduce the single-cell-to-bulk experiment

This workflow continues the committed cell annotations; it does not rerun Harmony
or replace the team's original discovery figures. The extension is CPU-sized;
access to a GPU is not needed for 19 training patients and a few linear models.

## Reproduce from included frozen features

The checkpoint includes the small public-derived feature, patient, eligibility and
gene-universe files under `data/processed/transfer/`. After installing the environment,
run `python scripts/07_score_evaluate.py` to reproduce the external evaluation without
re-downloading expression matrices. This regenerates result tables and timestamps;
it does not refit the model. Use the source-reconstruction steps below to audit the
upstream expression transformations.

## Environment and public inputs

Use Python 3.13 with `envs/transfer_requirements.txt`. Base R is used only to read
the published Gide `.RData` clinical object; it needs no additional R packages.
Keep enough disk space for the downloaded archives and recovered expression.

```bash
python -m pip install -r envs/transfer_requirements.txt
python scripts/00e_fetch_transfer_sources.py
python scripts/00b_recover_expression.py
python scripts/00d_verify_recovered_scores.py
python scripts/06a_audit_external_inputs.py
python scripts/06b_prepare_transfer.py
python scripts/06c_overlap_audit.py
python -m unittest discover -s tests -p 'test_transfer*.py'
```

The source manifest records public URLs and checksums. Source changes cause an
error rather than an unrecorded update. PredictIO clinical records and ENA rows
are checked by normalized content so harmless JSON formatting or row order does
not change the validation hash. Public NCBI annotation snapshots can change;
retain the original downloaded files for exact reproduction.

`06b` saves one row per patient and the frozen common-gene universe under
`data/processed/transfer/`. Inspect `transfer_cohort_flow.tsv` and the four biopsy
eligibility tables before continuing. No performance score is used in preparation.

## Model fitting and evaluation

```bash
# Only when creating a NEW fit from discovery data and no frozen model exists:
python scripts/04_signature.py

# Use the existing frozen model for evaluation/reproduction:
python scripts/07_score_evaluate.py
python scripts/08_transfer_report.py
```

The existing `models/immune_state_v1.json` is the fitted artifact. The fitting
script refuses to overwrite it or retrain after external results exist. For an
independent training reproduction, use a separate clean copy of the repository
and omit the existing frozen model, lock and generated external result files in
that copy. Keep the original analysis version intact. Do not use external results
to choose another C, gene list, score orientation or model and then describe the
same cohorts as untouched validation data.

## Reading the outputs

| File | Meaning |
|---|---|
| `results/tables/transfer_cohort_flow.tsv` | Actual primary patient counts and outcomes |
| `results/tables/discovery_oof_v1.tsv` | One held-out prediction per discovery patient |
| `results/tables/nested_cv_folds_v1.tsv` | C selected inside each outer training fold |
| `results/tables/coefficient_stability_v1.tsv` | Frequency with which each feature survived L1 |
| `models/immune_state_v1.json` | Fixed features, scaler, coefficients and provenance hashes |
| `results/tables/external_predictions_v1.tsv` | Individual scores and original clinical fields |
| `results/tables/external_metrics_v1.tsv` | All primary and predefined sensitivity analyses |
| `results/tables/external_primary_comparisons_v1.tsv` | Four paired tests with BH adjustment |
| `results/tables/external_evaluation_audit_v1.json` | Input/model hashes and evaluation timestamp |
| `docs/EXTERNAL_RESULTS_V1.md` | Results, uncertainty, figures and interpretation limits |

The frozen model contains plain numeric coefficients rather than a pickle, so
its prediction rule is auditable and does not require executing a serialized
Python object. `portable_predict` reproduces the sklearn predictions in tests.

## Original NGS deliverable

The Gide analysis uses the publicly deposited Kallisto transcript quantifications
and maps them to genes. It does not claim to have run FastQC, Salmon or tximport
on the raw FASTQ files. The raw-processing deliverable is now in progress in a separate run directory; see
[RAW_RNASEQ_STATUS.md](RAW_RNASEQ_STATUS.md). Current external results retain the
deposited-quantification provenance until the new run has completed and passed review.
