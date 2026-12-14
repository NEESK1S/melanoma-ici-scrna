# Cross-Cohort Evaluation of a Five-Gene Expression Model for Predicting Response to Anti-PD-1 Therapy in Melanoma

**02-718 Computational Medicine, Fall 2026 · Group 8**
Po-Kuan (Jimmy) Lee (jimmylee) · Ziyi (Ivy) Huang (ziyihuan)

**[Final report (PDF)](docs/final_report/Group8_Final_Report.pdf) · [Word](docs/final_report/Group8_Final_Report.docx) · [Model](results/tables/revision4) · [Diagnostics](results/tables/revision4/diagnostics) · [Where to check each claim](docs/HANDOFF_FOR_JIMMY.md#5-where-to-check-each-claim)**

## Start here

This repository holds the code, result tables and figures behind the final report submitted on December 14, 2026.

| To do this | Go here |
|---|---|
| Read the report | [`docs/final_report/Group8_Final_Report.pdf`](docs/final_report/Group8_Final_Report.pdf) |
| See the main method (Section 3 of the report) | [`scripts/12_bulk_discovery_feature_selection.py`](scripts/12_bulk_discovery_feature_selection.py) |
| See the fitted five-gene model | [`results/tables/revision4/locked_model.json`](results/tables/revision4/locked_model.json) |
| Check Table 2 (cross-validation in Liu) | [`results/tables/revision4/cv_summary.tsv`](results/tables/revision4/cv_summary.tsv) |
| Check Table 3 (external results) | [`results/tables/revision4/external/validation.tsv`](results/tables/revision4/external/validation.tsv) |
| Check every external score in under a minute, with no downloads | `python3 scripts/20_check_panel.py` ([details](#check-the-reported-results-without-downloading-data)) |
| Rerun everything from the public data | [Reproduce the full analysis](#reproduce-the-full-analysis) |

### Repository layout

| Folder | Contents |
|---|---|
| [`scripts/`](scripts) | Analysis steps, numbered in the order they were written. **Steps 6, 12, 13 and 15–20 produce the main results of the final report.** Steps 1–3 and 11 supply the exploratory CD8 T-cell results in Section 4.4. The remaining steps belong to the earlier single-cell discovery design and are kept for the record. |
| [`results/tables/revision4/`](results/tables/revision4) | Final results: cross-validation, locked model, external predictions and diagnostics. Other files in `results/tables/` come from earlier analyses. |
| [`results/figures/report/`](results/figures/report) | Figures 1 and 2 of the report and the per-patient plot. |
| [`tests/`](tests) | Scripts that recompute the reported numbers from the saved tables. |
| [`docs/final_report/`](docs/final_report) | The submitted report and its earlier drafts. |
| [`docs/`](docs) | Working notes between the two authors, earlier write-ups and the [AI tool log](docs/ai_tools.md). |
| [`envs/`](envs) | Package versions. `revision4-requirements.txt` is the one used for the final results. |
| `config/`, `Snakefile` | Settings and workflow for the earlier single-cell pipeline only. |
| `data/` | Empty in Git. Public inputs are downloaded here by `scripts/prepare_revision4.py`. |

## Can a five-gene model identify responders at another center?

We trained on 118 pretreatment bulk RNA-seq profiles from Liu. We then applied the same gene-wise means,
standard deviations, weights and decision threshold to 118 patients across Hugo, Riaz and Gide.
The model identified **23 of 43 responders and 30 of 75 non-responders**. Its pooled AUROC was 0.508
(95% CI 0.464–0.549). These observations do not support clinical use.

![Study design](results/figures/report/Figure_1.png)

After the December 11 meeting, we moved discovery to Liu and used single cells for exploratory interpretation.
On December 13 we moved variance filtering and scaling inside the Liu training folds and fixed the final
scaling parameters before external scoring. The original analysis used each external cohort's own expression
distribution. No external outcomes were used to choose the panel in this correction. Prior analyses had
already examined the evaluation cohorts, so this is a reanalysis of the same patients.

## Model selection in Liu

The four assays covered 16,517 shared gene identifiers. Each training fold supplied the 5,000 most variable
genes, scaling and a new ranking. We tried eight selectors and panel sizes from 5 to 100 in steps of 5.
All 160 combinations used class-balanced L2 logistic regression (C = 1, threshold 0.5).
The table shows the size with the highest mean balanced accuracy (BA) per method over ten repeats of
stratified five-fold cross-validation. Jaccard measures gene-list overlap across folds within a repeat.

| Family | Selector | Genes | Accuracy | Sensitivity | Specificity | BA | AUROC | Jaccard |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Filter | ANOVA F (t-test) | 95 | 0.623 | 0.509 | 0.699 | 0.604 | 0.625 | 0.194 |
| Embedded | random forest | 80 | 0.619 | 0.512 | 0.690 | 0.601 | 0.607 | 0.078 |
| Wrapper | recursive feature elimination | 95 | 0.615 | 0.497 | 0.695 | 0.596 | 0.619 | 0.132 |
| **Filter** | **Spearman correlation** | **5** | **0.605** | **0.538** | **0.650** | **0.594** | **0.637** | **0.199** |
| Embedded | elastic net | 30 | 0.605 | 0.528 | 0.658 | 0.593 | 0.604 | 0.160 |
| Embedded | gradient boosted trees | 20 | 0.600 | 0.517 | 0.656 | 0.587 | 0.610 | 0.020 |
| Embedded | L1 logistic regression | 70 | 0.601 | 0.456 | 0.700 | 0.578 | 0.583 | 0.137 |
| Filter | mutual information | 35 | 0.561 | 0.498 | 0.604 | 0.551 | 0.568 | 0.041 |

The highest mean BA was 0.604 (ANOVA F, 95 genes). Ten combinations from five selectors were within
one fold-based standard error of it. The rule chose the smallest eligible list, with AUROC as the
tie-breaker. Spearman was the only five-gene option. Folds overlap, so this rule is a heuristic and
the scores describe the selection process. The final fit on all of Liu selected CDON, UNC80, RIMS2,
ATPIF1 and MYRF. Only ATPIF1 had higher mean expression in responders.

## External results

| Cohort (R/NR) | Accuracy | Sensitivity | Specificity | AUROC |
|---|---:|---:|---:|---:|
| Hugo (14/12) | 0.538 (0.538–0.538) | 1.000 (1.000–1.000) | 0.000 (0.000–0.000) | 0.381 (0.167–0.619) |
| Riaz (10/41) | 0.333 (0.235–0.432) | 0.900 (0.700–1.000) | 0.195 (0.073–0.317) | 0.529 (0.322–0.717) |
| Gide (19/22) | 0.537 (0.537–0.537) | 0.000 (0.000–0.000) | 1.000 (1.000–1.000) | 0.696 (0.526–0.856) |
| **Pooled (43/75)** | **0.449 (0.407–0.500)** | **0.535 (0.488–0.558)** | **0.400 (0.333–0.467)** | **0.508 (0.464–0.549)** |

The Liu majority-class rule predicts NR for everyone. In the three external cohorts its accuracy was
0.636 and its sensitivity was zero. Its BA was 0.500, compared with 0.467 (95% CI 0.426–0.507) for
the model. Pooled AUROC includes cross-cohort pairs. Intervals use 2,000 percentile bootstrap samples
within cohort and response class, conditional on the fixed predictions. At fixed class counts the threshold-based metrics in Hugo and Gide
cannot vary across resamples. Expression units, clinical mix and prior treatment differ by study.

![Cross-validation in Liu and observed versus predicted response rates](results/figures/report/Figure_2.png)

In Figure 2b the [observed and predicted counts](results/figures/report/Figure_2b_data.tsv) are
14 and 26 of 26 in Hugo, 10 and 42 of 51 in Riaz, and 19 and 0 of 41 in Gide.
The model called all Hugo patients responders and all Gide patients non-responders despite similar
accuracy in those two studies. In Riaz it identified 9 of the 10 responders and made 33 false positive calls.

### Reading the external scores

![Scores and labels for each patient, ordered by score within cohort](results/figures/report/Patient_detail.png)

The [score plot by observed outcome](results/figures/diagnostics/external_scores.pdf) gives a second view of the same patients.

The threshold was fixed at 0.5 before scoring. Gide’s maximum was 0.027, while Hugo’s minimum was 0.672.
In a post hoc comparison restricted to the same study, responders scored higher in 572 of 996 pairs
(AUROC 0.574, 95% CI 0.458–0.687). The primary pooled estimate uses all 3,225 pairs, including 2,229
cross-study pairs. Both estimates use the same predictions. The [gene contributions](results/tables/revision4/diagnostics/score_breakdown.tsv)
explain the numerical shift in logits. They cannot identify its biological or technical cause.

## Exploratory findings

- Four of five genes had peak detection below 2.5% in all 11 immune states. ATPIF1 was detected in
  49.1% of exhausted CD8 cells. The sampled cells cannot establish the source of whole-tumor expression.
- Of 100 ranked genes, 99 passed the single-cell filter. Of those, 62 had peak detection below 10%.
  Of the other 37, 15 showed the same direction of association as in Liu.
- The median memory-like share of classified CD8 cells was 77% in responding lesions and 38% in
  non-responding lesions (BH q = 0.025). The nine-marker score gave AUROC 0.578 (95% CI 0.495–0.660)
  using within-cohort pairs across all four studies, including Liu. This is separate from the five-gene model.

## Data sources

| Cohort | Role | Assay, therapy | Analyzed (R / NR) | Source |
|---|---|---|---|---|
| Liu 2019 | **Discovery** | Bulk RNA-seq, anti-PD-1 | 118 (47 / 71) | [Liu supplements](https://doi.org/10.1038/s41591-019-0654-5) MOESM3 and MOESM4 |
| Hugo 2016 | Validation | Bulk RNA-seq, anti-PD-1 | 26 (14 / 12) | [GEO GSE78220](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE78220) |
| Riaz 2017 | Validation | Bulk RNA-seq, nivolumab | 51 (10 / 41) | [GEO GSE91061](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE91061), [authors' repo](https://github.com/riazn/bms038_analysis) |
| Gide 2019 | Validation | Bulk RNA-seq, anti-PD-1 monotherapy | 41 (19 / 22) | [PRJEB23709](https://www.ebi.ac.uk/ena/browser/view/PRJEB23709) (authors' processed counts + Table S1) |
| Sade-Feldman 2018 | Exploratory | scRNA-seq of 16,291 CD45+ cells, anti-PD-1 / CTLA-4 | 19 baseline biopsies (9 / 10) | [GEO GSE120575](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120575) |

We grouped reported patient outcomes as CR/PR versus SD/PD. [Hugo et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4808437/) used irRECIST.
In Riaz, the authors’ [myBOR field](https://github.com/riazn/bms038_analysis/blob/137111c38a32f8626ee6a436e14ac667bd31b1e7/data/bms038_clinical_data.csv) groups CR and PR.
Two included patients died before assessment. They have BOR = NE and myBOR = PD, so they count as NR.
Pretreatment refers to the start of anti-PD-1 therapy in the bulk cohorts. Replicate Hugo biopsies were averaged. The exploratory study
defines response for the sampled lesion. Regimen counts refer to the therapy linked to each baseline biopsy. We used 19 baseline biopsies
(5,928 cells) for response comparisons and 48 biopsies across time points for detection by state.

## Check the reported results without downloading data

[Results by section](docs/HANDOFF_FOR_JIMMY.md#5-where-to-check-each-claim) · [Report archive](docs/final_report/README.md) · [Third-draft handoff](docs/HANDOFF_FOR_IVY.md)

The [five-gene table](results/tables/revision4/panel_expression.tsv) contains the Step 6 log2(expression + 1) values
for all 236 patients, before gene scaling. Use cohort and sample together as the key. The Hugo alias Pt27A
represents the average of two baseline biopsies. R and NR denote response and non-response.
The [locked model](results/tables/revision4/locked_model.json) contains Liu means, standard deviations, weights,
intercept and threshold. The [external scores](results/tables/revision4/external/validation_predictions.tsv) use
1 for response and 0 for non-response.

Run the following from the repository root with Python 3.11 or newer. Only the standard library is needed.

```bash
python3 scripts/20_check_panel.py
```

The check reconstructs both sets of 118 external scores and verifies the [changes by cohort](results/tables/revision4/diagnostics/scaling_changes.tsv).
Of the 56 changed calls, 34 went from correct to incorrect and 22 went from incorrect to correct.
To regenerate that table, run `python3 scripts/20_check_panel.py --write-comparison`.
To redraw Figures 1 and 2 and the patient plot from the archived results, install the requirements below
and run `python scripts/19_report_figures.py --out data/processed/figure_check`.
All [current figures](results/figures/report/) were generated from saved results.
The complete public matrices are only needed for the checks and training workflow below.

## Reproduce the full analysis

Use a clean checkout with Python 3.13.5 and curl. Run the commands from the repository root.
The first preparation command downloads missing public inputs and verifies size and SHA-256
against the [bulk manifest](scripts/bulk_validation_extensions/sources.json) and the GEO digest in
[prepare_revision4.py](scripts/prepare_revision4.py). The second is an offline check.
Step 6 uses the January 2017 HGNC snapshot supplied by that manifest. Additional local annotation
files can change the mapping, so use a clean input directory. Raw files and full processing caches stay outside Git. The five-gene table is the model input extract.

```bash
python3 -m venv ../melanoma-r4-venv
source ../melanoma-r4-venv/bin/activate
python -m pip install -r envs/revision4-requirements.txt
python scripts/prepare_revision4.py
python scripts/prepare_revision4.py --check
python scripts/06_bulk_harmonize.py
```

To rebuild the compact panel table after Step 6, run `python scripts/20_check_panel.py --from-bulk data/processed/bulk`.

To check the archived results without selecting a new model, run these tests. The third-draft
check refits just the archived five-gene model in Liu to isolate the effect of scaling. The
revision check verifies the saved fold records, the winning rankings, model checksum, all 118
external scores, baselines and intervals. Individual held-out Liu probabilities were not saved.
The other checks reproduce the marker analysis and compare the cell-level results with GEO.

```bash
python tests/test_train_only_check.py --repo .
python tests/verify_third_draft.py
python tests/verify_revision4.py
python tests/verify_state_results.py
python tests/verify_raw_detection.py
```

For a full replay of the **revised steps**, use a fresh output directory. The first Step 12 command
selects and saves the model. The second reads it and scores the three previously examined cohorts.
The saved checksum includes a time stamp, so a fresh run has its own checksum. Keep each run's
JSON, checksum and predictions together. Use the script files with LF line endings.

```bash
out="$PWD/data/processed/replay"
python scripts/12_bulk_discovery_feature_selection.py --out "$out" --jobs 4
python scripts/12_bulk_discovery_feature_selection.py --out "$out" --evaluate-external
python tests/verify_revision4.py --results "$out"
python scripts/13_singlecell_exploratory.py "$out/frozen_model.tsv" bulkdisc_genes --output-dir "$out"
python scripts/13_singlecell_exploratory.py "$out/top100_chosen_filter.tsv" bulkdisc_top100 --output-dir "$out"
python scripts/19_report_figures.py --tables "$out" --out "$out/figures"
```

The role labels in `config/config.yaml` belong to the earlier single-cell discovery design.
Step 12 explicitly uses Liu for discovery and Hugo, Riaz and Gide for evaluation.
Step 13 uses the original [cell assignments](results/tables/cell_states.tsv) from Steps 1 and 2.
We retained the original clustering and verified the assignments against the GEO cell IDs.
Step 3 and Step 11 provide the exploratory CD8 findings. See [results by section](docs/HANDOFF_FOR_JIMMY.md#5-where-to-check-each-claim).
The existing [conda environment](envs/environment.yml) supports the earlier single-cell pipeline.

## Reproduce the cohort diagnostics

Use the environment and input preparation above. Steps 15 and 17 require the Step 6 matrices.
Steps 16 and 18 run directly on the archived predictions. No new model or threshold is selected.
Run the commands from the repository root.

```bash
mkdir -p results/tables/revision4/diagnostics
python scripts/15_cohort_flow.py > results/tables/revision4/diagnostics/cohort_flow.tsv
python scripts/16_pairwise_auc.py --predictions results/tables/revision4/external/validation_predictions.tsv --validation results/tables/revision4/external/validation.tsv --out results/tables/revision4/diagnostics/secondary_auc.tsv
python scripts/17_score_breakdown.py
python scripts/18_external_scores.py
```

Step 15 verifies the nine source checksums, sample eligibility, patient labels and expression values.
It resolves the Pt27A sample alias for the averaged Hugo patient and keeps reused patient IDs separate by study.
Two repeated numeric labels in Gide fall outside the 16,517 shared genes. Step 16 checks the original metrics
and bootstraps patients within cohort and class, using the archived seed and 2,000 draws.
Step 17 reconstructs all 118 external scores from the locked model. Step 18 creates the supporting score plot. Step 19 draws the figures used in the final report.

## Version history

- The 100-gene run used five selectors and five sizes. Its external accuracy was 0.483.
  See `scripts/12_v1_bulk_discovery_five_methods.py` and `results/tables/v1_bulkdisc_*`.
- The third draft used cohort-specific scaling and reached 0.551. Its original Step 12
  is preserved verbatim as `scripts/12_v2_cohort_scaling.py`. The new Step 12 imports its
  scoring and classifier functions. Running the old script directly would write historical paths.
  The original tables are `results/tables/bulkdisc_*`.
- The [final report](docs/final_report/Group8_Final_Report.pdf) (fourth draft) uses [corrected results](results/tables/revision4)
  and [new figures](results/figures/report). Fixed Liu scaling changed 56 of 118 calls and yielded accuracy 0.449.
  Supporting checks include the [sample flow](results/tables/revision4/diagnostics/cohort_flow.tsv),
  [within-study comparison](results/tables/revision4/diagnostics/secondary_auc.tsv)
  and [coefficient breakdown](results/tables/revision4/diagnostics/score_breakdown.tsv).
  The older layout script and Step 14 draw earlier layouts. The [report archive](docs/final_report/README.md) lists the final wording edits.

## Earlier analyses (kept for the record)

The original design used the single-cell cohort for discovery. These results are not in the
current report but remain reproducible.

| Analysis | Patients | Result |
|---|---|---|
| 5-gene L1-logistic signature from single-cell pseudobulk, nested leave-one-patient-out CV (step 4) | 19 | AUROC 0.80 [0.56–0.98], permutation p = 0.079 |
| That signature on Hugo / Riaz / Gide / Liu (step 7) | 236 | 0.58 / 0.53 / 0.44 / 0.51; combined 0.50 [0.42–0.59]; Ayers-gene score 0.58 |
| Pre-registered LTB + CCR7 on Riaz (step 8) | 51 | 0.64 [0.42–0.83], criterion not met |
| Leave-one-cohort-out bulk models (step 9) | 236 | L1 0.52 [0.49–0.54], L2 0.58 [0.50–0.66] |
| State score vs T-cell abundance; within- vs cross-cohort (Ivy) | 236 | LTB/CCR7 score tracks CD3D/CD3E (ρ = 0.66–0.93), no added value |

Write-ups: [`docs/STEP4_RESULTS.md`](docs/STEP4_RESULTS.md), [`docs/STEP7_RESULTS.md`](docs/STEP7_RESULTS.md),
[`docs/bulk_validation_extensions/`](docs/bulk_validation_extensions/README.md),
[`docs/PROJECT_SUMMARY.md`](docs/PROJECT_SUMMARY.md) (presentation of Dec 1). Figures: `results/figures/presentation/`.

## AI tool use

Claude (Anthropic) assisted with the original work. Codex (OpenAI) assisted with the December 13
checks, code changes, analysis runs, tables, figures and report edits. Claude also assisted with the final
review and wording edits on December 13. The authors are responsible for the submitted work. See the [tool log](docs/ai_tools.md).
