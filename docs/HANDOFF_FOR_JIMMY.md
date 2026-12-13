# Handoff for Jimmy · Fourth draft

Ivy Huang · 13 December 2026

Jimmy, I started from [your third draft](final_report/Final_Report_Third_Draft.pdf) and [your notes for me](HANDOFF_FOR_IVY.md). The new files are the **[fourth draft PDF](final_report/Final_Report_Fourth_Draft.pdf)** and [editable Word copy](final_report/Final_Report_Fourth_Draft.docx). I kept your original files in place.

**The five genes stayed the same. The model classified 53 of 118 external patients correctly, down from 65.** To check this yourself, run `python3 scripts/20_check_panel.py` from the project root with Python 3.11 or later. It checks the model checksum, recalculates both sets of scores and compares them with the [changes by cohort](../results/tables/revision4/diagnostics/scaling_changes.tsv). It runs offline and leaves the files unchanged.

## 1. What changed since your draft

| Item | Third draft | Fourth draft |
|---|---|---|
| Liu cross-validation | Filtered to 5,000 genes and standardised Liu before splitting | Each training fold sets the variance filter, mean and SD, then ranks genes |
| Highest mean balanced accuracy in Liu | Gradient boosting, 25 genes | ANOVA F, 95 genes (0.604) |
| Selected procedure | Spearman, 5 genes | Same choice, with a mean balanced accuracy of 0.594 |
| External scaling | Each study supplied its own means and SDs | Each patient uses the means and SDs fitted on Liu |
| Single-cell detection | Applied the 10% threshold after rounding | Applied it to the original fractions, giving 37 eligible genes and 15 matching directions |
| Report | Statements followed the references | Code link, contributions and AI disclosure on page 5. Only references on page 6 |

We kept the split you proposed after the meeting. Liu provided 118 patients for model development. Hugo, Riaz and Gide supplied 118 for external evaluation. The single-cell study was exploratory throughout this comparison. We compared eight selectors and twenty panel sizes using the same class-balanced **L2 logistic regression** for prediction. L1 logistic regression was one of the selectors.

## 2. Why I repeated the evaluation

I saw your note about avoiding another look at the validation cohorts. The specific issue was how a new sample would be scaled. The earlier code used the expression distribution of each validation study, which we would not have for a patient arriving alone. The revised code uses the parameters learned in Liu. The only cross-study input to the initial gene list was which gene names the assays covered.

I also moved filtering and scaling inside the Liu training folds. That changed the internal comparisons. When I checked the final fit on all of Liu, the genes, weights and intercept matched your fit to numerical precision. The threshold stayed at 0.5. Changing only the external scaling moved 56 scores across that threshold. Of those, 34 went from correct to incorrect and 22 went the other way.

Please keep the prior-use paragraph on page 5. We had already looked at these cohorts in the 100-gene and five-gene analyses. This correction reuses those patients. We did not choose a new cutoff after seeing the results.

## 3. Numbers to use

| Analysis | Accuracy | Sensitivity | Specificity | Balanced accuracy | AUROC |
|---|---:|---:|---:|---:|---:|
| Liu, cross-validation in draft 3 | 0.605 | 0.527 | 0.657 | 0.592 | 0.633 |
| Liu, cross-validation in draft 4 | 0.605 | 0.538 | 0.650 | 0.594 | 0.637 |
| External, draft 3 | 0.551 | 0.512 | 0.573 | 0.542 | 0.568 |
| **External, draft 4** | **0.449** | **0.535** | **0.400** | **0.467** | **0.508** |
| External, predict non-response for everyone | 0.636 | 0 | 1 | 0.500 | 0.500 |

The fold means describe a selection procedure. Genes were selected again within each fold. The model fitted on all of Liu contains CDON, UNC80, RIMS2, ATPIF1 and MYRF. Only ATPIF1 had higher mean expression in responders.

### How to read Figure 2b

Circles show observed response rates. Diamonds show the fraction classified as responders. The lines show the gap between the two rates. Table 3 gives the performance metrics and their bootstrap intervals.

| Cohort | Observed responders | Predicted responders in draft 4 | Correct in draft 3 | Correct in draft 4 | Changed calls |
|---|---:|---:|---:|---:|---:|
| Hugo | 14/26 | 26/26 | 9 | 14 | 13 |
| Riaz | 10/51 | 42/51 | 31 | 17 | 22 |
| Gide | 19/41 | 0/41 | 25 | 22 | 21 |
| **Total** | **43/118** | **68/118** | **65** | **53** | **56** |

Riaz accounted for the largest drop. Of its 22 changed calls, 18 went from correct to incorrect and four went the other way.

Hugo and Gide both had about 54% accuracy despite opposite predictions. In Gide the highest score was 0.027, so the cutoff missed all 19 responders even though the AUROC was 0.696. In Riaz, 9 of the 42 predicted responders actually responded. That gives 33 false positives and one missed responder. The [patient plot](../results/figures/report/Patient_detail.png) shows the individual scores.

Three AUROCs answer different questions. **0.508** is the main pooled result in 118 external patients. **0.574** uses the same scores but restricts comparisons to pairs from the same external study. **0.578** is the exploratory nine-marker score in all 236 patients, including Liu.

## 4. Data and interpretation

- Page 1 describes the treatment and response labels. Table 1 on page 2 distinguishes patient-level bulk outcomes from lesion-level single-cell outcomes. Hugo had two baseline biopsies from one patient. We averaged the log expression and retained Pt27A as the sample key. In Riaz we followed the authors’ myBOR labels for the two deaths before assessment.
- The 19 baseline biopsies contained 5,928 cells. Detection by immune state used all 16,291 cells across 48 biopsies. The memory-like CD8 share remained 77% versus 38% (adjusted q = 0.025).
- Four genes had maximum detection below 2.5% in every immune state. UNC80 reached 16/659 (2.43%). Low detection in immune cells cannot establish which other cells produced the RNA.
- GLRA2 was detected in only nine cells, leaving 99 of the top 100 genes. ZNF571 reached 34/342 (9.94%). Rounding before applying the cutoff had placed it in the wrong group. Of the 99, 62 fell below 10% and 37 reached 10% in at least one state.

## 5. Where to check each claim

**What I reran.** I rebuilt the bulk matrices, reran all 160 comparisons in Liu and saved the fitted model before scoring Hugo, Riaz and Gide. The [external run record](../results/tables/revision4/external/provenance.json) ties those scores to the [model checksum](../results/tables/revision4/locked_model.sha256). I also recalculated immune-cell detection for the five genes and the top 100.

**What I reused.** I kept the original [cell assignments](../results/tables/cell_states.tsv) and checked the cell IDs against GEO. I rechecked the CD8 and nine-marker results using the saved tables. The [earlier state–abundance and cohort comparisons](bulk_validation_extensions/README.md) are separate exploratory analyses.

| Report section | Files |
|---|---|
| Data and Table 1 | [Cohort flow](../results/tables/revision4/diagnostics/cohort_flow.tsv), [sample counts](../results/tables/qc_per_sample.tsv), [input checks](../scripts/15_cohort_flow.py) |
| Methods and final fit | [Step 12](../scripts/12_bulk_discovery_feature_selection.py), [frozen model](../results/tables/revision4/locked_model.json), [five-gene expression for 236 patients](../results/tables/revision4/panel_expression.tsv) |
| Table 2 and Figure 2a | [160 comparisons](../results/tables/revision4/cv_summary.tsv), [8,000 fold records](../results/tables/revision4/cv_folds.tsv), [ranked genes](../results/tables/revision4/cv_ranked_lists.tsv) |
| Figure 2b and Table 3 | [Counts](../results/figures/report/Figure_2b_data.tsv), [118 predictions](../results/tables/revision4/external/validation_predictions.tsv), [intervals and baselines](../results/tables/revision4/external/validation.tsv) |
| Secondary checks | [Within-study pairs](../results/tables/revision4/diagnostics/secondary_auc.tsv), [gene contributions](../results/tables/revision4/diagnostics/score_breakdown.tsv) |
| Sections 4.3 and 4.4 | [Five genes](../results/tables/revision4/bulkdisc_genes_singlecell_summary.tsv), [top 100](../results/tables/revision4/bulkdisc_top100_singlecell_summary.tsv), [CD8 states](../results/tables/state_association_pre.tsv), [nine markers](../results/tables/aligned_metrics.tsv) |
| Prior versions | [Third-draft scores](../results/tables/bulkdisc_validation_predictions.tsv), [same-weight comparison](../tests/verify_third_draft.py) |

Use `results/tables/revision4/` for the fourth draft. The `bulkdisc_*` files directly under `results/tables/` belong to draft 3. The [full workflow](../README.md#reproduce-the-full-analysis) explains how to fetch and verify the public inputs and rebuild the matrices. Raw downloads and full clinical caches stay local. The archived Liu cross-validation files contain fold metrics and ranked genes. Individual held-out Liu scores were not saved.

## 6. Before submission

1. Please read pages 4–5 and check that the language about fixed scaling and prior evaluations matches your understanding.
2. Let's both confirm the contributions and AI disclosure on page 5. I included Codex alongside Claude.
3. Use [Final_Report_Fourth_Draft.pdf](final_report/Final_Report_Fourth_Draft.pdf) for the final read. If you edit Word, check the exported page breaks. The [rubric](https://docs.google.com/document/d/1qBk1iaxvEVy962JPhqvK0eJQO6WrRAMRhk1akVRIqEI/edit) excludes references from the five-page limit. The Canvas deadline is Monday, December 14 at 9 a.m. Eastern.

Thanks for keeping both earlier runs. They made it possible to trace the change in predictions.
