# Handoff for Ivy: the redo after the Dec 11 meeting

Updated 2026-12-12. This replaces the November handoff (the old version is in the git history).
The report is due **Dec 14** on Canvas, 5 pages maximum.

## 1. What changed, in short

| | Before Dec 11 | Now |
|---|---|---|
| Discovery data | Single-cell (Sade-Feldman, 19 patients) | **Liu bulk cohort (118 patients)** |
| Validation data | Hugo, Riaz, Gide, Liu | **Hugo, Riaz, Gide** (118 patients) |
| Single-cell data | Discovery | **Exploratory only** |
| Feature selection | L1 logistic regression only | **8 methods compared side by side** |
| Number of genes | 5 (fixed panel rule) | **20 sizes tried (5 to 100)**; the data chose 5 |
| Metrics | AUROC | **Accuracy, sensitivity, specificity** (plus AUROC) |
| Main model | 5-gene LASSO signature from single cells | **5-gene Spearman-filter signature from Liu** |

Why: Dr. Wu asked for (a) Liu as discovery and the other bulk cohorts as validation, with single-cell
as an exploratory path; (b) several feature-selection methods, not only L1; (c) different numbers of
genes; (d) comparison by accuracy, sensitivity and specificity, run in parallel.
The methods were then aligned with Lectures 9–14 and Homework 3.

## 2. What to read, in this order

1. `docs/final_report/Final_Report_Third_Draft.pdf` — the current report.
2. `README.md` — the same story with tables.
3. `scripts/12_bulk_discovery_feature_selection.py` — the main analysis. The docstring at the top
   explains the design and where each method comes from in the course.
4. `scripts/13_singlecell_exploratory.py` — the single-cell check of the signature genes.
5. `results/tables/bulkdisc_*` — the numbers (section 4 below maps report numbers to files).

## 3. The story in six sentences

1. In Liu, eight feature-selection methods (three filters, one wrapper, four embedded) at twenty
   gene-list sizes all performed modestly: cross-validated accuracy 0.52 to 0.62.
2. The pre-set rule (best balanced accuracy; among near-ties the fewest genes) chose the Spearman
   correlation filter with 5 genes: accuracy 0.61, sensitivity 0.53, specificity 0.66.
3. The five genes are CDON, UNC80, RIMS2, MYRF (higher in non-responders) and ATPIF1 (higher in responders).
4. Frozen and applied to the three validation cohorts: accuracy 0.55, sensitivity 0.51, specificity
   0.57. Riaz and Gide reach 0.61 but their confidence intervals include 0.5; Hugo is below chance (0.35).
5. In single-cell data, four of the five genes are almost never detected in immune cells, so the
   bulk signature is mostly a tumour-tissue signal, not a T-cell-state signal.
6. The T-cell-state difference that is clear in single cells (memory-like CD8 share 77% vs 38%) is
   weak when measured in bulk (AUROC 0.58).

## 4. Please check: every number in the report against its table

| Report section | Number | File in `results/tables/` |
|---|---|---|
| 3.1 | 16,517 shared genes; 5,000 analysed | `bulkdisc_chosen.json` (`n_genes_common`, `n_genes_analysed`) |
| 4.1, Table 2 | Ranges over 160 combinations; best size per method; stability | `bulkdisc_cv_summary.tsv` |
| 4.1 | Chosen model: Spearman, 5 genes, 0.61 / 0.53 / 0.66 / 0.63 | `bulkdisc_cv_summary.tsv` (row with `chosen = True`) |
| 4.1 | Five genes, direction, selection frequency 44% to 80% | `bulkdisc_frozen_model.tsv` |
| 4.1 | Larger lists (150 to 500 genes): accuracy 0.61 to 0.63 | `bulkdisc_cv_larger_gene_lists.tsv` |
| 4.2, Table 3 | Validation per cohort with confidence intervals | `bulkdisc_validation.tsv` |
| 4.2 | All three cohorts together: 0.55 / 0.51 / 0.57 / 0.57 | `bulkdisc_chosen.json` (`pooled_validation`) |
| 4.3 | Five genes in immune cells (≤ 2%; ATPIF1 49%, p = 0.03) | `bulkdisc_genes_singlecell_summary.tsv` |
| 4.3 | Top 100 genes: 99 measured, 61 not expressed, 15 of 38 agree | `bulkdisc_top100_singlecell_summary.tsv` |
| 4.4 | Memory-like share 77% vs 38%, q = 0.025 | `state_association_pre.tsv` |
| 4.4 | State-marker score, AUROC 0.58 (0.49 to 0.66) | `aligned_metrics.tsv` |
| Limitation 4 | First version: 100-gene t-test filter, validation accuracy 0.48 | `v1_bulkdisc_chosen.json`, `v1_bulkdisc_validation.tsv` |

Figures: Figure 1 = `results/figures/fig15_design_bulk_discovery.png`,
Figure 2 = `results/figures/fig14_bulk_discovery_validation.png`.

## 5. Where each method comes from (for the Methods section and for questions)

| Choice | Course source |
|---|---|
| Filter / wrapper / embedded families | Lecture 9 |
| ANOVA F (t-test) filter | Lecture 9; Homework 3 Parts B and D |
| Mutual information filter | Lectures 9 and 10; Homework 3 Part B |
| Spearman correlation filter | Lecture 9; correlation ranking in Lecture 12 (van't Veer) |
| Recursive feature elimination, 5 genes per step | Homework 3 Part D |
| L1 logistic regression | Lectures 9, 10, 13; Homework 3 Part D |
| Elastic net | Lecture 14 |
| Random forest, gradient boosted trees | Lecture 13 |
| Gene count chosen by cross-validation in steps of 5 | Lecture 12 (van't Veer's 70 genes); Lecture 10 |
| 5,000 most variable genes first | Homework 3 Part A |
| Gene selection inside each fold (no selection bias) | Homework 3 Part C |
| Balanced accuracy; stability by Jaccard similarity | Homework 3 Parts C and D |

## 6. Safe wording

| Claim | Status | Say | Do not say |
|---|---|---|---|
| Methods compared in Liu | Cross-validated, honest | "performed similarly and modestly" | "X is the best method" |
| 5-gene model, accuracy 0.61 | Chosen among near-ties | "selected by a pre-set rule" | "optimal signature" |
| Validation 0.55 overall | Weak | "partial and inconsistent transfer" | "validated", "predicts response" |
| Gide AUROC 0.70 | One cohort of three | "the strongest single cohort" | "significant validation" |
| Tumour-cell origin of the genes | Exploratory, immune cells only | "most likely from tumour or stromal cells" | "tumour genes" as a fact |
| Memory-like vs exhausted CD8 | Reproduces published work, 19 patients | "agrees with Sade-Feldman et al." | "we discovered" |

## 7. Two things to know before you review

1. **The validation cohorts were tested twice on Dec 11.** The first run used five methods chosen
   without checking the lectures (it chose a 100-gene t-test filter; validation accuracy 0.48).
   The second run, now in the report, uses the course's methods. Both chose their model from Liu
   only, with the rule pushed to the repo before the results. The report states this in Limitation 4.
   Please keep that sentence.
2. **We decided not to rerun again.** Any further run would be another look at the same validation
   cohorts. The only reason to rerun is a specific request from Dr. Wu.

## 8. What is left before Dec 14

| # | Task | Who |
|---|---|---|
| 1 | Read the Introduction and Conclusion; fix wording | Ivy |
| 2 | Check the numbers in section 4 against the tables | Ivy |
| 3 | Confirm the two references that have no DOI (Tibshirani 1996; Pedregosa 2011) | Ivy |
| 4 | Approve the Contributions and AI-use statements | Both |
| 5 | Ask the TA whether the reference page counts toward the 5 pages | Jimmy |
| 6 | Send the draft to Dr. Wu and ask whether the design matches what she wanted | Jimmy |
| 7 | Export the final PDF and submit on Canvas | Jimmy |

## 9. Earlier work (not in the report)

The original design and your two analyses in `docs/bulk_validation_extensions/` are still in the
repo and still reproducible; see "Earlier analyses" in `README.md`. Your finding that the LTB/CCR7
score tracks T-cell abundance in bulk is no longer cited by number, but it supports the same
conclusion as section 4.3 of the report and is credited in the Contributions statement.
