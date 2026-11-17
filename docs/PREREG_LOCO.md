# Leave-one-cohort-out (LOCO) bulk model: analysis plan, written before running

**Status:** locked 2026-11-16, committed before `scripts/09_loco_bulk.py` exists or is run.

## Question
The single-cell signature did not transfer to bulk tumour RNA-seq (combined AUROC 0.50).
Is that because of the **single-cell → bulk gap**, or is **predicting response from one bulk
biopsy hard in general**? We answer it by training a model *on bulk data itself* and testing it on a
bulk cohort it never saw.

This is an added analysis that explains the result. It is **not** a replacement or rescue of the frozen
signature, which stays the primary model of the project.

## Design
| Item | Choice |
|---|---|
| Cohorts | Hugo (26), Riaz (51), Gide (41), Liu (118); same labels and samples as step 7 |
| Folds | 4 folds: train on 3 cohorts, test on the 4th; each cohort is held out once |
| Genes | the 16,517 genes present in all four cohorts (Riaz mapped with the HGNC Jan-2017 table) |
| Features | within-sample percentile rank of each gene among the 16,517 (removes platform/unit differences) |
| Gene filter (training fold only) | keep genes with mean rank ≥ 0.5 in the training patients, then the 1,000 with the highest rank variance; z-score with training mean/SD |
| Primary model | L1 (LASSO) logistic regression, `class_weight="balanced"` (same family as step 4) |
| Secondary model | L2 (ridge) logistic regression, same settings: an architecture check, not a second chance |
| Tuning | C from {0.003, 0.01, 0.03, 0.1, 0.3, 1.0}, chosen by inner leave-one-cohort-out across the 3 training cohorts (mean AUROC); no test-cohort data used |
| Comparators on each held-out cohort | Ayers T-cell-inflamed profile, CD8A, frozen single-cell signature (all rank scores, unchanged) |
| Metrics | AUROC per held-out cohort with 2,000 class-stratified bootstrap CIs; paired bootstrap CI of (LOCO model − Ayers); combined cohort-stratified AUROC |
| Seed | 718 |

## Decision rules (fixed now)
1. **Bulk model transfers** if its combined cohort-stratified AUROC has CI low > 0.5.
2. **Bulk model beats Ayers** if the combined paired difference CI is entirely above 0.
3. Reading: bulk model transfers but the single-cell signature does not → the gap is single-cell → bulk.
   Neither transfers → bulk response prediction across cohorts is hard in general (heterogeneous cohorts).
4. L2 results are reported alongside L1 whatever they show; the primary verdict uses L1.

## Honest caveat
We have already seen cohort-level results of the single-cell signature and baselines on all four cohorts.
Within each fold the test cohort is untouched by training, but the design was written by people who had
seen those results. The report must say so.
