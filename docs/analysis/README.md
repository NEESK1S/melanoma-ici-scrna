# State Scores and Cohort Transfer in Bulk RNA-seq

These analyses extend the [main bulk validation workflow](../STEP7_RESULTS.md). The state–abundance analysis extends the [Step 8 LTB/CCR7 evaluation](../PREREG_RIAZ.md) by testing whether the score improves prediction beyond a T-cell abundance proxy. The within- versus cross-cohort analysis adds a within-cohort benchmark to [Step 9](../../scripts/09_loco_bulk.py).

## State score versus T-cell abundance

The LTB/CCR7 state score correlated strongly with the CD3D/CD3E T-cell abundance proxy across all four cohorts (Spearman ρ = 0.66–0.93). Both scores are mean within-sample gene ranks; neither measures a cell fraction.

![State–abundance overlap and incremental prediction](figures/state_abundance.png)

*Left: score correlations. Right: change in held-out-cohort AUROC when adding the state score to an abundance-only logistic model. Bars show pointwise 95% bootstrap intervals.*

Adding the state score improved AUROC in two cohorts and reduced it in two; all paired difference intervals included zero. After abundance adjustment, no state association passed BH correction across cohorts (minimum q = 0.101). **There was no consistent evidence of additional predictive value from this state proxy.** This does not establish that the scores measure the same biology.

[Results](tables/state_abundance_prediction.tsv) · [Correlations](tables/state_abundance_correlations.tsv) · [Adjusted associations](tables/conditional_associations.tsv) · [Code](../../scripts/bulk_validation_extensions/state_abundance.py)

## Within-cohort versus cross-cohort prediction

Step 9 was extended with repeated nested validation within each cohort, using the same patients, shared genes and model families. Feature selection, scaling and tuning were restricted to training splits. Internal results average five out-of-fold predictions per patient.

![Within-cohort and cross-cohort discrimination](figures/within_cross.png)

*Blue: within-cohort validation. Orange: training on the other three cohorts. Bars show pointwise 95% bootstrap intervals conditional on the saved predictions.*

Gide had the strongest internal discrimination: **0.782 for LASSO and 0.761 for ridge**, versus **0.627 and 0.677** across cohorts. Neither paired difference interval excluded zero. Riaz showed the reverse pattern; Hugo and Liu provided weaker or model-dependent results.

**Internal validation did not consistently outperform cross-cohort validation.** Training sizes, tuning splits and prediction averaging differed between the two settings, so their difference cannot be attributed specifically to batch effects.

[Results and paired intervals](tables/within_cross_metrics.tsv) · [Repeat sensitivity](tables/repeat_metrics.tsv) · [Code](../../scripts/bulk_validation_extensions/within_vs_cross_cohort.py)

---

These are retrospective exploratory analyses. Bootstrap intervals do not include full retraining uncertainty. State–abundance results use [`85b159a`](https://github.com/NEESK1S/melanoma-ici-scrna/tree/85b159aad30b41e48e7a25b4b14ce6455f208459); the model comparison reproduces [`6f85593`](https://github.com/NEESK1S/melanoma-ici-scrna/tree/6f85593f53b2722730d3720d38c329d67988920f). The frozen five-gene rule was unchanged. [Methods and provenance](METHODS.md).

From the repository root, run `python scripts/bulk_validation_extensions/run_bulk_validation_extensions.py` after [setting up the reproduction environment](REPRODUCE.md).
