# Methods and provenance

## Analysis boundaries

Both analyses use author-published processed expression data and the same cohort sizes: Hugo 26 patients (14 responders), Riaz 51 (10), Gide 41 (19) and Liu 118 (47). Responders are CR/PR and non-responders SD/PD, with one record per patient within each cohort. Gide is restricted to anti-PD-1 monotherapy. Liu includes biopsy contexts 1–3; specimens precede PD-1 therapy but are not uniformly treatment-naive.

The state–abundance analysis is based on commit `85b159aad30b41e48e7a25b4b14ce6455f208459`; the within/cross-cohort analysis uses `6f85593f53b2722730d3720d38c329d67988920f`. Their expression preprocessing differs, so the results are reported as separate versioned analyses.

## State–abundance analysis

Genes receive average-tie percentile ranks within each patient's full measured gene background. The earlier analysis retains full precision and corrects duplicate-label row selection. Riaz CD3D/CD3E names are mapped from existing Entrez rows; the later complete HGNC mapping is not substituted retrospectively. No missing proxy gene is imputed.

The state proxy is mean rank(LTB, CCR7), and the abundance proxy mean rank(CD3D, CD3E). Spearman correlations use 2,000 ordinary patient-bootstrap resamples. Association models are cohort-specific binomial logistic GLMs with standardized predictors and an explicitly implemented HC3 score-sandwich covariance; the four abundance-adjusted state tests form the main BH family. These approximate Wald tests do not establish causality or control all clinical confounding.

Incremental prediction compares two independent L2 logistic pipelines: abundance alone and abundance plus state. Each trains on three cohorts and predicts the fourth. StandardScaler is fitted only to training patients. Logistic regression uses fixed C=1, no class weighting and no tuning. Paired AUROC differences use 2,000 shared, class-stratified patient-bootstrap draws conditional on the fitted predictions.

## Within/cross-cohort analysis

The latest original Step 6 loaders, four-decimal expression serialization and HGNC mapping were preserved. The same 16,517-gene intersection defines within-sample ranks. Coverage-based shared-gene selection uses all four assay gene lists and is not a prospective unknown-assay deployment protocol. The original duplicate-row rule was retained to reproduce Step 9.

Every model training split filters genes by mean rank ≥0.5, selects the 1,000 highest-variance retained genes, and standardizes using training means and sample SD. Models use balanced class weights and the Step 9 grid C={0.003, 0.01, 0.03, 0.1, 0.3, 1}. LASSO uses liblinear; ridge uses the default L2 solver. Both use max_iter=5000 and random_state=718.

Cross-cohort models use the original inner leave-one-training-cohort-out tuning. Within-cohort validation uses five outer stratified folds repeated with seeds 718–722 and three stratified inner folds with seed 718. Every inner split refits its own feature filter and scaler. Equal tuning scores select the earliest, smaller C. Each patient's five out-of-fold probabilities are averaged for the main descriptive internal summary; the five individual-repeat AUROCs are also reported.

Within-cohort training sizes are 20–21 (Hugo), 40–41 (Riaz), 32–33 (Gide) and 94–95 (Liu). Cross-cohort sizes are 210, 185, 195 and 118. Paired intervals use 2,000 class-stratified patient-bootstrap draws. Because models share training patients and intervals hold predictions fixed, these intervals do not represent the full sampling uncertainty of the learning procedure. They are pointwise exploratory intervals, without multiple-comparison claims. Averaging internal predictions also distinguishes the internal estimator from a single external fit.

The Ayers-labelled comparator is an available-gene, unsigned rank proxy, not a reproduction of the original weighted clinical gene-expression assay.

## Numerical checks and source records

The eight cross-cohort outputs reproduce the archived Step 9 AUROCs exactly; the maximum individual prediction difference is below 5×10⁻¹². All 208 outer fits passed patient-partition and prediction-reconstruction checks. Representative inner tuning and final fits were independently checked against the original Step 9 functions. Earlier state–abundance files and the source snapshots were unchanged.

This addition contains result summaries and figures from those analyses. It does not change the original models or pipeline. The analysis scripts remain outside this documentation addition; the existing main-pipeline command does not generate these additional tables.

AI-assisted implementation and review used Scientific Agent Skills procedures; workflow reference: Kassis T, Agarwal V, He Y, Patel D, Brueckner AM. *Scientific Agent Skills: A Library of Procedural Knowledge for Research Agents*. 2026. https://arxiv.org/abs/2609.00065. This reference concerns software workflow, not melanoma biology.
