# Steps 6–9: external validation on four bulk cohorts

**Bottom line.** The frozen 5-gene signature from step 4 shows **no evidence of transfer** to bulk
tumour RNA-seq: its cohort-stratified AUROC across 236 patients is **0.50 [0.42–0.59]**. A post-hoc
two-gene version (LTB + CCR7), pre-registered before the last cohort was opened, pointed in the
right direction on Riaz (**AUROC 0.64 [0.42–0.83]**) but did **not** meet its success criterion.
Models trained on bulk tumours themselves (leave-one-cohort-out) also failed to beat the Ayers score,
so cross-cohort prediction is hard in general, not only across the single-cell → bulk gap.

## 1. What was tested

| Item | Choice | Why |
|---|---|---|
| Model | The step-4 signature, frozen on 2026-11-12 (`results/tables/signature_frozen.tsv`) | No refitting on any validation cohort |
| Score | Within-sample percentile rank: mean rank of up-genes minus mean rank of down-genes | Works across platforms and units (FPKM, TPM, counts) without cross-cohort normalisation |
| Labels | Responder = CR/PR; non-responder = SD/PD; MR/NE dropped | Fixed before any cohort was scored |
| Samples | Pretreatment only, one row per patient (replicates averaged) | Matches the discovery design |
| Baselines | Ayers 18-gene T-cell-inflamed profile, CD8A, TCF7, all with the same rank rule | Published standard (Ayers) and single-gene references |
| Uncertainty | 2,000 class-stratified bootstrap resamples; paired bootstrap CI for differences | A point estimate alone is not a result |

## 2. Cohorts after harmonisation (`results/tables/bulk_cohort_status.tsv`)

| Cohort | Therapy | Patients | R / NR | Notes |
|---|---|---|---|---|
| Hugo 2016 (GSE78220) | anti-PD-1 | 26 | 14 / 12 | Pt16 is an on-treatment biopsy (dropped); Pt27A/B averaged |
| Riaz 2017 (GSE91061) | nivolumab | 51 | 10 / 41 | Ipilimumab-naive and ipilimumab-progressed; CR+PR pooled by the authors |
| Gide 2019 (PRJEB23709) | anti-PD-1 monotherapy | 41 | 19 / 22 | Combination arm not used |
| Liu 2019 (Nat Med) | anti-PD-1 | 118 | 47 / 71 | Biopsy contexts 1–3 (pretreatment); CCL5 absent, so Ayers uses 17/18 genes |

## 3. Primary endpoint: frozen signature, AUROC per cohort (`external_metrics.tsv`, `fig7`, `fig8`)

| Cohort | Signature | Ayers | CD8A | TCF7 | Signature − Ayers (95% CI) |
|---|---|---|---|---|---|
| Hugo | 0.58 [0.35–0.80] | 0.47 | 0.53 | 0.31 | [−0.30, 0.52] |
| Riaz | 0.53 [0.30–0.73] | 0.65 | 0.67 | 0.57 | [−0.49, 0.24] |
| Gide | 0.44 [0.26–0.61] | **0.84** | 0.82 | 0.66 | **[−0.64, −0.15]** (worse) |
| Liu | 0.50 [0.39–0.61] | 0.54 | 0.51 | 0.54 | [−0.21, 0.14] |
| Combined (cohort-stratified) | **0.50 [0.42–0.59]** | 0.58 [0.49–0.66] | 0.55 | 0.55 | [−0.21, 0.07] |

- At the cohort's median score the signature has sensitivity and specificity of about 0.5 in every cohort
  (PPV and NPV track prevalence), i.e. no usable operating point.
- Excluding stable disease (CR/PR vs PD) does not change the conclusion (`external_metrics_sd_excluded.tsv`).
- **Overall survival:** no association in any cohort (Cox HR per SD 0.80–1.16, all p > 0.3; `fig9`).
- **Rank saturation check:** TNRC6B sits at the 98th percentile in a typical Gide sample, so it barely varies there.
- **Subgroups** (sex, prior ipilimumab; `external_subgroups.tsv`): small, all CIs cross 0.5, no subgroup
  where the signature works and the others don't.

**Context, not an excuse:** the published Ayers score itself is near chance in Hugo (0.47) and Liu (0.54).
Response prediction from a single bulk biopsy is hard and cohort-dependent, which is a finding in itself.

## 4. Exploratory: single genes (`external_gene_diagnostics.tsv`; not a test)

| Gene (discovery direction) | Hugo | Gide | Liu | Riaz |
|---|---|---|---|---|
| LTB (up in R) | 0.57 | **0.77** | 0.59 | 0.59 |
| CCR7 (up in R) | 0.61 | **0.78** | **0.62** | 0.68 |
| FAM102A (up in R) | 0.71 | 0.38 | 0.50 | 0.53 |
| TNRC6B (up in R) | 0.51 | 0.50 | **0.35** (reversed) | 0.61 |
| GZMH (down in R) | 0.51 | **0.72** (reversed) | 0.53 | 0.57 (reversed) |

Bold = 95% CI excludes 0.5. LTB and CCR7 (memory-like / naive T-cell genes) are the only genes that point
the discovery direction in every cohort. GZMH (cytotoxic effector) flips: in sorted immune cells it marks
exhausted/effector CD8 T cells enriched in non-responders, but in bulk tumour it mostly measures how many
T cells are present, which favours response.

## 5. Step 8: the single pre-registered test on Riaz (`docs/PREREG_RIAZ.md`, `fig10`)

The LTB + CCR7 hypothesis was chosen **after** seeing Hugo, Gide and Liu, then written down and committed
(commit `bf035b0`, 13:37) before Riaz was scored. The test script was committed before it was run.

| Analysis | n (R) | AUROC [95% CI] |
|---|---|---|
| **Primary: Riaz, all patients** | 51 (10) | **0.64 [0.42–0.83] → H1 not supported** (needed CI low > 0.5) |
| Riaz, ipilimumab-progressed | 26 (4) | 0.82 [0.55–1.00] |
| Riaz, ipilimumab-naive | 25 (6) | 0.50 [0.21–0.78] |
| Riaz, SD excluded | 35 (10) | 0.66 [0.44–0.86] |
| Riaz, overall survival | 51 (34 deaths) | HR per SD 0.65 [0.42–0.995]; log-rank (median split) p = 0.83 |
| Hugo / Gide / Liu (descriptive only, hypothesis came from these) | — | 0.59 / 0.78 / 0.61 |

**Correct reading:** the direction replicates but the test is underpowered (10 responders); the result is
"not confirmed", not "confirmed" and not "refuted". The subgroup and survival numbers are secondary and
must not be promoted to the headline.

## 6. Calibration of the step-4 model (`calibration.tsv`, `fig4c`)

Out-of-fold probabilities on the 19 discovery patients: Brier 0.18 vs 0.25 for always predicting the base
rate (skill 0.26). A third of predictions are below 0.1 or above 0.9, so the model is over-confident for
its sample size. Calibration does not apply to the bulk cohorts (rank score, no probabilities).

## 7. Fixes made during review (all before final numbers)

- Hugo metadata parsed per sample as key:value pairs (cells without ":" crashed the old parser).
- Combined AUROC is cohort-stratified; raw pooling mixes platform offsets with real signal.
- Missing baseline genes are logged (CCL5 in Liu).
- Riaz survival: `OS_SOR = 1` means censored; death = `1 − OS_SOR` (authors' code uses `!OS_SOR`).
- Riaz gene IDs: scored genes mapped through an HGNC-verified table; all others kept as background.

## 8. Step 9: leave-one-cohort-out bulk models (`docs/PREREG_LOCO.md`, `loco_*.tsv`, `fig11`, `P8`)

Plan committed before the script existed (`43a3706`); script committed before it ran. Train on three bulk
cohorts, test on the fourth; features = within-sample ranks of the 16,517 shared genes; gene filter,
scaling and C chosen inside the training cohorts only (inner leave-one-cohort-out).

| Held-out cohort | Bulk LASSO | Bulk ridge | Ayers | CD8A | Single-cell signature |
|---|---|---|---|---|---|
| Hugo | 0.36 [0.14–0.59] | 0.42 | 0.47 | 0.53 | 0.58 |
| Riaz | 0.61 [0.40–0.81] | 0.65 | 0.65 | 0.67 | 0.53 |
| Gide | 0.63 [0.45–0.79] | 0.68 | **0.84** | 0.82 | 0.44 |
| Liu | 0.50 (0 genes kept) | 0.57 | 0.54 | 0.51 | 0.50 |
| **Combined (stratified)** | **0.52 [0.49–0.54]** | **0.58 [0.50–0.66]** | 0.58 [0.49–0.67] | 0.55 | 0.50 |

- Decision rule 1 (bulk model transfers, CI low > 0.5): **not met** for LASSO; ridge's CI touches 0.50.
- Decision rule 2 (beats Ayers): **not met** (LASSO − Ayers [−0.15, 0.02]; ridge − Ayers [−0.06, 0.07]).
- With Liu held out, the inner tuning picked the strongest penalty and LASSO kept no genes (constant
  prediction, AUROC exactly 0.50): the training cohorts held no signal that generalised between them.
- Genes the LASSO picked in all three non-empty folds are mostly **tumour-intrinsic and stromal**
  (DCT, BIRC7, PTPRZ1 — melanocyte lineage; COL11A1, MMP9, ITGB8 — matrix) plus IL7R. These likely
  reflect cohort differences in tumour composition rather than immune biology (`loco_genes.tsv`).
- **Reading (rule 3):** neither single-cell nor bulk-trained models transfer, so the main obstacle is
  heterogeneity between cohorts (drug, prior ipilimumab, biopsy site, platform, response assessment),
  not only the single-cell → bulk gap. More model complexity (ridge vs LASSO) did not help.

## 9. Clinical operating point and age subgroups (`scripts/07c_threshold_and_age.py`, `fig12`)

**Use case and threshold rationale.** Before starting anti-PD-1, the test would flag patients unlikely to
respond so the oncologist can consider combination therapy or a trial. Wrongly flagging a real responder
(taking an effective drug away) is the costlier error, so the cutoff targets **≥ 90% sensitivity for
responders**. It was fixed on the 19 discovery patients' out-of-fold scores as a percentile of the score
distribution (rank scores have no common absolute scale across platforms) and applied unchanged to each
cohort. PPV/NPV use an assumed real-world response rate of 40% (anti-PD-1 monotherapy trials report
roughly 33–45%; cite the trial in the report).

| Method (all four cohorts, n = 236) | Patients flagged | Sensitivity | Specificity | NPV at 40% |
|---|---|---|---|---|
| Single-cell signature | 33% | **0.67 [0.57–0.77]** (target 0.90 missed) | 0.34 [0.26–0.41] | 0.60 |
| Ayers T-cell score | 2% | 0.98 | 0.02 | 0.58 |
| CD8A | 8% | 0.97 | 0.10 | 0.82 |

- The signature's cutoff does not hold its promise in new patients: about 1 in 3 true responders would be
  flagged, and 40% of flagged patients would actually have responded. Not clinically usable.
- For Ayers and CD8A, keeping every discovery responder above the cutoff forced the cutoff to the very
  bottom (one discovery responder had the lowest score), so they flag almost nobody: safe but useless.
  A 19-patient discovery set cannot set a reliable clinical threshold for any method.
- A real deployment would also need an absolute threshold for a single new patient; a within-cohort
  percentile assumes a reference population is available.

**Age (< 65 vs ≥ 65; recorded only in Hugo and Gide, n = 67; descriptive).**

| Age group | n (R) | Signature AUROC [95% CI] | Ayers | CD8A |
|---|---|---|---|---|
| < 65 (median 55) | 36 (16) | 0.60 [0.41–0.79] | 0.73 | 0.75 |
| ≥ 65 (median 72) | 31 (17) | **0.28 [0.10–0.50]** | 0.71 | 0.71 |

The signature points the **wrong way in older patients** (CI upper bound at 0.50), while Ayers and CD8A
are stable across age. With 31 patients this could be chance, but it is the kind of subgroup difference the
course asks us to report. One hypothesis for the discussion: memory-like/naive T-cell genes (LTB, CCR7) fall
with age (immunosenescence), so their baseline level may reflect age as much as response. Sex and prior
ipilimumab subgroups are in `external_subgroups.tsv`; ancestry is not recorded in any cohort.

## 10. Limitations

1. Discovery has 19 patients; the step-4 permutation p is 0.079, so the signature was weak from the start.
2. Sorted CD45+ immune cells (discovery) vs whole tumour (validation): a cell-composition signal in
   immune cells is diluted, and partly inverted, by tumour purity and immune infiltration in bulk.
3. Cohorts differ in drug, prior ipilimumab, biopsy site, platform and response assessment.
4. Riaz has 10 responders, so even a real effect of AUROC ≈ 0.65 would often fail the pre-registered test.
5. The leave-one-cohort-out plan was written after cohort-level results of other methods had been seen.
6. Age is available for 67 of 236 patients; ancestry for none.
