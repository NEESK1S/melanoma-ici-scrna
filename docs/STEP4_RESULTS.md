# Step 4 results: the gene signature

Frozen on 2026-11-12. Code: `scripts/signature_core.py`, `scripts/04_signature.py`;
parameters: `config/config.yaml` (`signature:`). Independent review: PASS WITH NOTES (no leakage;
all numbers reproduced); every note is addressed below.

## How the model was built

- **Data:** 19 pretreatment biopsies (9 responders, 10 non-responders). One row per biopsy:
  mean log-expression of its CD45+ immune cells (pseudobulk). Candidate genes: the 19,581
  genes also measured in the Hugo bulk cohort, so the signature can transfer.
- **Model:** L1 (LASSO) logistic regression. With 19 patients a large model would memorise them;
  L1 sets most gene weights to zero and keeps a short, readable list.
- **Honest estimate:** nested leave-one-patient-out cross-validation. In each of 19 folds, every
  choice that could learn from the data is made on the 18 training patients only: gene filtering,
  scaling, the L1 strength C (inner leave-one-out), stability selection (100 resamples) and each
  gene's direction. The held-out patient is scored once.
- **Primary endpoint (declared before any external data):** AUROC of the **rank score**,
  the rule that will be applied to bulk cohorts: mean within-sample percentile rank of
  "up in responders" genes minus "down" genes. It uses only that one sample, so it is immune to
  scale differences between labs. The model probability is secondary because it does not transfer.
- **Null:** the entire nested procedure rerun on 100 label shuffles (permutation test).

## Results

| Method (held-out predictions, n = 19) | AUROC [95% CI] | AUPRC | Permutation p |
|---|---|---|---|
| **Signature, rank score (primary)** | **0.80 [0.56–0.98]** | 0.76 | **0.079** |
| Signature, model probability | 0.81 [0.58–0.99] | 0.82 | 0.050 |
| TCF7 alone (not independent, see below) | 0.96 [0.83–1.00] | 0.95 | – |
| CD8A alone | 0.36 [0.11–0.63] | 0.41 | – |
| Ayers T-cell-inflamed (inverts here, see below) | 0.08 [0.00–0.26] | 0.33 | – |

Responder prevalence 0.47. Brier score of the model probability 0.18 (0.25 for always predicting
the base rate); the calibration plot (Fig. 4c) has ~5 patients per bin and is too noisy to interpret.

**Sensitivity check** (`scripts/04b_sensitivity_C.py`, `results/tables/sensitivity_C_grid.tsv`):
the chosen C hit the top of the pre-set grid in 8 of 19 folds. Rerunning with a wider grid gives
AUROC 0.84 (rank score) / 0.86 (model). The result is not an artefact of the grid; the pre-set
analysis stays primary because changing it after seeing the result would bias it.

## The frozen signature (5 genes)

| Gene | Direction | Stability-selection frequency | Folds (of 19) it appeared in | Highest in |
|---|---|---|---|---|
| LTB | up in responders | 0.53 | 19 | Treg, T_mixed, B |
| FAM102A | up | 0.43 | 10 | T_other, T_mixed |
| TNRC6B | up | 0.38 | 14 | broadly expressed |
| CCR7 | up | 0.37 | 6 | B, CD4/T_mixed |
| GZMH | down | 0.39 | 1 | NK, then exhausted CD8 |

**Only LTB passes the pre-set 0.5 stability threshold.** The other four entered through the
pre-set "keep at least 5 genes" rule. Across the 19 folds, 26 different genes were selected.
With 19 patients and many correlated genes, which exact genes get picked is unstable; the
*signal* is more stable than the *gene list* (the held-out AUROC holds at 0.80–0.84).

## How to interpret it

1. **Suggestive, not conclusive.** AUROC 0.80 with a wide CI and permutation p = 0.08 (rank score)
   at n = 19. The external cohorts (steps 6–7) are the real test.
2. **Biology.** The genes point to a lymphocyte-homing/LTB–CCR7 programme spanning B, Treg and
   T cells being higher in responders, consistent with step 3 (more memory-like CD8 and B cells in
   responders). GZMH (NK and exhausted CD8) is down in responders, but it appeared in only 1 of 19
   folds, so no conclusion rests on it. FAM102A and TNRC6B are not canonical immune markers.
3. **TCF7 is not a fair competitor here.** TCF7+ CD8 T cells were the headline finding of
   Sade-Feldman et al. on this same dataset, so its 0.96 is circular. The signature does not beat
   TCF7 here (difference CI upper bound 0.00); the fair comparison is in independent bulk cohorts.
4. **Ayers inverts on immune-only data.** It was built for bulk tumour tissue, where it measures
   immune infiltration; in CD45+-sorted cells it tracks activated/exhausted T-cell genes, which are
   higher in non-responders. It is compared fairly in steps 6–7.
5. **Known risk for transfer.** If signature genes are among the most highly expressed genes in a
   bulk sample, their within-sample ranks saturate and the score loses resolution (seen in the
   synthetic test before the fixture was made realistic). LTB and CCR7 may also be diluted by
   tumour content in bulk. Both are checked in step 7.

Figures: `results/figures/fig4_loocv_evaluation.png` (ROC, permutation null, calibration),
`fig5_signature_heatmap.png` (in-sample, optimistic by construction), `fig6_signature_cell_states.png`.
