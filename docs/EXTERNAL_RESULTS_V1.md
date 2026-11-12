# External validation v1 — reproducible results

**Scope.** All four bulk cohorts are external evaluation sets. Only the 19
Sade-Feldman pretreatment patients trained the two models. The analysis plan and
model hashes were saved before external AUROC computation. This is an exploratory
course analysis, not prospective clinical validation or proof of new biomarkers.

## Included patients

| cohort | available_candidate_patients | primary_patients | primary_R | primary_NR | endpoint |
| --- | --- | --- | --- | --- | --- |
| sade_feldman | 19 | 19 | 9 | 10 | Sade-Feldman deposited response label |
| hugo | 26 | 26 | 14 | 12 | Hugo deposited response grouping |
| riaz | 49 | 49 | 10 | 39 | Objective response: PRCR vs SD/PD |
| gide | 72 | 72 | 45 | 27 | Published clinical benefit (includes durable SD) |
| liu | 118 | 102 | 41 | 61 | Objective response: CR/PR vs SD/PD |

Hugo: 28 profiles → exclude one on-treatment profile → 27 pretreatment biopsies
→ average Pt27A/B → 26 patients. Riaz: 51 pretreatment profiles → exclude 2 unknown
outcomes → 49 patients. Gide: 91 runs → 73 pretreatment → one missing linked
clinical record → 72 patients. Liu: 121 expression profiles → 104 Pre-PD1 → exclude
2 Mixed Response records → 102 primary patients; 118 in the prespecified broader
timing analysis. Exclusion reasons and original labels are saved in the eligibility tables.

## Discovery evaluation

| method | n | responders | AUROC | average_precision | evaluation |
| --- | --- | --- | --- | --- | --- |
| state9_l1 | 19 | 9 | 0.9111 | 0.8412 | nested patient LOOCV |
| ayers_plus_states_l1 | 19 | 9 | 0.8889 | 0.7766 | nested patient LOOCV |
| ayers17_signed_rank_proxy | 19 | 9 | 0.1333 | 0.3375 | fixed score, discovery patients |
| TCF7_rank | 19 | 9 | 0.9222 | 0.8783 | fixed score, discovery patients |
| CD8A_rank | 19 | 9 | 0.3556 | 0.401 | fixed score, discovery patients |
| memory_minus_exhausted | 19 | 9 | 0.9111 | 0.8871 | fixed score, discovery patients |

The fitted models use nested leave-one-patient-out predictions here. Fixed gene
scores are not fitted classifiers. These measurements differ from the earlier
0.92 AUROC for a directly observed single-cell proportion: the new inputs are
gene-expression ranks intended for transfer to bulk tissue. No patient-overlapping
CV bootstrap interval is presented as full training uncertainty.

## External results

| cohort | method | n | responders | AUROC (95% CI) | AP |
| --- | --- | --- | --- | --- | --- |
| hugo | 5-gene L1 signature | 26 | 14 | 0.464 (0.208–0.696) | 0.569 |
| hugo | Ayers proxy + state modules | 26 | 14 | 0.440 (0.214–0.667) | 0.605 |
| hugo | Ayers17 available-gene proxy | 26 | 14 | 0.494 (0.250–0.714) | 0.535 |
| hugo | TCF7 rank | 26 | 14 | 0.310 (0.119–0.536) | 0.497 |
| hugo | CD8A rank | 26 | 14 | 0.530 (0.280–0.762) | 0.560 |
| hugo | Memory minus exhaustion | 26 | 14 | 0.500 (0.250–0.732) | 0.632 |
| riaz | 5-gene L1 signature | 49 | 10 | 0.685 (0.482–0.856) | 0.457 |
| riaz | Ayers proxy + state modules | 49 | 10 | 0.559 (0.310–0.795) | 0.412 |
| riaz | Ayers17 available-gene proxy | 49 | 10 | 0.656 (0.436–0.862) | 0.521 |
| riaz | TCF7 rank | 49 | 10 | 0.574 (0.362–0.774) | 0.344 |
| riaz | CD8A rank | 49 | 10 | 0.663 (0.442–0.862) | 0.502 |
| riaz | Memory minus exhaustion | 49 | 10 | 0.569 (0.303–0.805) | 0.382 |
| gide | 5-gene L1 signature | 72 | 45 | 0.695 (0.565–0.812) | 0.784 |
| gide | Ayers proxy + state modules | 72 | 45 | 0.539 (0.401–0.669) | 0.671 |
| gide | Ayers17 available-gene proxy | 72 | 45 | 0.803 (0.695–0.903) | 0.863 |
| gide | TCF7 rank | 72 | 45 | 0.613 (0.470–0.745) | 0.717 |
| gide | CD8A rank | 72 | 45 | 0.768 (0.650–0.875) | 0.845 |
| gide | Memory minus exhaustion | 72 | 45 | 0.564 (0.424–0.695) | 0.682 |
| liu | 5-gene L1 signature | 102 | 41 | 0.608 (0.488–0.725) | 0.549 |
| liu | Ayers proxy + state modules | 102 | 41 | 0.597 (0.477–0.708) | 0.493 |
| liu | Ayers17 available-gene proxy | 102 | 41 | 0.520 (0.403–0.639) | 0.479 |
| liu | TCF7 rank | 102 | 41 | 0.538 (0.419–0.657) | 0.504 |
| liu | CD8A rank | 102 | 41 | 0.498 (0.386–0.619) | 0.453 |
| liu | Memory minus exhaustion | 102 | 41 | 0.578 (0.462–0.690) | 0.460 |

AP is average precision; its no-skill reference depends on responder prevalence.
Intervals use 2,000 stratified patient bootstrap draws, paired across methods.
They condition on the fitted model and observed class counts and do not quantify
all uncertainty from training on only 19 patients.

## Prespecified primary comparison

| cohort | n | comparison | delta | variance | p | test_status | BH_q |
| --- | --- | --- | --- | --- | --- | --- | --- |
| hugo | 26 | state9_l1 - ayers17_signed_rank_proxy | -0.02976 | 0.01675 | 0.81814 | ok | 0.81814 |
| riaz | 49 | state9_l1 - ayers17_signed_rank_proxy | 0.02821 | 0.00506 | 0.69177 | ok | 0.81814 |
| gide | 72 | state9_l1 - ayers17_signed_rank_proxy | -0.10782 | 0.00224 | 0.02277 | ok | 0.09108 |
| liu | 102 | state9_l1 - ayers17_signed_rank_proxy | 0.08796 | 0.00253 | 0.08002 | ok | 0.16004 |

Two-sided paired DeLong tests compare the nine-gene model with the Ayers17
available-gene signed-rank proxy. BH correction covers the four primary cohort comparisons.
The direction of the difference must be read alongside the p/q value; a small
p value alone does not establish improvement. The comparator is an equal-weight
signed-rank adaptation excluding CCL5, **not** the full 18-gene profile or original
weighted clinical assay. CCL5 is absent from the original Liu supplementary matrix
and its mirror; this amendment was recorded before model fitting or external scoring.

## What was fixed and what remains limited

- Nine inherited annotation markers were candidates; this analysis does not discover novel genes.
- Discovery inputs use per-patient mean linear TPM. Bulk inputs use mapped linear
  TPM or FPKM, normalized per biopsy before any within-patient averaging. One shared
  gene universe defines the ranks, computed independently for each profile. Scaling and C selection
  occur inside training folds; neither model is refitted on external patients.
- Only response labels from discovery were used for fitting. External labels were
  inspected for eligibility/endpoint mapping, then used for evaluation.
- Gide's primary outcome includes durable stable disease. Its objective-response
  and treatment-stratum analyses are separate prespecified sensitivities. Liu's
  broader biopsy-timing analysis is also reported separately. See the full metrics TSV.
- Sorted CD45+ cells and whole-tumor bulk tissue differ biologically; ranks cannot
  eliminate that difference. Small discovery size and mixed treatments limit inference.
- Cohort-specific IDs and a label-free expression similarity screen cannot prove
  all patients are independent across publications; no genotype-based deduplication was possible.
- The public Gide Kallisto quantifications support this validation. They do not
  complete the separately proposed FASTQ → Salmon NGS exercise.
- No score threshold was optimized on external cohorts. Logistic outputs are
  ranking scores, not calibrated clinical probabilities.

**Post-evaluation distribution diagnostic.** Some external features are about
30 discovery-training standard deviations from the training mean. Liu's primary
model scores are extremely small (maximum approximately 2.51e-12), despite AUROC
0.608. This is evidence against treating these scores as calibrated response
probabilities. Very small scores can still preserve patient ordering. A global
score shift alone does not explain an AUROC decrease; determining the biological
and technical causes requires further study. Diagnostic values are retained in
`domain_shift_diagnostic_v1.tsv`; no model was refitted for this inspection.

## Figures and reproducibility

![External ROC curves](../results/figures/external_roc_v1.png)

![External AUROC intervals](../results/figures/external_auc_intervals_v1.png)

![Candidate stability](../results/figures/signature_stability_v1.png)

Run instructions are in `REPRODUCE_TRANSFER.md`; the full prescoring specification
and references are in `ANALYSIS_PLAN_V1.md`. Predictions, exclusions, frozen model,
selection frequencies and audit hashes are retained. Positive, null and negative
results are all reported. Team review is still required before submission.
