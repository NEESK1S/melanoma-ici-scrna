# Handoff: modelling done → interpretation (Jimmy → Ivy)

Everything below is final, frozen on 2026-11-16 and reproducible with `python scripts/run_all.py --from 1`.
Read `docs/STEP4_RESULTS.md` (model) and `docs/STEP7_RESULTS.md` (validation) for full numbers.

## 0. Your tasks and timeline (handed over 2026-11-18)

Modelling, validation and all figures are finished and frozen; every main-pipeline number is in `results/tables/`.
Your two analyses in `docs/bulk_validation_extensions/` (state vs T-cell abundance; within- vs cross-cohort) are merged and now
feed the interpretation: they show the LTB/CCR7 score largely tracks T-cell abundance in bulk. Ask Jimmy if a
number seems missing or inconsistent.

**One gap to close first:** the scripts behind `docs/bulk_validation_extensions/` are not in the repo yet, so those tables can't be
regenerated. Please add them (e.g. `scripts/analysis/`) with a one-line run command in `docs/bulk_validation_extensions/README.md`;
the report's reproducibility section needs every figure to be regenerable.

| # | Task | Output | Target date |
|---|---|---|---|
| 0 | Commit the scripts behind `docs/bulk_validation_extensions/` | Scripts + run command | Nov 20 |
| 1 | Confirm with the TAs: slides or poster, presentation length, report page limit, our presentation day (Dec 1 or 3) | Short note to Jimmy | Nov 20 |
| 2 | Literature: 6–10 papers (Sade-Feldman 2018, Ayers 2017, Hugo 2016, Riaz 2017, Gide 2019, Liu 2019; TLS / B cells in ICI response; TCF7+ progenitor T cells; immunosenescence; CIBERSORTx) | Reference list + 1–2 lines each | Nov 24 |
| 3 | Slide deck from `docs/PROJECT_SUMMARY.md` §5, using `results/figures/presentation/P1–P8` | Draft deck | Nov 28 |
| 4 | Rehearsal with Jimmy; time it; practise the Q&A in `PROJECT_SUMMARY.md` §6 | Final deck | Nov 30 |
| 5 | Report: Introduction / clinical background, Related work, Discussion, Limitations | Draft sections | Dec 6 |
| 6 | CONSORT-style flow diagram (biopsies/patients → analysis cohorts; counts in `bulk_cohort_status.tsv` and `STEP7_RESULTS.md` §2) | One figure | Dec 6 |
| 7 | Assemble the full report, check every number against `results/tables/`, references + AI-tool appendix (`docs/ai_tools.md`) | Final PDF | Dec 11 (due Dec 12) |

Jimmy writes Data, Methods and Results (by Dec 6). Thanksgiving is Nov 26, so plan around it.

## 1. The story in five sentences

1. In single-cell data, responders start treatment with more memory-like and fewer exhausted CD8 T cells
   (q = 0.025), reproducing Sade-Feldman 2018.
2. An L1 logistic regression compressed this into 5 genes (LTB, FAM102A, TNRC6B, CCR7 up; GZMH down) with a
   held-out AUROC of 0.80 [0.56–0.98] on 19 patients, but permutation p = 0.079 (weak).
3. Scored once on four independent bulk cohorts (236 patients), the signature was at chance (0.50 [0.42–0.59]),
   and in Gide it was significantly worse than the published Ayers score.
4. Only LTB and CCR7 pointed the right way everywhere; a pre-registered LTB + CCR7 test on the untouched
   Riaz cohort gave 0.64 [0.42–0.83]: the right direction, but not significant (only 10 responders).
5. Models trained on bulk tumours themselves (leave-one-cohort-out) did no better than Ayers (LASSO 0.52,
   ridge 0.58 vs 0.58), so cohorts disagree with each other regardless of the model.
6. Conclusion: immune-cell *composition* signals found in sorted cells do not transfer directly to bulk tumour
   RNA-seq; the memory-like (LTB/CCR7) axis is the one part worth testing in larger cohorts.

## 2. Files you will use

| What | File | Use in report |
|---|---|---|
| Cell-type map | `results/figures/fig1c_umap_cell_states.png` | Fig 1 |
| Cell states by response | `results/figures/fig2_state_proportions_by_response.png`, `tables/state_association_pre.tsv` | Fig 2 / Table 1 |
| Model evaluation (CV) | `fig4_loocv_evaluation.png`, `tables/loocv_metrics.tsv` | Fig 3 |
| Calibration | `fig4c_calibration.png`, `tables/calibration.tsv` | Supplement |
| Signature genes × cell states | `fig6_signature_cell_states.png`, `tables/signature_cell_states.tsv` | Interpretation |
| External ROC curves | `fig7_external_roc.png` | Fig 4 |
| External forest plot | `fig8_external_forest.png`, `tables/external_metrics.tsv` | Fig 4 / Table 2 (main result) |
| Survival | `fig9_external_survival.png`, `tables/external_survival.tsv` | Supplement |
| Single genes (exploratory) | `tables/external_gene_diagnostics.tsv` | Discussion |
| Pre-registered Riaz test | `fig10_riaz_prereg.png`, `tables/riaz_prereg_*.tsv`, `docs/PREREG_RIAZ.md` | Fig 5 |
| Clinical cutoff + age subgroups | `fig12_operating_point.png`, `tables/operating_point.tsv`, `tables/age_subgroups.tsv` | Results / Supplement |
| Leave-one-cohort-out | `fig11_loco.png`, `tables/loco_metrics.tsv`, `loco_genes.tsv`, `docs/PREREG_LOCO.md` | Fig 6 |
| Clean presentation versions of all of the above | `results/figures/presentation/P1-P8` | Slides |

## 3. What is validated vs optimistic vs exploratory

| Claim | Status | Safe wording |
|---|---|---|
| Memory-like vs exhausted CD8 differs by response | Reproduction, FDR-controlled | "replicates" |
| 5-gene signature AUROC 0.80 | Cross-validated on 19 patients; optimistic | "internal, held-out estimate" |
| Signature fails in bulk | Primary external test, 4 cohorts | "no evidence of transfer" |
| LTB/CCR7 consistent | Exploratory, chosen after seeing data | "post-hoc observation" |
| Riaz LTB+CCR7 0.64 | Pre-registered, not significant | "directionally consistent, not confirmed" |
| Riaz ipi-progressed 0.82, survival HR 0.65 | Secondary, tiny n | mention only with caveats; never headline |
| Bulk LOCO models ≈ Ayers | Planned before running, held-out by cohort | "no better than the published score" |

Do **not** write "predicts response", "validated biomarker" or "LTB/CCR7 is a biomarker".

## 4. Interpretation hooks (where your section adds value)

1. **Composition vs infiltration.** Discovery is CD45+ sorted cells, so genes measure *which kind* of immune
   cell is present. Bulk tumour genes mostly measure *how many* immune cells there are. Ayers/CD8A capture
   the second; our signature captured the first. Consider proposing deconvolution (e.g. CIBERSORTx) as the fix.
2. **GZMH flip.** Down in responders inside the immune compartment (effector/exhausted), up in responders in
   bulk tumour (more T cells overall) — same gene, opposite meaning by context.
3. **Why LTB/CCR7 survive — and your own answer.** Both mark naive/central-memory and TCF7+ progenitor-like
   T cells and tertiary lymphoid structures (B cells were also enriched in responders, q = 0.047). Your
   state-abundance analysis shows that in bulk their score mostly tracks T-cell abundance and adds nothing
   beyond it, which directly supports hook 1. This is probably the strongest single interpretive result.
4. **Heterogeneity.** Ayers itself is 0.84 in Gide but ~0.5 in Hugo and Liu: response prediction depends on
   cohort, prior ipilimumab, biopsy site and response definition.
5. **What the bulk LASSO picked.** Melanocyte-lineage (DCT, BIRC7) and stromal (COL11A1, MMP9) genes, i.e.
   tumour composition rather than immunity — a sign it learned cohort differences, not response biology.
6. **Age.** The signature points the wrong way in patients ≥ 65 (AUROC 0.28 [0.10–0.50], Hugo + Gide only) while
   Ayers is stable. Possible link: naive/memory T-cell markers (LTB, CCR7) decline with age, so they may track
   age as much as response. Descriptive, 31 patients; frame as a hypothesis.
7. **Clinical cutoff.** Set for ≥ 90% sensitivity on discovery, it kept only 67% of responders in new cohorts;
   19 patients can't set a clinical threshold. Good material for "what would be needed before patient use".
8. **Clinical framing.** No operating point is usable (sens ≈ spec ≈ 0.5 at the median); what would be needed
   before clinical use: larger single-cell discovery, purity/deconvolution adjustment, prospective cohort.

## 5. Course-checklist items already covered (cite in Methods)

Patient-level splits (leave-one-patient-out), nested CV, frozen model, external multi-cohort validation,
bootstrap CIs, paired comparison to a named baseline, FDR, AUROC + AUPRC, sensitivity/specificity/PPV/NPV
at a stated threshold, calibration, subgroups (sex, prior therapy), survival, leakage audit (independent
review: no leakage), pre-registration with git timestamps, synthetic-data test, AI-tool log (`docs/ai_tools.md`).
