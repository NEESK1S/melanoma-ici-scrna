# Handoff: modelling done → interpretation (Jimmy → Ivy)

Everything below is final, frozen on 2026-11-16 and reproducible with `python scripts/run_all.py --from 1`.
Read `docs/STEP4_RESULTS.md` (model) and `docs/STEP7_RESULTS.md` (validation) for full numbers.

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
3. **Why LTB/CCR7 survive.** Both mark naive/central-memory and TCF7+ progenitor-like T cells and tertiary
   lymphoid structures (B cells were also enriched in responders, q = 0.047). Link to the TLS literature.
4. **Heterogeneity.** Ayers itself is 0.84 in Gide but ~0.5 in Hugo and Liu: response prediction depends on
   cohort, prior ipilimumab, biopsy site and response definition.
5. **What the bulk LASSO picked.** Melanocyte-lineage (DCT, BIRC7) and stromal (COL11A1, MMP9) genes, i.e.
   tumour composition rather than immunity — a sign it learned cohort differences, not response biology.
6. **Clinical framing.** No operating point is usable (sens ≈ spec ≈ 0.5 at the median); what would be needed
   before clinical use: larger single-cell discovery, purity/deconvolution adjustment, prospective cohort.

## 5. Course-checklist items already covered (cite in Methods)

Patient-level splits (leave-one-patient-out), nested CV, frozen model, external multi-cohort validation,
bootstrap CIs, paired comparison to a named baseline, FDR, AUROC + AUPRC, sensitivity/specificity/PPV/NPV
at a stated threshold, calibration, subgroups (sex, prior therapy), survival, leakage audit (independent
review: no leakage), pre-registration with git timestamps, synthetic-data test, AI-tool log (`docs/ai_tools.md`).
