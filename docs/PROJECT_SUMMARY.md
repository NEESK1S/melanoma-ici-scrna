# Project summary and presentation guide (plain English)

## 1. The project in one paragraph

Immunotherapy (checkpoint inhibitors) works for only about half of patients with advanced melanoma, and
doctors can't tell in advance who will respond. We used single-cell RNA-seq of immune cells from tumour
biopsies taken *before* treatment to find which immune cells differ between responders and
non-responders. We then compressed that difference into a 5-gene test that could, in principle, be run on
ordinary bulk tumour RNA-seq, and tested it on four independent patient groups (236 patients). The
biology reproduced, but the gene test did not work on new patients. Further tests showed why: patient
groups from different hospitals differ so much that even models trained directly on bulk tumours don't
carry over from one group to another.

## 2. What we did, step by step

| # | Step | In plain words | Outcome |
|---|---|---|---|
| 1 | Clean and organise single cells | 16,291 immune cells from 48 biopsies; quality control; remove biopsy-to-biopsy technical noise (Harmony) | 11 immune cell types identified from marker genes |
| 2 | Compare responders vs non-responders | One number per patient (not per cell), 19 pretreatment biopsies | Responders have more memory-like CD8 T cells (77% vs 38%) and fewer exhausted ones — matches the original paper |
| 3 | Build a model | LASSO logistic regression picks a small set of genes; tested on patients left out one at a time | 5 genes (LTB, CCR7, FAM102A, TNRC6B up; GZMH down); AUROC 0.80, but p = 0.079 |
| 4 | Freeze it | Gene list locked on 12 Nov; never changed afterwards | Prevents tuning to the test data |
| 5 | Test on 4 new cohorts | Hugo, Riaz, Gide, Liu: bulk tumour RNA-seq, 236 patients | AUROC 0.50 overall = coin flip; published Ayers score 0.58 |
| 6 | Look at single genes (exploratory) | Which of the 5 genes still point the right way? | Only LTB and CCR7 do, in all four cohorts |
| 7 | Pre-registered test | Wrote the LTB + CCR7 idea into the repo *before* scoring the last cohort (Riaz) | 0.64 — right direction, not significant (only 10 responders) |
| 8 | Leave-one-cohort-out | Train on 3 bulk cohorts, test on the 4th, rotate | Bulk-trained models (0.52–0.58) no better than Ayers (0.58) |

## 3. What the numbers mean

- **AUROC** = the chance that a random responder scores higher than a random non-responder.
  0.5 is a coin flip, 1.0 is perfect, and 0.7+ is usually considered useful.
- **95% CI** = the plausible range. If it includes 0.5, we can't rule out "no signal".
- **Permutation p** = how often shuffled (meaningless) labels give an AUROC this high. 0.079 means about
  8% of the time, so our internal result was borderline.
- **Pre-registered** = we wrote the hypothesis and the pass/fail rule into git *before* looking at the data,
  so nobody can say we moved the goalposts.

## 4. Why it didn't transfer (the key interpretation)

1. **Different questions in different data.** Our discovery data contains only immune cells, so the genes
   measure *what kind* of immune cell is present. Bulk tumour RNA mostly measures *how many* immune cells
   there are. GZMH shows this clearly: low in responders among immune cells, but high in responders in
   whole tumours (more T cells overall).
2. **Too few discovery patients.** 19 patients is enough to see the biology, not enough to build a robust
   predictor.
3. **Cohorts disagree.** Ayers works well in Gide (0.84) and barely at all in Hugo (0.47) and Liu (0.54).
   Our leave-one-cohort-out models also failed, so this is a field-wide difficulty, not a bug in our model.
   Different drugs, prior ipilimumab, biopsy sites and sequencing platforms all play a part.
4. **What survives, and what it really measures.** LTB and CCR7 point the right way everywhere, but Ivy's
   follow-up (`docs/bulk_validation_extensions/`) shows that in bulk tumours their score mostly tracks *how many* T cells are
   present (correlation with a CD3D/CD3E T-cell proxy ρ = 0.66–0.93) and adds no consistent predictive value
   once T-cell abundance is accounted for. So the single-cell "memory-like" signal does not survive as an
   independent bulk signal: in bulk it collapses into T-cell infiltration, which Ayers and CD8A already capture.
5. **Within vs across cohorts (Ivy).** Models trained and tested *inside* one cohort did not consistently beat
   cross-cohort models (e.g. Gide 0.78 vs 0.63, Riaz 0.40 vs 0.61), so we can't blame the failure on batch
   effects alone; small cohorts make every estimate noisy.

## 5. Presentation outline (about 10–12 minutes; confirm the slot length and format with the TAs)

| Slide | Title (one takeaway) | Figure | Talking points |
|---|---|---|---|
| 1 | Half of melanoma patients don't benefit from immunotherapy | — | Burden; PD-L1/TMB predict modestly; a pretreatment test would spare toxicity and cost |
| 2 | Discover in single cells, test once in bulk tumours | `P1_study_design` | Why single cell (which cells), why bulk (what clinics can run), why freeze before testing |
| 3 | 16,291 immune cells, labelled without using response | `P2_cell_states_umap` | Harmony per biopsy; marker-gated labels; labels never see the outcome → no leakage |
| 4 | Responders have more memory-like, fewer exhausted CD8 T cells | `P3_key_cell_differences` | One value per patient; FDR q = 0.025; reproduces Sade-Feldman 2018 |
| 5 | A 5-gene model looks promising on patients it never saw | `P4_internal_validation` | Nested leave-one-patient-out; AUROC 0.80 but p = 0.079; TCF7 alone does as well → honest caveat |
| 6 | Tested once on 236 new patients: no transfer | `P5_external_validation` | Frozen, no refitting; 0.50 overall; Ayers 0.58; Gide shows the biggest gap |
| 7 | Only LTB and CCR7 hold their direction | `P6_gene_consistency` | Exploratory; GZMH flips (immune-only vs whole-tumour context) |
| 8 | A pre-registered test on the untouched cohort | `P7_riaz_preregistered_test` | Written into git before scoring; 0.64, not significant; 10 responders = low power |
| 9 | Even bulk-trained models don't transfer between cohorts | `P8_leave_one_cohort_out` | LASSO 0.52 / ridge 0.58 ≈ Ayers; LASSO picked tumour and stroma genes → learned cohort differences |
| 9b | The surviving genes mostly measure T-cell abundance | `docs/bulk_validation_extensions/figures/state_abundance.png` | Ivy's analysis: ρ = 0.66–0.93 with a T-cell proxy; no added value beyond abundance → composition signal collapses into infiltration in bulk |
| 10 | What we learned and what would come next | — | Biology reproduces; composition ≠ infiltration; next: deconvolution (CIBERSORTx), larger single-cell cohorts, harmonised response definitions, prospective cohort |

**Opening line:** "We asked whether immune cells seen in single-cell data can predict who responds to
immunotherapy, and whether that survives the move to the kind of test a hospital could actually run."

**Closing line:** "The biology is real and reproducible, but turning it into a portable test needs more than
a better model: it needs larger discovery data and cohorts that measure response the same way."

## 6. Likely questions and short answers

| Question | Answer |
|---|---|
| Why not just tune the model until it works? | We'd be fitting to the test cohorts; that's leakage and would make the result meaningless. We tried a different architecture (ridge) in a held-out design, and it didn't help. |
| Is a negative result a failure? | No. It shows that a commonly assumed route (single-cell discovery → bulk biomarker) breaks down, and we show why. |
| Why AUROC and not accuracy? | Response rates differ (20–54%), so accuracy depends on the cohort's prevalence; AUROC doesn't. We also report AUPRC and sensitivity/specificity. |
| Why rank scores? | The cohorts use different units (FPKM, TPM, counts). Ranking genes within each sample makes them comparable without cross-cohort normalisation. |
| Did you check calibration? | Yes, on the discovery model: Brier 0.18 vs 0.25 baseline, over-confident at the extremes. Bulk scores are ranks, so calibration doesn't apply there. |
| Could batch effects explain it? | Within single cells we used Harmony. Between bulk cohorts, rank scores remove scale differences, but not biological or clinical differences, which is exactly what leave-one-cohort-out exposes. |
| Why did TCF7 beat your signature internally? | On 19 patients one strong gene can win by chance; it also didn't transfer (0.31–0.66). We report it rather than hide it. |
| What about sex, age or prior treatment? | Sex and prior-ipilimumab subgroups show nothing. Age (Hugo + Gide only): the signature points the wrong way in patients ≥ 65 (0.28 [0.10–0.50]) while Ayers is stable, possibly because LTB/CCR7 fall with age. Ancestry isn't recorded. |
| What cutoff would you use clinically? | One that keeps ≥ 90% of responders on therapy, fixed on discovery. In new cohorts it kept only 67% and flagged a third of patients, 40% of them true responders, so not usable. |

## 7. Who did what (draft for the contributions statement; edit before submitting)

- **Jimmy:** data acquisition and harmonisation, single-cell pipeline, model building and evaluation,
  external validation, pre-registered tests, leave-one-cohort-out analysis, repository.
- **Ivy:** interpretation and discussion, clinical framing, literature context, report and figure design.
- **AI tools:** Claude (Anthropic) for code, documentation drafts and figures, reviewed and run by the team
  (`docs/ai_tools.md`).
