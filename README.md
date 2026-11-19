# Single-cell immune states and immunotherapy response in melanoma

**02-718 Computational Medicine, Fall 2026 · Group 8**
Po-Kuan (Jimmy) Lee (jimmylee) · Ziyi (Ivy) Huang (ziyihuan)

> **Question.** Do pretreatment immune-cell states, measured by single-cell RNA-seq, predict
> checkpoint-inhibitor response in melanoma, and does that signal survive the move to the bulk
> tumour RNA-seq a hospital could actually run?

![Study design](results/figures/presentation/P1_study_design.png)

## Result in four lines

1. **Biology reproduces.** Responders start treatment with more memory-like and fewer exhausted CD8
   T cells (FDR q = 0.025), as Sade-Feldman et al. (2018) reported.
2. **The model works internally.** A 5-gene LASSO signature reaches held-out AUROC 0.80 [0.56–0.98]
   on 19 patients, but only borderline above chance (permutation p = 0.079).
3. **It does not transfer.** Scored once, unchanged, on four bulk cohorts (236 patients): AUROC
   **0.50 [0.42–0.59]**. A pre-registered LTB + CCR7 follow-up on the untouched Riaz cohort pointed the
   right way (0.64 [0.42–0.83]) but missed its success criterion.
4. **Cohorts don't agree with each other.** Even models trained on bulk tumours (LASSO 0.52, ridge
   0.58) do no better than the published Ayers score (0.58) when tested on a cohort they never saw.

Plain-English summary and presentation outline: [`docs/PROJECT_SUMMARY.md`](docs/PROJECT_SUMMARY.md).

## Why this project

- **Clinical need.** Checkpoint inhibitors are first-line for advanced melanoma, but about half of
  patients don't respond, and PD-L1 and tumour mutational burden predict response only modestly.
  Non-responders spend months on costly, toxic treatment before switching.
- **Why single cell.** Bulk RNA-seq averages every cell together; single-cell data shows *which*
  immune cell states differ between responders and non-responders.
- **Why compress to a bulk signature.** Clinics don't run single-cell assays, but bulk RNA-seq of a
  biopsy is feasible, so the useful end product is a short gene panel measured before treatment.
- **Course fit.** Precision medicine in the course's sense (subpopulations that differ in treatment
  response), using the biomarker-discovery and predictive-modelling modules, with external validation.

## Results

| Analysis | Patients | AUROC [95% CI] | Read as |
|---|---|---|---|
| Cell states, responders vs non-responders (step 3) | 19 | memory-like share 77% vs 38%, q = 0.025 | Reproduction |
| Signature, nested leave-one-patient-out CV (step 4) | 19 | 0.80 [0.56–0.98], permutation p = 0.079 | Optimistic internal estimate |
| Signature on Hugo / Riaz / Gide / Liu (step 7) | 26 / 51 / 41 / 118 | 0.58 / 0.53 / 0.44 / 0.50 | No transfer |
| Signature, all four, cohort-stratified (step 7) | 236 | **0.50 [0.42–0.59]**; Ayers 0.58, CD8A 0.55 | Primary external result |
| Pre-registered LTB + CCR7 on Riaz (step 8) | 51 | 0.64 [0.42–0.83] | Not confirmed (needed CI > 0.5) |
| Leave-one-cohort-out bulk model (step 9) | 236 | LASSO 0.52 [0.49–0.54], ridge 0.58 [0.50–0.66] | No better than Ayers |
| Clinical cutoff (≥ 90% sensitivity, fixed on discovery) | 236 | sensitivity 0.67, specificity 0.34 | Not clinically usable |
| Age ≥ 65 vs < 65 (Hugo + Gide) | 67 | 0.28 [0.10–0.50] vs 0.60 [0.41–0.79] | Fails in older patients (descriptive) |

<table>
<tr>
<td><img src="results/figures/presentation/P3_key_cell_differences.png" alt="Cell-state differences"></td>
</tr>
<tr>
<td><img src="results/figures/presentation/P5_external_validation.png" alt="External validation"></td>
</tr>
<tr>
<td><img src="results/figures/presentation/P8_leave_one_cohort_out.png" alt="Leave-one-cohort-out"></td>
</tr>
</table>

All presentation figures: [`results/figures/presentation/`](results/figures/presentation/).
Full write-ups: [`docs/STEP4_RESULTS.md`](docs/STEP4_RESULTS.md) (model) and
[`docs/STEP7_RESULTS.md`](docs/STEP7_RESULTS.md) (validation, pre-registered test, leave-one-cohort-out).

### State score and T-cell abundance

The LTB/CCR7 state score correlated with the CD3D/CD3E abundance proxy across cohorts (Spearman ρ = 0.66–0.93).
Adding the state score to an abundance-only model improved AUROC in two cohorts and reduced it in two;
all paired difference intervals included zero. These expression proxies do not measure cell fractions.

![State–abundance overlap and incremental prediction](docs/bulk_validation_extensions/figures/state_abundance.png)

### Within-cohort and cross-cohort prediction

Repeated nested validation used the same patients, shared genes and model families as Step 9.
Gide's internal LASSO AUROC was 0.782 versus 0.627 across cohorts, with a paired difference interval
including zero. Riaz showed the reverse pattern (0.396 versus 0.612). Internal validation did not
consistently outperform cross-cohort validation. Training sizes, tuning designs and prediction
averaging differed, so these gaps do not isolate a batch effect.

![Within-cohort and cross-cohort discrimination](docs/bulk_validation_extensions/figures/within_cross.png)

*These comparisons are retrospective and exploratory. Error bars are pointwise 95% patient-bootstrap
intervals conditional on saved predictions and exclude full retraining uncertainty.
[State–abundance and cohort transfer results](docs/bulk_validation_extensions/README.md) · [Reproduce both analyses](docs/bulk_validation_extensions/REPRODUCE.md).*

## Data (all public, no access application)

| Cohort | Role | Assay, therapy | Patients used (R / NR) | Source |
|---|---|---|---|---|
| Sade-Feldman 2018 | Discovery | scRNA-seq of CD45+ cells; anti-PD-1 / CTLA-4 | 19 pretreatment biopsies (9 / 10) | [GEO GSE120575](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120575) |
| Hugo 2016 | Validation | Bulk RNA-seq; anti-PD-1 | 26 (14 / 12) | [GEO GSE78220](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE78220) |
| Riaz 2017 | Validation, pre-registered test | Bulk RNA-seq; nivolumab | 51 (10 / 41) | [GEO GSE91061](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE91061), [authors' repo](https://github.com/riazn/bms038_analysis) |
| Gide 2019 | Validation | Bulk RNA-seq; anti-PD-1 monotherapy | 41 (19 / 22) | [PRJEB23709](https://www.ebi.ac.uk/ena/browser/view/PRJEB23709) (authors' processed counts + Table S1) |
| Liu 2019 | Validation | Bulk RNA-seq; anti-PD-1 | 118 (47 / 71) | Nat Med 2019 supplementary tables S3–S4 |

Responder = CR/PR, non-responder = SD/PD, pretreatment samples only, one row per patient; fixed
before any cohort was scored. Raw and processed data are git-ignored; place downloaded files in
`data/raw/<cohort>/` unchanged (see `config/config.yaml` for file names).

## Pipeline

| Step | Script | What it does |
|---|---|---|
| 0 | `00_download.py` | Fetch public files (or place them manually) |
| 1 | `01_sc_qc_integrate.py` | QC, log-variance HVGs, PCA, Harmony (per biopsy), UMAP, Leiden |
| 2 | `02_sc_annotate.py` | Gated cell-state labels from markers only (CD3 → T; FOXP3 → Treg; CD8A vs CD4; memory-like vs exhausted) |
| 3 | `03_association.py`, `03b_prespecified_auroc.py` | Patient-level cell-state tests (Mann–Whitney, BH-FDR); pre-specified scores |
| 4 | `04_signature.py`, `04b_sensitivity_C.py`, `04c_calibration.py` | LASSO logistic, nested leave-one-patient-out CV, stability selection, permutation test, calibration; **freeze** |
| 6 | `06_bulk_harmonize.py` | Four bulk cohorts → pretreatment, one row per patient, common labels |
| 7 | `07_score_evaluate.py`, `07b_exploratory_gene_diagnostics.py`, `07c_threshold_and_age.py` | Score frozen signature once; AUROC/AUPRC, bootstrap CIs, paired difference vs baselines, survival, subgroups; clinical cutoff; age |
| 8 | `08_riaz_prereg.py` | Single pre-registered test ([`PREREG_RIAZ.md`](docs/PREREG_RIAZ.md)) |
| 9 | `09_loco_bulk.py` | Leave-one-cohort-out bulk models ([`PREREG_LOCO.md`](docs/PREREG_LOCO.md)) |
| 10 | `10_presentation_figures.py` | Presentation/report figures from saved tables |

(Step 5, re-quantifying Gide from raw FASTQ, was dropped: the authors' processed counts are used.)

## Rigor safeguards

- **No patient leakage.** One value per biopsy for every test; leave-one-*patient*-out CV with the
  gene filter, scaling and C choice redone inside every fold.
- **Labels never touch annotation.** Cell states are assigned from markers before response is used.
- **Frozen before testing.** Signature fixed on 12 Nov (`signature_meta.json` records the commit);
  validation cohorts never refit.
- **Pre-registration with git timestamps.** Each follow-up hypothesis and its script were committed
  before the data were scored (`git log -- docs/PREREG_*.md scripts/08_* scripts/09_*`).
- **Uncertainty everywhere.** Class-stratified bootstrap CIs (2,000 resamples), paired CIs for
  differences, permutation test, FDR for multiple testing.
- **Platform-robust scoring.** Within-sample rank scores, so FPKM, TPM and counts are comparable.
- **Independent review.** Steps 4 and 6–7 were re-derived by a separate reviewer; no leakage found.

## Quick start

```bash
conda env create -f envs/environment.yml
conda activate melanoma-ici
python scripts/run_all.py            # all steps (~1 h, ~8 GB RAM)
python scripts/run_all.py --from 1   # skip the download
snakemake --cores 4                  # alternative
python tests/run_fixture_test.py     # synthetic data test (~1 min): recovers a planted signal
```

All parameters, paths, gene sets and the random seed (718) live in `config/config.yaml`.

## Repository layout

```
config/config.yaml        paths, seed, cohorts, markers, baselines, pre-registered settings
envs/environment.yml      conda environment
scripts/                  numbered steps 00-10 + shared helpers (common.py, signature_core.py)
tests/                    synthetic fixture + end-to-end test
results/tables/           every number in the report
results/figures/          analysis figures (fig1-fig11) and presentation/ (P1-P8)
docs/                     results write-ups, pre-registrations, summary, handoff, AI-tool log
data/                     raw/ and processed/ (git-ignored)
```

## AI tool use

Code, documentation drafts and figures were produced with help from Claude (Anthropic) and
reviewed and run by the team; details in [`docs/ai_tools.md`](docs/ai_tools.md), as the course requires.
