# Predicting anti-PD-1 response in melanoma from pretreatment tumour RNA-seq

**02-718 Computational Medicine, Fall 2026 · Group 8**
Po-Kuan (Jimmy) Lee (jimmylee) · Ziyi (Ivy) Huang (ziyihuan)

> **Questions.** (1) Which feature-selection method, and how many genes, give the best classifier of
> response within one bulk RNA-seq cohort? (2) Does the frozen signature predict response in
> independent cohorts? (3) Which immune cell types express the signature genes?

![Study design](results/figures/fig15_design_bulk_discovery.png)

**Current report:** [`docs/final_report/Final_Report_Third_Draft.pdf`](docs/final_report/Final_Report_Third_Draft.pdf)
(due 12/14). Reviewer guide: [`docs/HANDOFF_FOR_IVY.md`](docs/HANDOFF_FOR_IVY.md).

> **Design change on 2026-12-11.** After the instructor's feedback the project was restructured:
> the largest bulk cohort (Liu) is now the **discovery** set, the other three bulk cohorts are the
> **validation** sets, and the single-cell data are used only for **exploratory** interpretation.
> The original design (single-cell discovery, 5-gene LASSO signature) is kept below under
> [Earlier analyses](#earlier-analyses-kept-for-the-record) and is no longer the main result.

## Result in four lines

1. **Eight methods, twenty sizes, no clear winner.** In Liu (118 patients), 160 combinations of
   feature-selection method and gene-list size gave cross-validated accuracy 0.52–0.62.
2. **Chosen model: Spearman correlation filter, 5 genes** (CDON, UNC80, RIMS2, MYRF, ATPIF1):
   accuracy 0.61, sensitivity 0.53, specificity 0.66, AUROC 0.63 in cross-validation.
3. **Weak, inconsistent transfer.** Frozen and applied to Hugo, Riaz and Gide (118 patients):
   accuracy **0.55**, sensitivity 0.51, specificity 0.57, AUROC 0.57. Riaz and Gide reach 0.61
   (confidence intervals include 0.5); Hugo is below chance (0.35).
4. **The signature is mostly not an immune signal.** Four of the five genes are detected in at most
   2% of cells of any immune cell type in single-cell data. The T-cell-state difference that is clear
   in single cells (memory-like CD8 share 77% vs 38%) is weak in bulk (AUROC 0.58 [0.49–0.66]).

![Method comparison and validation](results/figures/fig14_bulk_discovery_validation.png)

## Why this project

- **Clinical need.** Anti-PD-1 is first-line for advanced melanoma, but only about 40% of patients
  respond to it as a single agent, and PD-L1 and tumour mutational burden predict response only
  modestly. Non-responders spend months on costly treatment with a risk of side effects.
- **Why bulk for discovery and validation.** Bulk RNA-seq of a biopsy is what a hospital can run,
  and using the same data type for discovery and validation makes the test like-for-like.
- **Why single cell as exploratory.** It is the only data that shows which cell type expresses a
  gene, so it explains what a bulk signature is measuring.
- **Course fit.** Biomarker discovery by feature selection (Lectures 9–14, Homework 3) and
  predictive modelling with independent validation.

## Results

### Discovery: best gene-list size per method (Liu, cross-validated)

| Family | Method | Genes | Accuracy | Sensitivity | Specificity | AUROC | Stability |
|---|---|---|---|---|---|---|---|
| Embedded | Gradient boosted trees | 25 | 0.61 | 0.57 | 0.64 | 0.63 | 0.04 |
| Filter | ANOVA F (t-test) | 100 | 0.61 | 0.51 | 0.68 | 0.62 | 0.21 |
| **Filter** | **Spearman correlation** | **5** | **0.61** | **0.53** | **0.66** | **0.63** | **0.22** |
| Embedded | Elastic net | 35 | 0.60 | 0.52 | 0.66 | 0.61 | 0.18 |
| Wrapper | Recursive feature elimination | 95 | 0.61 | 0.50 | 0.68 | 0.62 | 0.14 |
| Embedded | L1 logistic regression | 25 | 0.59 | 0.51 | 0.64 | 0.58 | 0.13 |
| Embedded | Random forest | 60 | 0.59 | 0.47 | 0.67 | 0.57 | 0.09 |
| Filter | Mutual information | 35 | 0.58 | 0.51 | 0.63 | 0.57 | 0.05 |

Stability = mean Jaccard similarity of the gene lists chosen in different folds (1 = identical).
Gradient boosted trees had the highest balanced accuracy, but eleven combinations were within one
standard error of it; the pre-set rule takes the one with the fewest genes.
Source: `results/tables/bulkdisc_cv_summary.tsv`.

### Validation: frozen 5-gene model (95% bootstrap CI)

| Cohort (R / NR) | Accuracy | Sensitivity | Specificity | AUROC |
|---|---|---|---|---|
| Hugo (14 / 12) | 0.35 (0.19–0.54) | 0.36 (0.14–0.64) | 0.33 (0.08–0.58) | 0.41 (0.19–0.64) |
| Riaz (10 / 41) | 0.61 (0.47–0.75) | 0.50 (0.20–0.80) | 0.63 (0.49–0.78) | 0.53 (0.32–0.72) |
| Gide (19 / 22) | 0.61 (0.46–0.76) | 0.63 (0.42–0.84) | 0.59 (0.41–0.77) | 0.70 (0.52–0.85) |
| All three (43 / 75) | 0.55 | 0.51 | 0.57 | 0.57 |

Source: `results/tables/bulkdisc_validation.tsv`, `bulkdisc_chosen.json`.

### Exploratory: single-cell interpretation

- Four of the five signature genes are detected in ≤ 2% of cells of every immune cell type; only
  ATPIF1 is expressed by immune cells, where it points the opposite way from bulk.
- Of the top 100 genes of the same filter (99 measured), 61 are detected in < 10% of cells of every
  immune type; of the 38 expressed by immune cells, 15 agree in direction with bulk.
- Memory-like cells are 77% of CD8 T cells in responders vs 38% in non-responders (q = 0.025,
  19 patients). A bulk score built from the same nine marker genes gives a cohort-stratified AUROC
  of 0.58 [0.49–0.66] across the four bulk cohorts.

Sources: `bulkdisc_genes_singlecell_summary.tsv`, `bulkdisc_top100_singlecell_summary.tsv`,
`state_association_pre.tsv`, `aligned_metrics.tsv`.

## Data (all public, no access application)

| Cohort | Role | Assay, therapy | Patients used (R / NR) | Source |
|---|---|---|---|---|
| Liu 2019 | **Discovery** | Bulk RNA-seq; anti-PD-1 | 118 (47 / 71) | Nat Med 2019 supplementary tables S3–S4 |
| Hugo 2016 | Validation | Bulk RNA-seq; anti-PD-1 | 26 (14 / 12) | [GEO GSE78220](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE78220) |
| Riaz 2017 | Validation | Bulk RNA-seq; nivolumab | 51 (10 / 41) | [GEO GSE91061](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE91061), [authors' repo](https://github.com/riazn/bms038_analysis) |
| Gide 2019 | Validation | Bulk RNA-seq; anti-PD-1 monotherapy | 41 (19 / 22) | [PRJEB23709](https://www.ebi.ac.uk/ena/browser/view/PRJEB23709) (authors' processed counts + Table S1) |
| Sade-Feldman 2018 | Exploratory | scRNA-seq of 16,291 CD45+ cells; anti-PD-1 / CTLA-4 | 19 pretreatment (9 / 10) | [GEO GSE120575](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120575) |

Responder = CR/PR, non-responder = SD/PD, pretreatment samples only, one row per patient. Raw and
processed data are git-ignored; place downloaded files in `data/raw/<cohort>/` unchanged (see
`config/config.yaml` for file names).

## Method in brief

1. **Preprocessing.** Genes measured in all four bulk cohorts (16,517); the 5,000 most variable in
   Liu (no labels used); each cohort standardised gene by gene with its own samples.
2. **Eight feature-selection methods in three families.** Filters: ANOVA F, mutual information,
   Spearman correlation. Wrapper: recursive feature elimination with logistic regression. Embedded:
   L1 logistic regression, elastic net, random forest, gradient boosted trees.
3. **Twenty gene-list sizes** (5 to 100 in steps of 5), so 160 combinations.
4. **Same classifier for all:** L2 logistic regression with balanced class weights, threshold 0.5.
5. **Scoring in Liu only:** repeated stratified 5-fold cross-validation (10 repeats); gene selection
   redone inside every training fold; accuracy, sensitivity, specificity, AUROC, stability.
6. **Selection rule, committed before the results:** highest mean balanced accuracy; among
   combinations within one standard error, the fewest genes.
7. **Freeze and validate:** refit on all of Liu, then apply unchanged to Hugo, Riaz and Gide.
8. **Exploratory:** where the signature genes are expressed among single-cell immune cell states.

## Pipeline

| Step | Script | What it does | Status |
|---|---|---|---|
| 0 | `00_download.py` | Fetch public files (or place them manually) | Used |
| 1–2 | `01_sc_qc_integrate.py`, `02_sc_annotate.py` | Single-cell QC, PCA, Harmony, Leiden, marker-based cell-state labels | Used (exploratory) |
| 3 | `03_association.py` | Cell-state proportions, responders vs non-responders | Used (exploratory) |
| 6 | `06_bulk_harmonize.py` | Four bulk cohorts → pretreatment, one row per patient, common labels | Used |
| 11 | `11_celltype_aligned_validation.py` | CD8 state-marker score and deconvolution in bulk | Used (exploratory) |
| **12** | **`12_bulk_discovery_feature_selection.py`** | **Liu discovery: 8 methods × 20 sizes, selection, freeze, validation** | **Main analysis** |
| 13 | `13_singlecell_exploratory.py` | Signature genes by immune cell state | Used (exploratory) |
| – | `build_report_layout.py` | Lays out the exported report as Word/PDF | Report |
| 12 (v1) | `12_v1_bulk_discovery_five_methods.py` | First version of step 12 (5 methods, 5 sizes) | Kept for the record |
| 4, 7–10 | `04_*.py`, `07_*.py`, `08_riaz_prereg.py`, `09_loco_bulk.py`, `10_presentation_figures.py` | Original design: single-cell-derived signature and its validation | Earlier analyses |

Run the main analysis after steps 0–2 and 6: `python scripts/12_bulk_discovery_feature_selection.py`
(about 4 minutes), then `python scripts/13_singlecell_exploratory.py`.

## Rigor safeguards

- **Discovery only.** Every modelling choice (method, gene count, genes, weights, threshold) was
  made in Liu; the validation cohorts were used only to test the frozen model.
- **No selection bias.** Gene selection is repeated inside every cross-validation training fold.
- **Rule before results.** The selection rule and each analysis plan were committed and pushed
  before the corresponding run (`git log -- scripts/12_bulk_discovery_feature_selection.py`).
- **Uncertainty.** Class-stratified bootstrap confidence intervals (2,000 resamples) in validation.
- **Reproducible.** Fixed random seed (718), seeded solvers.
- **Disclosed limitation.** The validation cohorts were not untouched: they were examined in the
  earlier analyses below, and they were used to test two frozen models (step 12 v1, then v2 after the
  method list was aligned with the course material). v1 chose a 100-gene t-test filter with
  validation accuracy 0.48; its outputs are in `results/tables/v1_bulkdisc_*`.

## Earlier analyses (kept for the record)

The original design used the single-cell cohort for discovery. These results are not in the
current report but remain reproducible.

| Analysis | Patients | Result |
|---|---|---|
| 5-gene L1-logistic signature from single-cell pseudobulk, nested leave-one-patient-out CV (step 4) | 19 | AUROC 0.80 [0.56–0.98], permutation p = 0.079 |
| That signature on Hugo / Riaz / Gide / Liu (step 7) | 236 | 0.58 / 0.53 / 0.44 / 0.51; combined 0.50 [0.42–0.59]; Ayers-gene score 0.58 |
| Pre-registered LTB + CCR7 on Riaz (step 8) | 51 | 0.64 [0.42–0.83], criterion not met |
| Leave-one-cohort-out bulk models (step 9) | 236 | L1 0.52 [0.49–0.54], L2 0.58 [0.50–0.66] |
| State score vs T-cell abundance; within- vs cross-cohort (Ivy) | 236 | LTB/CCR7 score tracks CD3D/CD3E (ρ = 0.66–0.93), no added value |

Write-ups: [`docs/STEP4_RESULTS.md`](docs/STEP4_RESULTS.md), [`docs/STEP7_RESULTS.md`](docs/STEP7_RESULTS.md),
[`docs/bulk_validation_extensions/`](docs/bulk_validation_extensions/README.md),
[`docs/PROJECT_SUMMARY.md`](docs/PROJECT_SUMMARY.md) (presentation of Dec 1). Figures: `results/figures/presentation/`.

## Quick start

```bash
conda env create -f envs/environment.yml
conda activate melanoma-ici
python scripts/run_all.py --single-cell-only          # steps 1-3 (single-cell)
python scripts/06_bulk_harmonize.py                   # bulk cohorts
python scripts/12_bulk_discovery_feature_selection.py # main analysis
python scripts/13_singlecell_exploratory.py           # exploratory
```

All paths, gene sets and the random seed live in `config/config.yaml`; the settings of step 12 are
at the top of its script.

## Repository layout

```
config/config.yaml        paths, seed, cohorts, marker genes
envs/environment.yml      conda environment
scripts/                  numbered steps + shared helpers
results/tables/           every number in the report (bulkdisc_* = current; v1_bulkdisc_* = first version)
results/figures/          fig14, fig15 = report figures; fig1-fig13 and presentation/ = earlier analyses
docs/final_report/        report drafts (Third Draft is current)
docs/                     handoff, earlier write-ups, pre-registrations, AI-tool log
data/                     raw/ and processed/ (git-ignored)
```

## AI tool use

Code, documentation drafts and figures were produced with help from Claude (Anthropic) and
reviewed and run by the team; details in [`docs/ai_tools.md`](docs/ai_tools.md), as the course requires.
