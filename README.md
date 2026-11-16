# Single-cell immune states predicting immunotherapy response in melanoma

**02-718 Computational Medicine, Fall 2026 · Group 8**
Po-Kuan (Jimmy) Lee (jimmylee), Ziyi (Ivy) Huang (ziyihuan)

**Question.** Do pretreatment immune-cell states, measured by single-cell RNA-seq, predict
checkpoint-inhibitor response in melanoma better than the Ayers T-cell-inflamed score?

We discover response-associated immune states in scRNA-seq (Sade-Feldman 2018, GSE120575),
compress them into a frozen 5–20-gene signature, and test it once on four independent bulk
RNA-seq cohorts (Hugo, Riaz, Gide, Liu) against the Ayers profile, CD8A and TCF7.

## Project status (Nov 16, 2026)

Modelling and validation (steps 0–8) are complete and frozen. **Headline:** the single-cell signature
reproduces the published biology and scores AUROC 0.80 in cross-validation, but shows **no evidence of
transfer** to four bulk cohorts (0.50 [0.42–0.59], 236 patients). A pre-registered LTB + CCR7 follow-up
on the untouched Riaz cohort pointed the right way (0.64 [0.42–0.83]) but was not significant.
Interpretation guide: [`docs/HANDOFF_FOR_IVY.md`](docs/HANDOFF_FOR_IVY.md).

### Why this project

- **Clinical need.** Checkpoint inhibitors are first-line therapy for advanced melanoma, but roughly half of
  patients don't respond, and current biomarkers (PD-L1, tumour mutational burden) predict response only modestly.
  Non-responders spend months on costly, toxic treatment before switching.
- **Why single-cell.** Bulk RNA-seq averages all cells together; single-cell data shows *which* immune cell
  states differ between responders and non-responders.
- **Why compress to a bulk signature.** Hospitals don't run single-cell assays routinely, but bulk RNA-seq of a
  biopsy is feasible, so the end product is a short gene panel a clinic could actually measure before treatment.
- **Course fit.** Precision medicine in the course's sense (patients who differ in treatment response), using
  the biomarker-discovery and predictive-modelling modules, with external validation as the test.
- **Feasible.** All data is public with no access application, so nothing blocks us before December.

### 1. Data

| Cohort | Role | What it is | Status |
|---|---|---|---|
| Sade-Feldman 2018 ([GSE120575](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120575)) | Discovery | scRNA-seq: 16,291 immune cells, 48 biopsies, 32 patients | Processed |
| Hugo 2016 ([GSE78220](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE78220)) | Validation | Bulk RNA-seq, anti-PD-1: 26 pretreatment patients | Scored |
| Riaz 2017 ([GSE91061](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE91061)) | Validation (pre-registered test) | Bulk RNA-seq, nivolumab: 51 patients | Scored |
| Gide 2019 (PRJEB23709, processed counts) | Validation | Bulk RNA-seq, anti-PD-1 monotherapy: 41 patients | Scored |
| Liu 2019 (Nat Med supplement) | Validation | Bulk RNA-seq, anti-PD-1: 118 patients | Scored |

The analysis uses the **19 pretreatment biopsies: 9 responders, 10 non-responders.**
Data-quality fixes (stray metadata rows, enriched-sort cells, CD8 T cells mislabelled as NK) are in
[`docs/CHECKIN.md`](docs/CHECKIN.md).

### 2. Code

The pipeline runs in one command (`python scripts/run_all.py`); each step is a separate script, and
`tests/run_fixture_test.py` checks the code finds a signal planted in fake data.

| Step | Script | Status |
|---|---|---|
| 0. Download public data | `scripts/00_download.py` | done (files placed manually; see note) |
| 1. QC, log-variance HVGs, PCA, Harmony, UMAP, Leiden | `scripts/01_sc_qc_integrate.py` | done |
| 2. Gated cell-state annotation (CD3 → T; FOXP3 → Treg; CD8A vs CD4; CD8 memory-like vs exhausted) | `scripts/02_sc_annotate.py` | done |
| 3. Patient-level association with response (pretreatment) | `scripts/03_association.py` | done |
| 3b. Pre-specified predictor AUROCs on the discovery set (no fitting) | `scripts/03b_prespecified_auroc.py` | done |
| 4. Signature: L1 logistic regression, nested leave-one-patient-out CV, permutation test | `scripts/04_signature.py` | done |
| 4b. Sensitivity: wider C grid | `scripts/04b_sensitivity_C.py` | done |
| 4c. Calibration of out-of-fold probabilities | `scripts/04c_calibration.py` | done |
| 5. Gide FASTQ → Salmon re-quantification | `05_bulk_quant.smk` | dropped (authors' processed counts used) |
| 6. Harmonize the four bulk cohorts (pretreatment, one row per patient, fixed R/NR rule) | `scripts/06_bulk_harmonize.py` | done |
| 7. Score the frozen signature once; AUROC/AUPRC, bootstrap CIs, paired difference vs baselines, survival | `scripts/07_score_evaluate.py` | done |
| 7b. Exploratory single-gene diagnostics | `scripts/07b_exploratory_gene_diagnostics.py` | done |
| 8. Pre-registered LTB + CCR7 test on Riaz ([`PREREG_RIAZ.md`](docs/PREREG_RIAZ.md)) | `scripts/08_riaz_prereg.py` | done |

### 3. Results

**Main result:** responders start treatment with more memory-like and fewer exhausted CD8 T cells.
This reproduces Sade-Feldman et al. (2018), which checks that the pipeline works.

| Pretreatment biopsies (one value each) | Responders | Non-responders | q (FDR) |
|---|---|---|---|
| Memory-like share of CD8 T cells | 77% | 38% | 0.025 |
| Exhausted CD8 T cells, % of immune cells | 13% | 30% | 0.025 |
| B cells, % of immune cells | 9% | 1% | 0.047 |

**a. Cell types** (all biopsies, labelled from marker genes without using response):

![Immune cell states](results/figures/fig1c_umap_cell_states.png)

**b. Cell-type fractions, responders vs non-responders** (one dot per pretreatment biopsy):

![State proportions by response](results/figures/fig2_state_proportions_by_response.png)

**c. First prediction check** (no model fitted; optimistic because it uses the same 19 biopsies):

<img src="results/figures/fig3_prelim_roc.png" width="480" alt="Pre-specified predictor ROC curves">

The Ayers score inverts here (AUROC 0.13) because it was built for bulk tumour tissue; on sorted
immune cells it tracks T-cell activation instead. We compare against it in the bulk cohorts.

**d. Step 4 – gene signature (frozen Nov 12).** L1 logistic regression, nested leave-one-patient-out
cross-validation, 100-shuffle permutation test. Held-out AUROC of the rank score (primary, the form
used on bulk data): **0.80 [0.56–0.98], permutation p = 0.079**; 0.84 with a wider C grid.
Frozen genes: LTB, FAM102A, TNRC6B, CCR7 (up in responders), GZMH (down). Only LTB passes the
stability threshold. Full write-up: [`docs/STEP4_RESULTS.md`](docs/STEP4_RESULTS.md).

<img src="results/figures/fig4_loocv_evaluation.png" alt="Step 4 cross-validated evaluation">

**e. Steps 6–7 – external validation (frozen signature, no refitting).** Full write-up: [`docs/STEP7_RESULTS.md`](docs/STEP7_RESULTS.md).

| Cohort (n) | Signature | Ayers | CD8A |
|---|---|---|---|
| Hugo (26) | 0.58 [0.35–0.80] | 0.47 | 0.53 |
| Riaz (51) | 0.53 [0.30–0.73] | 0.65 | 0.67 |
| Gide (41) | 0.44 [0.26–0.61] | 0.84 | 0.82 |
| Liu (118) | 0.50 [0.39–0.61] | 0.54 | 0.51 |
| Combined, cohort-stratified (236) | **0.50 [0.42–0.59]** | 0.58 | 0.55 |

<img src="results/figures/fig8_external_forest.png" width="520" alt="External validation forest plot">

**f. Step 8 – pre-registered test.** LTB and CCR7 were the only signature genes consistent across cohorts.
That post-hoc idea was committed before Riaz was scored, then tested once: AUROC 0.64 [0.42–0.83];
the success criterion (CI above 0.5) was **not met** (10 responders).

<img src="results/figures/fig10_riaz_prereg.png" alt="Riaz pre-registered test">

### 4. Next steps

1. ~~Fit and freeze a 5–20-gene signature~~ (done, see d.)
2. ~~Harmonize and score the four bulk cohorts~~ (done, see e.)
3. ~~Pre-registered follow-up on Riaz~~ (done, see f.)
4. Interpretation and figures for the report (Ivy) → presentation Dec 1/3, report Dec 12.

### 5. Questions for the TAs

1. Is reproducing the published result plus external validation enough novelty, or should we add a second angle (e.g. B-cell states)?
2. Is comparing against Ayers only in bulk tumour cohorts acceptable?
3. Gide raw FASTQ (tens of GB): course/PSC compute, or the processed Zenodo matrix?

> **Note on downloads.** If `00_download.py` cannot reach GEO (e.g. a restricted network), download the
> files in a browser and place them in `data/raw/<cohort>/` unchanged; every later step works the same.

## Quick start

```bash
conda env create -f envs/environment.yml
conda activate melanoma-ici

python scripts/run_all.py          # all steps 0-8 (~40-60 min, needs ~8 GB RAM)
# or, with Snakemake:
snakemake --cores 4
```

Run a single step with `python scripts/02_sc_annotate.py` etc. Every step reads the previous
step's output from `data/processed/`, so any step can be rerun alone. All parameters, paths,
marker genes and baseline gene sets live in `config/config.yaml`.

**Test without the real data** (synthetic fixture, ~1 min; checks the code recovers a planted signal):

```bash
python tests/run_fixture_test.py
```

## Data (all public, no application)

| Cohort | Role | Source | Downloaded by |
|---|---|---|---|
| Sade-Feldman 2018 | discovery (scRNA-seq, 19 pretreatment biopsies) | [GEO GSE120575](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120575) | `00_download.py` |
| Hugo 2016 | validation (28 tumors) | [GEO GSE78220](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE78220) | `00_download.py` |
| Riaz 2017 | validation (51 pretreatment) | [GEO GSE91061](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE91061) | `00_download.py` |
| Gide 2019 | validation; raw FASTQ for the NGS step | [ENA PRJEB23709](https://www.ebi.ac.uk/ena/browser/view/PRJEB23709), [Zenodo processed](https://zenodo.org/record/6968597) | step 5 / manual |
| Liu 2019 | validation (121 patients) | [cBioPortal mel_dfci_2019](https://www.cbioportal.org/study/summary?id=mel_dfci_2019) | `00_download.py --cohorts liu` |

Raw and processed data are git-ignored and never edited in place.

## Design decisions

- **Patient-level statistics only.** Cells from one biopsy are not independent, so every test
  uses one value per biopsy (proportions or pseudobulk), never per cell.
- **Annotation uses no response labels.** Clusters are labelled from canonical markers before
  response is looked at, so step 3 cannot leak into step 2.
- **HVGs by log-variance.** The GEO matrix is already log-scaled; Scanpy's `seurat` flavour
  back-transforms with `expm1`, which distorts log2 values, so variance of log expression is used.
- **Harmony on biopsy** removes biopsy-level technical effects before clustering.
- **Frozen signature.** The gene list is written once in step 4 and never refit after external
  scoring starts.

## Repository layout

```
config/config.yaml   paths, seed, cohorts, marker and baseline gene sets
envs/                conda environment
scripts/             numbered pipeline steps + shared helpers
tests/               synthetic fixture and end-to-end test
data/                raw/ and processed/ (git-ignored)
results/             figures/ and tables/
docs/                CHECKIN.md, ai_tools.md
```

## AI tool use

Code scaffolding was drafted with Claude (Anthropic) and reviewed and run by the team; see
`docs/ai_tools.md`, as required by the course policy.
