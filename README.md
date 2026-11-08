# Single-cell immune states predicting immunotherapy response in melanoma

**02-718 Computational Medicine, Fall 2026 · Group 8**
Po-Kuan (Jimmy) Lee (jimmylee), Ziyi Huang (ziyihuan)

**Question.** Do pretreatment immune-cell states, measured by single-cell RNA-seq, predict
checkpoint-inhibitor response in melanoma better than the Ayers T-cell-inflamed score?

We discover response-associated immune states in scRNA-seq (Sade-Feldman 2018, GSE120575),
compress them into a frozen 5–20-gene signature, and test it once on four independent bulk
RNA-seq cohorts (Hugo, Riaz, Gide, Liu) against the Ayers profile, CD8A and TCF7.

## Status

| Step | Script | Status |
|---|---|---|
| 0. Download public data | `scripts/00_download.py` | done (files placed manually; see note) |
| 1. QC, log-variance HVGs, PCA, Harmony, UMAP, Leiden | `scripts/01_sc_qc_integrate.py` | done |
| 2. Gated cell-state annotation (CD3 → T; FOXP3 → Treg; CD8A vs CD4; CD8 memory-like vs exhausted) | `scripts/02_sc_annotate.py` | done |
| 3. Patient-level association with response (pretreatment) | `scripts/03_association.py` | done |
| 3b. Pre-specified predictor AUROCs on the discovery set (no fitting) | `scripts/03b_prespecified_auroc.py` | done |
| 4. Signature: L1 logistic regression, nested leave-one-patient-out CV | `04_signature.py` | planned |
| 5. Gide FASTQ → FastQC → Salmon → tximport | `05_bulk_quant.smk` | planned |
| 6. Harmonize the four bulk cohorts | `06_bulk_harmonize.py` | planned |
| 7. Score bulk cohorts; AUROC/AUPRC + bootstrap CIs, DeLong vs baselines | `07_score_evaluate.R` | planned |

Steps 0-3 have run on the real GEO data; results are in `results/` and summarised in `docs/CHECKIN.md`, which is regenerated from the current outputs by `scripts/checkin_summary.py`.

**Headline so far (exploratory, 19 pretreatment biopsies):** responders' CD8 T cells are mostly
memory-like (median 77% vs 38% in non-responders, BH q = 0.025), and exhausted CD8 T cells are
enriched in non-responders (q = 0.025), reproducing the direction reported by Sade-Feldman et al. (2018).

> **Note on downloads.** If `00_download.py` cannot reach GEO (e.g. a restricted network), download the
> files in a browser and place them in `data/raw/<cohort>/` unchanged; every later step works the same.

## Quick start

```bash
conda env create -f envs/environment.yml
conda activate melanoma-ici

python scripts/run_all.py          # download + steps 1-3 + check-in summary (~20-40 min, needs ~8 GB RAM)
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
