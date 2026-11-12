# Mid-project check-in - Group 8

> **Historical Nov 7 discovery snapshot, superseded for current progress.** Use
> [the Nov 11 results](EXTERNAL_RESULTS_V1.md) and [learning/check-in guide](ZIYI_EXTERNAL_WALKTHROUGH.md).
> The archived “Ayers” value below is an unsigned mean-z proxy, not the published
> weighted assay. The causal explanation given for its low AUC was not established
> by these data. Its old labels, pending-work list and download-size estimate must
> not be used as the current analysis description. Original numbers are retained
> here to preserve the record.

Generated 2026-11-07 by `scripts/checkin_summary.py`. Re-run it after any step to refresh.

## Progress

| Step | Status |
| --- | --- |
| 0. Download | done |
| 1. QC + Harmony integration | done |
| 2. Cell-state annotation | done |
| 3. Patient-level association | done |
| 3b. Pre-specified predictor AUROCs (discovery only) | done |
| 4. Signature derivation (L1 + nested LOOCV) | to do |
| 5. Gide FASTQ -> Salmon | to do |
| 6. Harmonize bulk cohorts | to do |
| 7. External scoring + metrics | to do |

## Data summary

|                                   | Sade-Feldman (GSE120575)            | Hugo (GSE78220)                             | Riaz (GSE91061)         | Gide (PRJEB23709)                       | Liu (mel_dfci_2019)       |
|:----------------------------------|:------------------------------------|:--------------------------------------------|:------------------------|:----------------------------------------|:--------------------------|
| role                              | discovery                           | validation                                  | validation              | validation                              | validation                |
| assay                             | scRNA-seq (Smart-seq2, CD45+ cells) | bulk RNA-seq; anti-PD-1                     | bulk RNA-seq; nivolumab | bulk RNA-seq; anti-PD-1 +/- anti-CTLA-4 | bulk RNA-seq; anti-PD-1   |
| status                            | processed (steps 1-3)               | downloaded                                  | not downloaded          | optional - not downloaded               | optional - not downloaded |
| cells_after_qc                    | 16291                               |                                             |                         |                                         |                           |
| biopsies                          | 48                                  |                                             |                         |                                         |                           |
| patients                          | 32                                  |                                             |                         |                                         |                           |
| pretreatment_biopsies             | 19                                  |                                             |                         |                                         |                           |
| pre_R_vs_NR                       | 9 / 10                              |                                             |                         |                                         |                           |
| cells_per_biopsy_median_[min-max] | 337 [163-675]                       |                                             |                         |                                         |                           |
| missing_labels                    | 0                                   |                                             |                         |                                         |                           |
| genes_after_qc                    | 36602                               |                                             |                         |                                         |                           |
| input_scale                       | already log-scale (as deposited)    |                                             |                         |                                         |                           |
| published_n                       |                                     | 28 tumors (15 responder / 13 non-responder) | 51 pretreatment samples | pretreatment n to confirm on download   | 121 patients with RNA-seq |
| files                             |                                     | GSE78220_PatientFPKM.xlsx                   |                         |                                         |                           |
| matrix_shape                      |                                     | 25268 genes x 28 samples                    |                         |                                         |                           |

### Data notes

- GEO values are already log-scaled (max ~19), so no further log transform is applied.
- 1,000 post-treatment cells come from extra sorts enriched for T or myeloid cells; they would bias composition, so proportion tests use CD45+ sorts only. All pretreatment cells are CD45+.
- The GEO patient table contains stray rows from later sections; only rows named Pre_P*/Post_P* are kept (48 biopsies, 32 patients, as published).
- Clusters are labelled by gates (CD3 -> T; FOXP3 -> Treg; CD8A vs CD4), then marker scores; a cluster with equal CD8A and CD4 is split cell by cell (`results/tables/cluster_annotation.tsv`).

## First result: pretreatment cell states vs response (patient-level, BH-FDR)

| cell_state               |   median_R |   median_NR |   n_R |   n_NR |    U |       p |   q_BH |
|:-------------------------|-----------:|------------:|------:|-------:|-----:|--------:|-------:|
| memory_like_share_of_CD8 |     0.767  |      0.38   |     9 |     10 | 83   | 0.0022  | 0.0249 |
| T_mixed                  |     0.073  |      0.0206 |     9 |     10 | 80   | 0.00485 | 0.0249 |
| CD8_exhausted            |     0.126  |      0.302  |     9 |     10 | 11   | 0.00623 | 0.0249 |
| B                        |     0.0936 |      0.0106 |     9 |     10 | 75   | 0.0158  | 0.0475 |
| Myeloid                  |     0.0089 |      0.0888 |     9 |     10 | 17.5 | 0.0268  | 0.0643 |

Exploratory: n = 19 biopsies (9 R / 10 NR), Mann-Whitney per state, BH-FDR across states. The memory-like share of CD8 T cells and the exhausted-CD8 fraction reproduce the direction reported by Sade-Feldman et al. (2018), which checks that the pipeline behaves as expected. These states overlap and are not independent tests.

## Pre-specified predictors on the discovery set (no model fitted)

| predictor                               | AUROC [95% CI]   |
|:----------------------------------------|:-----------------|
| Memory-like share of CD8 (Sade-Feldman) | 0.92 [0.77-1.00] |
| Exhausted CD8 fraction (lower = R)      | 0.88 [0.68-1.00] |
| Ayers T-cell-inflamed score             | 0.13 [0.00-0.33] |
| CD8A expression                         | 0.31 [0.09-0.58] |
| TCF7 expression                         | 0.94 [0.81-1.00] |

Optimistic by design: these are the same 19 biopsies where the differences were found, so this is not validation. The Ayers score inverts here because it was built for bulk tumour tissue (it measures immune infiltration); in CD45+-sorted cells every cell is immune, so it tracks activated/exhausted T-cell genes instead. The fair comparison against Ayers is in the bulk cohorts (step 7). 95% CIs from 2,000 stratified bootstrap resamples of biopsies.

## Figures

- `results/figures/fig1a_qc.png`
- `results/figures/fig1b_umap_overview.png`
- `results/figures/fig1c_umap_cell_states.png`
- `results/figures/fig1d_marker_dotplot.png`
- `results/figures/fig2_state_proportions_by_response.png`
- `results/figures/fig3_prelim_roc.png`

## Blockers and decisions for the TAs

1. Gide raw FASTQ (~tens of GB): process on PSC / course compute, or use the processed Zenodo matrix?
2. Response labels differ across cohorts (RECIST vs clinical benefit): OK to report each cohort separately rather than pooled?
3. Memory-like vs exhausted CD8 is assigned per cluster from marker scores. Is that sufficient, or should we sub-cluster CD8 T cells?
4. The Ayers baseline inverts on CD45+ pseudobulk (AUROC 0.13). Plan: compare against Ayers only in bulk tumour cohorts. Agree?
5. Step 3 overlaps with the published finding by design (same cohort). Is reproducing it plus external validation enough novelty, or should we add a second axis (e.g. B-cell / myeloid states)?

## Next two weeks

- Step 4: L1 logistic regression on pretreatment pseudobulk with nested leave-one-patient-out CV; freeze signature.
- Steps 5-6: download and harmonize Hugo, Riaz, Gide, Liu into one gene x patient table.
- Step 7: score bulk cohorts; AUROC/AUPRC with bootstrap CIs vs Ayers, CD8A, TCF7.
