# Pre-registered test on the Riaz cohort (written BEFORE Riaz is scored)

**Status:** locked. This file is committed before any Riaz expression value is scored or examined.
The git commit time of this file is the proof of order. Do not edit it after Riaz results exist;
add an "amendments" section with a date instead.

## Why a second hypothesis
The frozen 5-gene signature from step 4 (LTB, FAM102A, TNRC6B, CCR7 up; GZMH down) did not
transfer to Hugo, Gide or Liu (cohort-stratified AUROC 0.50 [0.41-0.59]). Exploratory single-gene
checks (`results/tables/external_gene_diagnostics.tsv`) showed that the two genes tied to the
memory-like / naive T-cell programme, **LTB and CCR7**, pointed the same way as discovery in all three
cohorts, while FAM102A, TNRC6B and GZMH were inconsistent or reversed.

**This hypothesis is post-hoc**: it was chosen after seeing Hugo, Gide and Liu. Its only
clean test is Riaz, which has not been looked at. It must be reported as post-hoc in the report.

## Hypothesis (H1)
In pretreatment melanoma biopsies from patients treated with anti-PD-1 (Riaz et al. 2017, GSE91061),
a two-gene "memory-like T cell" score is higher in responders than in non-responders.

## Exact definitions (no changes allowed after scoring)
| Item | Definition |
|---|---|
| Cohort | Riaz 2017 (GSE91061), nivolumab; pretreatment ("Pre") samples only; one sample per patient |
| Expression | the GEO FPKM matrix, Entrez IDs mapped to HGNC symbols; duplicate symbols averaged |
| Labels | `myBOR`: responder = CR or PR; non-responder = SD or PD; NE and anything else dropped |
| Score | within-sample percentile rank (`signature_core.rank_score`) with up = [LTB, CCR7], down = [] |
| Primary metric | AUROC (score vs responder), 95% CI from 2,000 class-stratified bootstrap resamples, seed 718 |
| Success criterion | lower bound of the 95% CI **> 0.5** |
| Pooling | ipilimumab-naive and ipilimumab-progressed patients analysed together (primary) |

## Secondary analyses (reported, but not the test of H1)
1. The original frozen 5-gene signature on Riaz, as the fourth validation cohort.
2. Baselines on Riaz: Ayers T-cell-inflamed profile, CD8A, TCF7.
3. H1 score split by prior ipilimumab (naive vs progressed).
4. H1 score with SD excluded (CR/PR vs PD).
5. Overall survival (log-rank by median split; Cox HR per 1 SD).

## What does NOT count
- Changing genes, weights, labels, pooling or the threshold after seeing Riaz.
- Reporting a subgroup as the main result if the primary test fails.
- If H1 fails, the conclusion is "LTB+CCR7 did not replicate in Riaz", whatever the secondary analyses show.

## Amendment 1 — 2026-11-16, before any Riaz score was computed
Data-handling changes only; the hypothesis, genes, labels, metric and success criterion are unchanged.
1. **Gene mapping.** The full NCBI annotation table could not be fetched from the analysis workspace.
   Only the genes that are actually scored (H1, the frozen signature and the baselines; 24 genes) are
   mapped from Entrez ID to symbol, using a fixed table in `config/config.yaml` (`riaz_entrez_map`) that was
   checked against the HGNC REST service (FAM102A's current official symbol is EEIG1, Entrez 399665).
   All other genes stay in the matrix under their Entrez ID, so the within-sample rank background is the
   full transcriptome, as for the other cohorts.
2. **Survival coding bug fixed.** In `bms038_clinical_data.csv`, `OS_SOR = 1` means censored (alive).
   The authors' code uses `!OS_SOR` as the death event, so death = `1 - OS_SOR`. The earlier loader
   had this reversed; it is fixed before scoring.
3. Riaz reports CR and PR pooled as `PRCR`; this counts as responder, consistent with the main definition.
