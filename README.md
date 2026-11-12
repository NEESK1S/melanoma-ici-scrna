# Single-Cell Immune States Predicting Immunotherapy Response in Melanoma

02-718 Computational Medicine · Fall 2026 · Group 8

Po-Kuan (Jimmy) Lee (jimmylee) and Ziyi Huang (ziyihuan)

We ask whether immune-state expression signatures derived from pretreatment single-cell
RNA-seq discriminate immunotherapy response in independent bulk RNA-seq cohorts, and
whether they add discrimination beyond an inflammatory-expression baseline.

## November 11 checkpoint

The single-cell analysis, model fitting and four-cohort external evaluation are complete
for the processed-expression analysis. **Gide currently uses publicly deposited Kallisto
quantifications. Raw FASTQ → FastQC → Salmon → tximport processing is in progress and has
not produced validation results.** See [raw-processing status](docs/RAW_RNASEQ_STATUS.md).

Models were trained only on the 19 Sade-Feldman pretreatment patients. Nine inherited
immune-state markers were candidates; the primary L1 logistic model retained five.
Hugo, Riaz, Gide and Liu were used only for external evaluation, without refitting.

| External cohort | Patients | Primary endpoint | Signature AUROC (95% CI) | Ayers17 proxy AUROC |
|---|---:|---|---:|---:|
| Hugo | 26 | Deposited response grouping | 0.464 (0.208–0.696) | 0.494 |
| Riaz | 49 | Objective response | 0.685 (0.482–0.856) | 0.656 |
| Gide | 72 | Clinical benefit, including durable SD | 0.695 (0.565–0.812) | 0.803 |
| Liu | 102 | Objective response | 0.608 (0.488–0.725) | 0.520 |

External performance varies across cohorts. The signature did not demonstrate improvement
over the modified Ayers proxy after correction for the four primary comparisons.
Nested patient-level leave-one-out AUROC in discovery was 0.911; it is reported separately
and should not be interpreted as external performance.

![External AUROC estimates and uncertainty](results/figures/external_auc_intervals_v1.png)

[Full results and limitations](docs/EXTERNAL_RESULTS_V1.md) ·
[Analysis plan](docs/ANALYSIS_PLAN_V1.md) ·
[Reproduction instructions](docs/REPRODUCE_TRANSFER.md) ·
[中文讲解与汇报准备](docs/ZIYI_EXTERNAL_WALKTHROUGH.md)

## What is included

- Patient-level single-cell associations and discovery figures.
- Two frozen models, four baseline scores and nested cross-validation outputs.
- Four external cohorts, eligibility records, predictions, uncertainty intervals and paired comparisons.
- Small frozen feature/metadata files for rerunning the evaluation without downloading FASTQs.
- Source manifests, package versions, tests and documented analysis decisions.

The Ayers comparator is an equal-weight signed-rank **17-gene proxy**, not the original
weighted 18-gene assay. CCL5 was unavailable in the Liu source matrix; its exclusion was
recorded before fitting and external scoring. Other limits include the 19-patient training
set, sorted immune cells versus whole-tumor tissue, differing clinical endpoints and
uncertain overlap between published cohorts. Logistic scores are not calibrated clinical
response probabilities.

## Reproduce the external evaluation

Use a separate Python 3.13 environment. The small public-derived inputs under
`data/processed/transfer/` are included; expression matrices and FASTQs are not.

```bash
python -m pip install -r envs/transfer_requirements.txt
python -m unittest discover -s tests -p 'test_transfer*.py'
python scripts/07_score_evaluate.py
```

The evaluation command checks the frozen model, feature, metadata and gene-universe hashes,
then regenerates external tables and the evaluation timestamp. It does not train a model.
For reconstruction from public expression sources and figure generation, follow
[REPRODUCE_TRANSFER.md](docs/REPRODUCE_TRANSFER.md).

## Single-cell discovery analysis

The original analysis includes 16,291 immune cells from 48 biopsies of 32 patients.
The pretreatment comparison uses 19 biopsies: 9 responders and 10 nonresponders.
Memory-like cells account for a median 77% of CD8 T cells in responders versus 38%
in nonresponders (BH q = 0.025), reproducing the direction of the published finding.
This association is distinct from the bulk-expression classifier evaluated above.

![Immune cell states](results/figures/fig1c_umap_cell_states.png)

Additional discovery figures and methods remain in [CHECKIN.md](docs/CHECKIN.md).
The archived unsigned Ayers-labelled score is a legacy proxy; its low discovery AUROC
does not establish a biological mechanism or superiority over the published assay.

```bash
conda env create -f envs/environment.yml
conda activate melanoma-ici
python scripts/run_all.py
```

## Data sources

| Cohort | Role | Public source |
|---|---|---|
| Sade-Feldman | Discovery and training | [GSE120575](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120575) |
| Hugo | External evaluation | [GSE78220](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE78220) |
| Riaz | External evaluation | [GSE91061](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE91061) |
| Gide | External evaluation | [Deposited quantifications](https://zenodo.org/records/6968597); [raw reads](https://www.ebi.ac.uk/ena/browser/view/PRJEB23709) |
| Liu | External evaluation | Original paper Supplementary Data 2; [clinical mirror](https://github.com/cBioPortal/datahub/tree/master/public/mel_dfci_2019) |

Exact sources, clinical mappings and checksums are documented in
[REFERENCE_AUDIT_V1.md](docs/REFERENCE_AUDIT_V1.md) and `config/source_manifest_v1.json`.
AI assistance and remaining team review are recorded in [ai_tools.md](docs/ai_tools.md).
