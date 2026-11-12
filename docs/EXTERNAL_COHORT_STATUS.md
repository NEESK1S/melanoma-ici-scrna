# Four external validation cohorts — completed first analysis, Nov 11, 2026

Hugo, Riaz, Gide and Liu all remain external evaluation cohorts. Only the 19
Sade-Feldman pretreatment patients trained the models. Full results are in
[EXTERNAL_RESULTS_V1.md](EXTERNAL_RESULTS_V1.md).

| Cohort | Primary patients | Positive / negative | Input and eligibility |
|---|---:|---:|---|
| Hugo | 26 | 14 / 12 | GEO FPKM plus clinical metadata; 27 pre biopsies with Pt27A/B averaged |
| Riaz | 49 | 10 / 39 | GEO FPKM, Entrez mapping; exclude 2 pre UNK outcomes |
| Gide | 72 | 45 / 27 | Published Kallisto quantifications, exact GENCODE v40 target match; PASS-ON clinical object cross-checked with PredictIO; exclude one pre sample without linked clinical record |
| Liu | 102 | 41 / 61 | Original Supplementary Data 2 TPM and verified cBio clinical linkage; Pre-PD1 only, exclude Mixed Response |

Liu's predefined broader-timing sensitivity has 118 patients (47/71). Gide also
has objective-response and treatment-stratified sensitivity analyses. No cohorts
are pooled across differing outcome definitions.

All 23 public inputs and the derived Gide clinical export have checkable source hashes.
Liu's original matrix resolves mirror symbol-renaming artifacts; CCL5 is absent
in both. A consistent 17-available-gene Ayers signed-rank proxy was specified before
fitting/scoring, and is not the original weighted 18-gene assay.

A label-free similarity screen found no near-identical cross-cohort profiles at its
specified threshold. It cannot establish genetic identity or prove participant disjointness.

The separate Gide raw FASTQ → Salmon NGS exercise remains unperformed. Current
expression validation uses public Kallisto outputs and is documented as such.

Sources and exact versions: `config/source_manifest_v1.json`; inclusion rules:
`config/analysis_v1.json`; checks: `docs/REVIEW_RECORD_V1.md`.
