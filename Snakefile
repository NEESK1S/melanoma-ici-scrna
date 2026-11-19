# snakemake --cores 4            runs steps 0-3 + check-in summary
# Steps 4-7 are added as they are implemented.
RAW = "data/raw/sade_feldman"
PROC = "data/processed"
TAB = "results/tables"

rule all:
    input:
        f"{TAB}/signature_frozen.tsv",
        "docs/CHECKIN.md",
        f"{TAB}/calibration.tsv",
        f"{TAB}/external_metrics.tsv",
        f"{TAB}/riaz_prereg_primary.tsv",
        f"{TAB}/loco_metrics.tsv",
        "results/figures/presentation/P8_leave_one_cohort_out.png",

rule download:
    output: directory(RAW)
    shell: "python scripts/00_download.py --cohorts sade_feldman hugo riaz"

rule qc_integrate:
    input: RAW
    output: f"{PROC}/sc_integrated.h5ad", f"{TAB}/qc_per_sample.tsv"
    shell: "python scripts/01_sc_qc_integrate.py"

rule annotate:
    input: f"{PROC}/sc_integrated.h5ad"
    output: f"{PROC}/sc_annotated.h5ad", f"{TAB}/cluster_annotation.tsv"
    shell: "python scripts/02_sc_annotate.py"

rule association:
    input: f"{PROC}/sc_annotated.h5ad"
    output: f"{TAB}/state_association_pre.tsv", f"{PROC}/pseudobulk_pre.tsv.gz"
    shell: "python scripts/03_association.py"

rule prespecified_auroc:
    input: f"{TAB}/state_association_pre.tsv", f"{PROC}/pseudobulk_pre.tsv.gz"
    output: f"{TAB}/prelim_auroc_pre.tsv"
    shell: "python scripts/03b_prespecified_auroc.py"

rule signature:
    input: f"{PROC}/pseudobulk_pre.tsv.gz", f"{PROC}/sc_annotated.h5ad", f"{TAB}/state_proportions_pre.tsv"
    output: f"{TAB}/signature_frozen.tsv", f"{TAB}/loocv_metrics.tsv"
    shell: "python scripts/04_signature.py"

rule checkin:
    input: f"{TAB}/prelim_auroc_pre.tsv", f"{TAB}/signature_frozen.tsv"
    output: "docs/CHECKIN.md", f"{TAB}/data_summary.tsv"
    shell: "python scripts/checkin_summary.py"

rule calibration:
    input: f"{TAB}/loocv_predictions.tsv"
    output: f"{TAB}/calibration.tsv"
    shell: "python scripts/04c_calibration.py"

rule bulk_harmonize:
    output: "data/processed/bulk/bulk_labels.tsv"
    shell: "python scripts/06_bulk_harmonize.py"

rule external_validation:
    input: f"{TAB}/signature_frozen.tsv", "data/processed/bulk/bulk_labels.tsv"
    output: f"{TAB}/external_metrics.tsv", f"{TAB}/external_gene_diagnostics.tsv"
    shell: "python scripts/07_score_evaluate.py && python scripts/07b_exploratory_gene_diagnostics.py && python scripts/07c_threshold_and_age.py"

rule riaz_prereg:
    input: "data/processed/bulk/bulk_labels.tsv", "docs/PREREG_RIAZ.md"
    output: f"{TAB}/riaz_prereg_primary.tsv"
    shell: "python scripts/08_riaz_prereg.py"

rule loco:
    input: "data/processed/bulk/bulk_labels.tsv", f"{TAB}/signature_frozen.tsv", "docs/PREREG_LOCO.md"
    output: f"{TAB}/loco_metrics.tsv"
    shell: "python scripts/09_loco_bulk.py"

rule presentation_figures:
    input: f"{TAB}/loco_metrics.tsv", f"{TAB}/external_metrics.tsv", f"{TAB}/riaz_prereg_primary.tsv"
    output: "results/figures/presentation/P8_leave_one_cohort_out.png"
    shell: "python scripts/10_presentation_figures.py"
