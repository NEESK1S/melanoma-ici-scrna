# snakemake --cores 4            runs steps 0-3 + check-in summary
# Steps 4-7 are added as they are implemented.
RAW = "data/raw/sade_feldman"
PROC = "data/processed"
TAB = "results/tables"

rule all:
    input:
        f"{TAB}/signature_frozen.tsv",
        "docs/CHECKIN.md",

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
