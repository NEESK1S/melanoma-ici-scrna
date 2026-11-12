"""Build the mid-project check-in summary from whatever has been run so far.

Output: results/tables/data_summary.tsv
        docs/CHECKIN.md   (data table, progress, figures, blockers - regenerate any time)
"""
from __future__ import annotations

import sys
from datetime import date

import pandas as pd

from common import ROOT, get_logger, load_config

log = get_logger("checkin")


def discovery_row(cfg) -> dict:
    tabs, proc = cfg["paths"]["tables"], cfg["paths"]["processed"]
    row = {"cohort": "Sade-Feldman (GSE120575)", "role": "discovery",
           "assay": cfg["cohorts"]["sade_feldman"]["assay"], "status": "not downloaded"}
    qc = tabs / "qc_per_sample.tsv"
    if not qc.exists():
        return row
    s = pd.read_csv(qc, sep="\t")
    pre = s[s.timepoint == "pre"]
    row.update({
        "status": "processed (steps 1-3)" if (tabs / "state_association_pre.tsv").exists() else "processed (step 1)",
        "cells_after_qc": int(s.n_cells.sum()),
        "biopsies": len(s), "patients": s.patient.nunique(),
        "pretreatment_biopsies": len(pre),
        "pre_R_vs_NR": f"{(pre.response == 'R').sum()} / {(pre.response == 'NR').sum()}",
        "cells_per_biopsy_median_[min-max]": f"{int(s.n_cells.median())} [{s.n_cells.min()}-{s.n_cells.max()}]",
        "missing_labels": int(s.response.isna().sum()),
    })
    h5 = proc / "sc_integrated.h5ad"
    if h5.exists():
        import anndata as ad
        a = ad.read_h5ad(h5, backed="r")
        row["genes_after_qc"] = a.n_vars
        row["input_scale"] = a.uns.get("input_scale", "")
        a.file.close()
    return row


def bulk_row(cfg, key, label) -> dict:
    c = cfg["cohorts"][key]
    folder = cfg["paths"]["raw"] / key
    files = [p.name for p in folder.glob("*") if p.is_file() and not p.name.endswith(".part")] if folder.exists() else []
    row = {"cohort": label, "role": c["role"], "assay": c["assay"],
           "status": "downloaded" if files else ("optional - not downloaded" if c.get("optional") else "not downloaded"),
           "published_n": c["published_n"], "files": "; ".join(files)}
    if key == "hugo":
        xl = [f for f in files if f.endswith(".xlsx")]
        if xl:
            df = pd.read_excel(folder / xl[0])
            row["matrix_shape"] = f"{df.shape[0]} genes x {df.shape[1] - 1} samples"
    return row


def main() -> int:
    cfg = load_config()
    tabs, figs = cfg["paths"]["tables"], cfg["paths"]["figures"]
    rows = [discovery_row(cfg),
            bulk_row(cfg, "hugo", "Hugo (GSE78220)"), bulk_row(cfg, "riaz", "Riaz (GSE91061)"),
            bulk_row(cfg, "gide", "Gide (PRJEB23709)"), bulk_row(cfg, "liu", "Liu (mel_dfci_2019)")]
    summary = pd.DataFrame(rows)
    summary.to_csv(tabs / "data_summary.tsv", sep="\t", index=False)

    d = rows[0]
    assoc = tabs / "state_association_pre.tsv"
    top = ""
    if assoc.exists():
        a = pd.read_csv(assoc, sep="\t").head(5)
        top = a.to_markdown(index=False, floatfmt=".3g")

    figs_done = sorted(p.name for p in figs.glob("*.png"))
    steps = [
        ("0. Download", (cfg["paths"]["raw"] / "sade_feldman").exists() and any((cfg["paths"]["raw"] / "sade_feldman").glob("*TPM*"))),
        ("1. QC + Harmony integration", (tabs / "qc_per_sample.tsv").exists()),
        ("2. Cell-state annotation", (tabs / "cluster_annotation.tsv").exists()),
        ("3. Patient-level association", assoc.exists()),
        ("3b. Pre-specified predictor AUROCs (discovery only)", (tabs / "prelim_auroc_pre.tsv").exists()),
        ("4. Signature derivation (L1 + nested LOOCV)", False),
        ("5. Gide FASTQ -> Salmon", False),
        ("6. Harmonize bulk cohorts", False),
        ("7. External scoring + metrics", False),
    ]
    md = [f"# Mid-project check-in - Group 8", "",
          "> This generator describes the original discovery workflow only. For current external results use docs/EXTERNAL_RESULTS_V1.md. The archived Ayers label denotes an unsigned mean-z proxy, not the published assay.", "",
          f"Generated {date.today().isoformat()} by `scripts/checkin_summary.py`. Re-run it after any step to refresh.", "",
          "## Progress", "", "| Step | Status |", "| --- | --- |"]
    md += [f"| {s} | {'done' if ok else 'to do'} |" for s, ok in steps]
    t = summary.convert_dtypes().astype("string").set_index("cohort").T.fillna("")
    t = t.loc[[r for r in t.index if (t.loc[r] != "").any()]]
    md += ["", "## Data summary", "", t.to_markdown(), ""]
    md += ["### Data notes", "",
           "- GEO values are already log-scaled (max ~19), so no further log transform is applied.",
           "- 1,000 post-treatment cells come from extra sorts enriched for T or myeloid cells; they would bias "
           "composition, so proportion tests use CD45+ sorts only. All pretreatment cells are CD45+.",
           "- The GEO patient table contains stray rows from later sections; only rows named Pre_P*/Post_P* are kept "
           "(48 biopsies, 32 patients, as published).",
           "- Clusters are labelled by gates (CD3 -> T; FOXP3 -> Treg; CD8A vs CD4), then marker scores; a cluster "
           "with equal CD8A and CD4 is split cell by cell (`results/tables/cluster_annotation.tsv`).", ""]
    if top:
        md += ["## First result: pretreatment cell states vs response (patient-level, BH-FDR)", "", top, "",
               "Exploratory: n = 19 biopsies (9 R / 10 NR), Mann-Whitney per state, BH-FDR across states. "
               "The memory-like share of CD8 T cells and the exhausted-CD8 fraction reproduce the direction reported by "
               "Sade-Feldman et al. (2018), which checks that the pipeline behaves as expected. These states overlap "
               "and are not independent tests.", ""]
    auc = tabs / "prelim_auroc_pre.tsv"
    if auc.exists():
        t2 = pd.read_csv(auc, sep="\t")
        t2["predictor"] = t2["predictor"].replace({"Ayers T-cell-inflamed score":"Legacy unsigned Ayers-gene proxy"})
        t2["AUROC [95% CI]"] = t2.apply(lambda r: f"{r.AUROC:.2f} [{r.CI_low:.2f}-{r.CI_high:.2f}]", axis=1)
        md += ["## Pre-specified predictors on the discovery set (no model fitted)", "",
               t2[["predictor", "AUROC [95% CI]"]].to_markdown(index=False), "",
               "Optimistic by design: these are the same 19 biopsies where the differences were found, so this is "
               "not validation. The archived Ayers-labelled implementation is an unsigned mean-z proxy, not "
               "the published weighted assay. Its low AUC does not establish a biological mechanism or "
               "superiority over the original assay. Current comparisons are described in EXTERNAL_RESULTS_V1.md. "
               "95% CIs from 2,000 stratified bootstrap resamples of biopsies.", ""]
    md += ["## Figures", ""] + [f"- `results/figures/{f}`" for f in figs_done] + [""]
    md += ["## Blockers and decisions for the TAs", "",
           "1. Gide raw FASTQ is a separate NGS exercise; check ENA file sizes and course requirements before scheduling it.",
           "2. Response labels differ across cohorts (RECIST vs clinical benefit): OK to report each cohort separately rather than pooled?",
           "3. Memory-like vs exhausted CD8 is assigned per cluster from marker scores. Is that sufficient, or should we sub-cluster CD8 T cells?",
           "4. The archived unsigned Ayers-gene proxy is not the original assay; current external comparisons use an explicitly modified 17-gene proxy (see EXTERNAL_RESULTS_V1.md).",
           "5. Step 3 overlaps with the published finding by design (same cohort). Is reproducing it plus external validation enough novelty, or should we add a second axis (e.g. B-cell / myeloid states)?",
           "", "## Next two weeks", "",
           "- Step 4: L1 logistic regression on pretreatment pseudobulk with nested leave-one-patient-out CV; freeze signature.",
           "- Steps 5-6: download and harmonize Hugo, Riaz, Gide, Liu into one gene x patient table.",
           "- Step 7: score bulk cohorts; AUROC/AUPRC with bootstrap CIs vs Ayers, CD8A, TCF7.", ""]
    out = ROOT / cfg.get("checkin_path", "docs/CHECKIN.md")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text("\n".join(md), encoding="utf-8")
    log.info("wrote %s and %s", out, tabs / "data_summary.tsv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
