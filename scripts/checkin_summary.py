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
        ("4. Signature derivation (L1 + nested LOOCV)", False),
        ("5. Gide FASTQ -> Salmon", False),
        ("6. Harmonize bulk cohorts", False),
        ("7. External scoring + metrics", False),
    ]
    md = [f"# Mid-project check-in - Group 8", "",
          f"Generated {date.today().isoformat()} by `scripts/checkin_summary.py`. Re-run it after any step to refresh.", "",
          "## Progress", "", "| Step | Status |", "| --- | --- |"]
    md += [f"| {s} | {'done' if ok else 'to do'} |" for s, ok in steps]
    md += ["", "## Data summary", "", summary.fillna("").to_markdown(index=False), ""]
    if top:
        md += ["## First result: pretreatment cell states vs response (patient-level, BH-FDR)", "", top, "",
               "Exploratory: n = 19 biopsies; q-values are what we act on, not raw p-values.", ""]
    md += ["## Figures", ""] + [f"- `results/figures/{f}`" for f in figs_done] + [""]
    md += ["## Blockers and decisions for the TAs", "",
           "1. Gide raw FASTQ (~tens of GB): process on PSC / course compute, or use the processed Zenodo matrix?",
           "2. Response labels differ across cohorts (RECIST vs clinical benefit): OK to report each cohort separately rather than pooled?",
           "3. Annotation is cluster-level from canonical markers; is a sub-clustering of CD8 T cells expected, or is this sufficient?",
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
