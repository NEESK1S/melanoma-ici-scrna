"""Audit Hugo/Riaz expression-to-clinical joins before any external scoring.

Retains the original response categories; does not silently call them RECIST
objective response or clinical benefit. Duplicate biopsies and unknown outcomes
are flagged, not silently merged or assigned a negative label. No performance
metric is calculated and no model is fitted by this script.
"""
from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from common import ROOT, get_logger, load_config

log = get_logger("audit_external")


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read_soft(path: Path) -> pd.DataFrame:
    records, row = [], None
    with gzip.open(path, "rt") as f:
        for line in f:
            line = line.rstrip("\r\n")
            if line.startswith("^SAMPLE = "):
                row = {"geo_accession": line.split(" = ", 1)[1]}
                records.append(row)
            elif line.startswith("^"):
                row = None
            elif row is not None and line.startswith("!Sample_title = "):
                row["title"] = line.split(" = ", 1)[1]
            elif row is not None and line.startswith("!Sample_characteristics_ch1 = "):
                key, value = line.split(" = ", 1)[1].split(": ", 1)
                if key in row:
                    raise ValueError(f"Repeated clinical metadata field {key}")
                row[key] = value
    df = pd.DataFrame(records)
    if df.empty or df.title.duplicated().any():
        raise ValueError("Missing or duplicate GEO sample titles")
    return df.set_index("title", drop=False)


def audit_one(name, cfg):
    raw = cfg["paths"]["raw"] / name
    out = cfg["paths"]["processed"] / "external"
    out.mkdir(parents=True, exist_ok=True)
    cohort = cfg["cohorts"][name]
    soft = raw / f'{cohort["accession"]}_family.soft.gz'
    meta = read_soft(soft)
    if name == "hugo":
        source = raw / "GSE78220_PatientFPKM.xlsx"
        expr = pd.read_excel(source, sheet_name="FPKM", index_col=0)
        titles = pd.Index([c.split(".", 1)[0] for c in expr.columns])
        gene_id_type = "gene_symbol"
    else:
        source = raw / "GSE91061_BMS038109Sample.hg19KnownGene.fpkm.csv.gz"
        expr = pd.read_csv(source, index_col=0)
        titles = pd.Index(expr.columns)
        gene_id_type = "NCBI_Entrez_Gene_ID"
    expr.index = expr.index.astype(str)
    if not expr.index.is_unique or not expr.columns.is_unique or not titles.is_unique:
        raise ValueError(f"{name}: duplicate expression identifiers")
    values = expr.to_numpy(dtype=float)
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError(f"{name}: invalid FPKM values")
    if len(titles.difference(meta.index)) or len(meta.index.difference(titles)):
        raise ValueError(f"{name}: expression and clinical sample sets differ")
    matched = meta.loc[titles].copy()
    matched.index = pd.Index(expr.columns, name="sample_id")
    table = pd.DataFrame(index=matched.index)
    table["cohort"] = name
    table["geo_accession"] = matched["geo_accession"]
    table["geo_sample_title"] = matched["title"]
    if name == "hugo":
        table["patient_id"] = matched["patient id"]
        table["timepoint_raw"] = matched["biopsy time"]
        table["response_raw"] = matched["anti-pd-1 response"]
        table["treatment"] = matched["treatment"]
        table["is_pretreatment"] = table.timepoint_raw.eq("pre-treatment")
        expected_pre = table.index.str.endswith(".baseline")
        known = ["Complete Response", "Partial Response", "Stable Disease", "Progressive Disease"]
        unknown = ["Unknown", "UNK", "NA"]
    else:
        table["patient_id"] = matched["title"].str.extract(r"^(Pt\d+)_", expand=False)
        table["timepoint_raw"] = matched["visit (pre or on treatment)"]
        table["response_raw"] = matched["response"]
        table["treatment"] = "nivolumab (cohort-level; prior treatment not yet joined)"
        table["is_pretreatment"] = table.timepoint_raw.eq("Pre")
        expected_pre = table.index.str.contains("_Pre_")
        known, unknown = ["PRCR", "SD", "PD"], ["UNK"]
    if table.patient_id.isna().any() or table.response_raw.isna().any():
        raise ValueError(f"{name}: missing patient or response metadata")
    if not np.array_equal(table.is_pretreatment.to_numpy(), expected_pre):
        raise ValueError(f"{name}: timing disagrees between expression names and clinical metadata")
    if not table.response_raw.isin(known + unknown).all():
        raise ValueError(f"{name}: unreviewed response category")
    table["has_known_response"] = table.response_raw.isin(known)
    pre_counts = table.loc[table.is_pretreatment].groupby("patient_id").size()
    table["n_pretreatment_biopsies_this_patient"] = table.patient_id.map(pre_counts).fillna(0).astype(int)
    table["needs_duplicate_biopsy_resolution"] = table.is_pretreatment & table.n_pretreatment_biopsies_this_patient.gt(1)
    table["sample_passes_timing_and_label_checks"] = table.is_pretreatment & table.has_known_response
    table["endpoint_definition_status"] = "Preserve deposited category; review paper before final binary mapping"
    table["source"] = cohort["suppl_url"].removesuffix("suppl/") + f'soft/{cohort["accession"]}_family.soft.gz'
    # These outputs retain all samples; flags identify candidates, not a finalized test set.
    table.to_csv(out / f"{name}_sample_audit.tsv", sep="\t")
    expr.T.to_csv(out / f"{name}_fpkm_all_samples.tsv.gz", sep="\t", float_format="%.8g")
    eligible = table.loc[table.sample_passes_timing_and_label_checks]
    summary = {
        "expression_genes": len(expr), "expression_samples": len(expr.columns),
        "matched_samples": len(table), "gene_identifier": gene_id_type,
        "scale": "FPKM as deposited; no log transform applied",
        "pretreatment_biopsies": int(table.is_pretreatment.sum()),
        "pretreatment_unknown_outcome": int((table.is_pretreatment & ~table.has_known_response).sum()),
        "timing_and_label_eligible_biopsies": len(eligible),
        "timing_and_label_eligible_unique_patients": eligible.patient_id.nunique(),
        "duplicate_pretreatment_patient_ids": pre_counts[pre_counts.gt(1)].to_dict(),
        "pretreatment_response_categories": table.loc[table.is_pretreatment, "response_raw"].value_counts().to_dict(),
        "source_sha256": {str(p.relative_to(ROOT)):digest(p) for p in [source, soft]},
        "not_yet_done": ["Confirm paper-level response definition and binary mapping", "Review cross-cohort participant overlap", "Freeze cross-platform preprocessing/model before scoring"]
    }
    if name == "hugo":
        summary["not_yet_done"].append("Specify patient-level handling of Pt27A/Pt27B before evaluation")
    else:
        summary["not_yet_done"].append("Map Entrez IDs to gene symbols with a documented mapping version")
    return summary


def main():
    cfg = load_config()
    report = {name:audit_one(name, cfg) for name in ["hugo", "riaz"]}
    path = cfg["paths"]["processed"] / "external" / "input_audit.json"
    path.write_text(json.dumps(report, indent=2) + "\n")
    log.info("External input audit passed: %s", json.dumps({name:{k:v for k,v in s.items() if k not in ["source_sha256","not_yet_done"]} for name,s in report.items()}))


if __name__ == "__main__":
    main()
