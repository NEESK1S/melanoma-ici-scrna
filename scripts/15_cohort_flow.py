"""Offline audit of the four bulk cohorts, Step 6 and revision 4 patient keys.

Run after harmonisation and scoring, using pandas, openpyxl and numpy.
python scripts/15_cohort_flow.py --repo /path/to/melanoma-ici-scrna > cohort_flow.tsv
Only the four-row summary goes to stdout. All checks and notes go to stderr.
"""
import argparse
import csv
import gzip
import hashlib
import json
import sys
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd


def check(ok, message):
    if not ok:
        raise ValueError(message)


def notes(*args):
    print(*args, file=sys.stderr)


def counts(values):
    return values.value_counts(dropna=False).sort_index().to_dict()


def main(repo):
    raw = repo / "data/raw"
    bulk = repo / "data/processed/bulk"
    rev = repo / "results/tables/revision4"
    manifest = repo / "scripts/bulk_validation_extensions/sources.json"
    for data in json.loads(manifest.read_text()):
        source = repo / data["path"]
        check(hashlib.sha256(source.read_bytes()).hexdigest() == data["sha256"], source)
    labels = pd.read_csv(bulk / "bulk_labels.tsv", sep="\t").set_index(["cohort", "patient"])
    predictions = pd.read_csv(rev / "external/validation_predictions.tsv", sep="\t")
    predictions = predictions.set_index(["cohort", "sample"])
    check(labels.index.is_unique and predictions.index.is_unique, "Duplicate cohort/patient keys")
    model = json.loads((rev / "locked_model.json").read_text())
    panel = pd.DataFrame(model["features"]).set_index("gene")
    gene_sets, rows = [], []

    def audit(cohort, unit, expr, retained, outcome, reasons):
        # retained maps eligible profile names to local patient IDs, one outcome per patient.
        check(expr.columns.is_unique and outcome.index.is_unique, cohort + " duplicate IDs")
        check(set(retained.values()) == set(outcome.index), cohort + " clinical mismatch")
        check(len(retained) + sum(reasons.values()) == expr.shape[1], cohort + " incomplete flow")
        record = labels.loc[cohort]
        check(set(record.index) == set(outcome.index), cohort + " patient mismatch")
        response = outcome.map(dict(CR="R", PR="R", SD="NR", PD="NR", PRCR="R"))
        check(response.notna().all() and (record.response == response.loc[record.index]).all(),
              cohort + " binary labels")
        check((record.recist == outcome.loc[record.index].replace({"PRCR": "PR"})).all(),
              cohort + " category mismatch")
        original = expr.loc[:, list(retained)]
        logged = np.log2(original + 1)
        expected = logged.T.groupby(pd.Series(retained)).mean().T
        # In this release only Gide has duplicate labels. Both are numerical codes
        # outside the common gene set. Compare against the first raw entry retained by Step 6.
        duplicate = expected.index.duplicated()
        if duplicate.any():
            notes(cohort, "duplicate gene labels", expected.index[duplicate].tolist())
            check(all(str(x).isdigit() for x in expected.index[duplicate]), "Duplicate symbols")
        expected = expected[~duplicate]
        saved = pd.read_csv(bulk / f"{cohort}_expr.tsv.gz", sep="\t", index_col=0)
        check(saved.shape == expected.shape and saved.index.is_unique and saved.columns.is_unique,
              cohort + " matrix dimensions")
        np.testing.assert_allclose(saved.loc[expected.index, expected.columns], expected,
                                   rtol=0, atol=0.000050001, equal_nan=False)
        gene_sets.append(set(saved.index))
        x = saved.loc[panel.index].T
        if cohort == "liu":
            np.testing.assert_allclose(x.mean(), panel["mean"])
            np.testing.assert_allclose(x.std(ddof=0), panel.scale)
        else:
            # The predictions file uses the first biopsy as the sample alias
            # for a patient whose expression was averaged over multiple biopsies.
            alias = record["sample"].to_dict()
            check(all(alias[patient] == patient or retained.get(alias[patient] + ".baseline") == patient
                      for patient in record.index), cohort + " sample alias")
            pred = predictions.loc[cohort].rename(index={s: p for p, s in alias.items()})
            check(set(pred.index) == set(x.index), cohort + " prediction IDs")
            check((pred.response == response.loc[pred.index].eq("R").astype(int)).all(), cohort + " outcomes")
            logits = ((x - panel["mean"]) / panel.scale) @ panel.coefficient + model["intercept"]
            np.testing.assert_allclose(1 / (1 + np.exp(-logits)), pred.loc[x.index].prob_responder, atol=1e-12)
        rows.append(dict(cohort=cohort, unit=unit, raw_profiles=expr.shape[1],
                         excluded_profiles=", ".join(f"{k}={v}" for k, v in reasons.items()),
                         retained_profiles=len(retained), patients=len(response), R=response.eq("R").sum(),
                         NR=response.eq("NR").sum(), raw_gene_rows=len(expr), processed_gene_rows=len(saved)))
        notes(cohort, "endpoint", counts(outcome))

    liu = raw / "liu"
    x = pd.read_csv(next(liu.glob("*MOESM3*.txt")), sep="\t", index_col=0).T
    t = pd.read_excel(next(liu.glob("*MOESM4*.xlsx")), header=2, index_col=0)
    t = t[t.index.astype(str).str.fullmatch(r"Patient\d+")]
    notes("Liu clinical patients", len(t), "without TPM", len(t.index.difference(x.columns)))
    check(t.index.is_unique, "Duplicate Liu patient")
    t = t.loc[x.columns]
    context = next(k for k in t if k.startswith("biopsyContext"))
    on = t[context].eq(4)
    mixed = ~on & t.BR.eq("MR")
    t = t.loc[~(on | mixed)]
    check(t[context].isin([1, 2, 3]).all() and t.daysBiopsyToPD1.le(0).all(), "Liu timing")
    notes("Liu retained contexts", counts(t[context]), "priorCTLA4", counts(t.priorCTLA4), "drug", counts(t.Tx))
    notes("Liu days before PD-1", t.daysBiopsyToPD1.abs().agg(["min", "median", "max"]).to_dict(),
          "day 0", t.daysBiopsyToPD1.eq(0).sum())
    audit("liu", "TPM", x, dict(zip(t.index, t.index)), t.BR, {"on-PD-1": on.sum(), "mixed": mixed.sum()})

    hugo = raw / "hugo"
    x = pd.read_excel(next(hugo.glob("*.xlsx")), index_col="Gene")
    with gzip.open(next(hugo.glob("*series_matrix*.gz")), "rt") as stream:
        meta = [r for r in csv.reader(stream, delimiter="\t") if r and r[0].startswith("!Sample_")]
    samples = next(r[1:] for r in meta if r[0] == "!Sample_title")
    attrs = [r[1:] for r in meta if r[0] == "!Sample_characteristics_ch1"]
    t = pd.DataFrame([dict(v.split(": ", 1) for v in row if ": " in v) for row in zip(*attrs)], index=samples)
    check(set(x.columns.str.split(".").str[0]) == set(t.index), "Hugo profile mismatch")
    t = t.loc[t["biopsy time"].eq("pre-treatment")]
    keep = {s + ".baseline": pid for s, pid in t["patient id"].items()}
    y = t.groupby("patient id")["anti-pd-1 response"]
    check(y.nunique().eq(1).all(), "Conflicting Hugo labels")
    notes("Hugo baseline repeats", counts(t["patient id"].value_counts()), "drug", counts(t.groupby("patient id").treatment.first()))
    audit("hugo", "FPKM", x, keep, y.first().map({"Complete Response": "CR", "Partial Response": "PR",
          "Progressive Disease": "PD"}), {"on-treatment": x.columns.str.endswith(".OnTx").sum()})

    riaz = raw / "riaz"
    x = pd.read_csv(next(riaz.glob("*fpkm.csv.gz")), index_col=0)
    h = pd.read_csv(next(riaz.glob("hgnc*.txt")), sep="\t", usecols=["entrez_id", "symbol"], dtype=str).dropna()
    symbols = dict(zip(h.entrez_id, h.symbol))
    x.index = [symbols.get(str(k), f"ENTREZ_{k}") for k in x.index]
    keep = {s: s.split("_")[0] for s in x if "_Pre_" in s}
    t = pd.read_csv(riaz / "bms038_clinical_data.csv", index_col="PatientID")
    notes("Riaz total expression patients", x.columns.str.split("_").str[0].nunique(),
          "clinical patients", len(t), "without pre expression", len(t.index.difference(keep.values())))
    t = t.loc[list(keep.values())]
    ne = t.BOR.eq("NE")
    check(t.loc[ne, "IBOR"].eq("DEATH PRIOR TO DISEASE ASSESSMENT").all(), "Unexpected NE reason")
    check((t.BOR.replace({"NE": "PD", "CR": "PRCR", "PR": "PRCR"}) == t.myBOR).all(), "Riaz recoding")
    notes("Riaz original BOR", counts(t.BOR), "prior treatment strata", counts(t.Cohort))
    audit("riaz", "FPKM", x, keep, t.myBOR, {"on-treatment": x.columns.str.contains("_On_").sum()})

    gide = raw / "gide"
    matrix = gide / "cancercell_normalized_counts_genenames.txt"
    with ZipFile(sorted(gide.glob("Gide_Quek*.zip"))[0]) as archive:
        name, = [s for s in archive.namelist() if s.endswith(matrix.name)]
        check(archive.read(name) == matrix.read_bytes(), "Gide archive differs")
    x = pd.read_csv(matrix, sep="\t", index_col="Gene").drop(columns=["ID", "Description"])
    keep = {s: s[:-4] for s in x if s.startswith("PD1_") and s.endswith("_PRE")}
    t = pd.read_excel(gide / "mmc2.xlsx", header=2, index_col="Patient no.")
    t.index = "PD1_" + t.index.astype(str)
    check(set(t.index[t["RNA Sequencing"].str.contains("PRE")]) == set(keep.values()), "Gide clinical IDs")
    notes("Gide Table S1", len(t), "without PRE", len(t.index.difference(keep.values())),
          "drug", counts(t.loc[list(keep.values()), "Treatment"]))
    audit("gide", "normalised counts", x, keep, t.loc[list(keep.values()), "Best RECIST response"].str.strip(),
          {"combination": x.columns.str.startswith("ipiPD1_").sum(),
           "monotherapy EDT": x.columns.str.fullmatch("PD1_[0-9]+_EDT").sum()})

    shared = set.intersection(*gene_sets)
    check(len(shared) == model["n_genes_common"] and not any(x.isdigit() for x in shared), "Gene intersection")
    check(len(labels) == sum(r["patients"] for r in rows) == len(predictions) + model["n"], "Total count")
    notes("Shared genes", len(shared), "reused local Hugo/Riaz IDs",
          len(labels.loc["hugo"].index.intersection(labels.loc["riaz"].index)))
    notes("Verified source hashes, Step 6 labels and all expression values, and external prediction alignment.")
    pd.DataFrame(rows).to_csv(sys.stdout, sep="\t", index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path.cwd())
    main(parser.parse_args().repo)
