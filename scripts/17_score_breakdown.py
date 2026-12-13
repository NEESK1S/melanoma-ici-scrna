"""Explain the fixed score by gene, without refitting or changing any predictions.

Run from the repository root after Step 6. Values on the logit scale add.
The diagnostic uses no response labels. It is descriptive and cannot identify
whether a difference between studies was biological or technical.
"""
import csv
import gzip
import json
from pathlib import Path

import numpy as np


def breakdown(root):
    tab = root / "results/tables"
    lock = json.loads((tab / "revision4/locked_model.json").read_text())
    features = lock["features"]
    ordered = [f["gene"] for f in features]
    mu, sd, weight = (np.array([f[k] for f in features]) for k in ("mean", "scale", "coefficient"))
    b = lock["intercept"]
    # Step 6 stores the mean of Hugo Pt27A/B under Pt27. In the output
    # table the sample alias is Pt27A. Always resolve IDs within studies.
    with (root / "data/processed/bulk/bulk_labels.tsv").open() as fh:
        aliases = {(r["cohort"], r["patient"]): r["sample"]
                   for r in csv.DictReader(fh, delimiter="\t")}
    with (tab / "revision4/external/validation_predictions.tsv").open() as fh:
        external = {(r["cohort"], r["sample"]): float(r["prob_responder"])
                    for r in csv.DictReader(fh, delimiter="\t")}
    used, rows = set(), []
    for cohort in ("liu", "hugo", "riaz", "gide"):
        with gzip.open(root / f"data/processed/bulk/{cohort}_expr.tsv.gz", "rt") as fh:
            rd = csv.reader(fh, delimiter="\t")
            ids = next(rd)[1:]
            genes = {row[0]: row[1:] for row in rd if row[0] in ordered}
        if len(ids) != len(set(ids)) or set(ordered) != set(genes):
            raise ValueError(f"Missing genes or duplicate subjects in {cohort}")
        x = np.array([genes[k] for k in ordered], float).T
        z = (x - mu) / sd
        scores = b + z @ weight
        if cohort == "liu":
            np.testing.assert_allclose(z.mean(0), 0, atol=1e-10)
            np.testing.assert_allclose(z.std(0), 1, atol=1e-10)
        else:
            keys = [(cohort, aliases[cohort, k]) for k in ids]
            saved = np.array([external[k] for k in keys])
            np.testing.assert_allclose(1 / (1 + np.exp(-scores)), saved, atol=1e-12, rtol=0)
            used.update(keys)
        contribution = z.mean(0) * weight
        np.testing.assert_allclose(b + contribution.sum(), scores.mean(), atol=1e-12)
        for j, symbol in enumerate(ordered):
            rows.append(dict(cohort=cohort, n=len(x), gene=symbol, mean_z=z[:, j].mean(),
                             coefficient=weight[j], mean_term=contribution[j],
                             intercept=b, mean_logit=scores.mean()))
    if used != set(external):
        raise ValueError("Mismatch with the archived external sample set")
    out = tab / "revision4/diagnostics/score_breakdown.tsv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print("Reproduced all external scores and checked the mean logit decomposition.", out)


if __name__ == "__main__":
    breakdown(Path(__file__).resolve().parents[1])
