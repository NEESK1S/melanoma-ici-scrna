"""Isolate the effect of scaling on the already reported external scores.

Run after Step 6. Refit the archived five-gene model on Liu and check its
external predictions against both reports. No files are written.
"""
import json
from pathlib import Path
import runpy

import numpy as np
import pandas as pd
from scipy.special import expit

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results/tables"


def read(path):
    return pd.read_csv(path, sep="\t", float_precision="round_trip")


def main():
    v2 = runpy.run_path(str(ROOT / "scripts/12_v2_cohort_scaling.py"))
    X, y, genes, n = v2["load"]()
    assert n == 16517
    A = X["liu"].to_numpy()
    b = y["liu"]
    idx = v2["ranked"](v2["score_spearman"], A, b)[:5]
    fit = v2["classifier"]().fit(A[:, idx], b)
    frozen = json.loads((TABLES / "revision4/locked_model.json").read_text())
    features = pd.DataFrame(frozen["features"]).set_index("gene")
    legacy = read(TABLES / "bulkdisc_frozen_model.tsv")
    assert [genes[j] for j in idx] == legacy.gene.tolist() == list(features.index)
    np.testing.assert_allclose(fit.coef_[0].round(4), legacy.coefficient)
    np.testing.assert_allclose(fit.coef_[0], features.coefficient, atol=1e-12, rtol=0)
    np.testing.assert_allclose(fit.intercept_[0], frozen["intercept"], atol=1e-12, rtol=0)
    assert frozen["threshold"] == 0.5
    archive = read(TABLES / "bulkdisc_validation_predictions.tsv")
    current = read(TABLES / "revision4/external/validation_predictions.tsv")
    correct = np.zeros(2, dtype=int)
    changed = 0
    for c in v2["VAL"]:
        old = fit.predict_proba(X[c].to_numpy()[:, idx])[:, 1]
        expr = pd.read_csv(ROOT / f"data/processed/bulk/{c}_expr.tsv.gz",
                           index_col=0, sep="\t").loc[features.index].T
        if c == "hugo":
            expr = expr.rename(index={"Pt27": "Pt27A"})
        z = (expr.loc[X[c].index] - features["mean"]) / features.scale
        fixed = expit(z.to_numpy() @ fit.coef_[0] + fit.intercept_[0])
        for df, prob in [(archive, old), (current, fixed)]:
            ref = df.loc[df.cohort == c].set_index("sample").loc[X[c].index]
            np.testing.assert_array_equal(ref.response.to_numpy(), y[c])
            np.testing.assert_allclose(prob, ref.prob_responder, atol=1e-12, rtol=0)
        n_correct = ((np.stack([old, fixed]) >= .5) == y[c]).sum(axis=1)
        correct += n_correct
        changed += int(((old >= .5) != (fixed >= .5)).sum())
        print(f"{c}: {n_correct[0]} vs {n_correct[1]} correct, revised score range "
              f"{fixed.min():.6f} to {fixed.max():.6f}")
    assert len(archive) == len(current) == 118 and correct.tolist() == [65, 53]
    print(f"Same fitted weights and threshold. Changed calls {changed}/118. Correct {correct.tolist()}.")


if __name__ == "__main__":
    main()
