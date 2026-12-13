"""Audit fixed external scores and partition AUROC by patient-pair origin.

For example, from the project root run
  python scripts/16_pairwise_auc.py --predictions results/tables/revision4/external/validation_predictions.tsv \
    --validation results/tables/revision4/external/validation.tsv --out secondary_auc.tsv

The descriptive within-study analysis weights studies by n_R * n_NR. Patients,
not pairs, are sampled with replacement within each study and outcome class.
The intervals condition on fixed predictions and the observed stratum sizes.
"""
import argparse
import csv
from pathlib import Path

import numpy as np

SEED, REPS = 718, 2000
STUDIES = ("hugo", "riaz", "gide")
METRICS = ("accuracy", "sensitivity", "specificity", "balanced_accuracy", "AUROC")


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--predictions", type=Path, required=True)
    parser.add_argument("--validation", type=Path, help="Optional archived metrics to check")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    rows = read(args.predictions)
    if len({(r["cohort"], r["sample"]) for r in rows}) != len(rows):
        raise ValueError("Duplicate study/sample key")
    cohort = np.array([r["cohort"] for r in rows])
    y = np.array([int(r["response"]) for r in rows])
    p = np.array([float(r["prob_responder"]) for r in rows])
    if set(cohort) != set(STUDIES) or set(y) != {0, 1} or not np.all((p >= 0) & (p <= 1)):
        raise ValueError("Expected three external cohorts, binary outcomes and finite probabilities")
    archive = {r["cohort"]: r for r in read(args.validation)} if args.validation else None
    rng = np.random.default_rng(SEED)
    results = []
    # Replay the original study order before the pooled draws, preserving its RNG stream.
    for name in (*STUDIES, "pooled"):
        studies = sorted(STUDIES) if name == "pooled" else [name]
        groups = [np.flatnonzero((cohort == c) & (y == outcome))
                  for c in studies for outcome in (0, 1)]
        if any(len(g) == 0 for g in groups):
            raise ValueError("Each study must contain both outcome classes")
        idx = np.concatenate(groups)
        draws = np.vstack([idx] + [np.concatenate([rng.choice(g, len(g)) for g in groups])
                                   for _ in range(REPS)])
        pos, neg = draws[:, y[idx] == 1], draws[:, y[idx] == 0]
        r, nr = pos.shape[1], neg.shape[1]
        tp, tn = (p[pos] >= .5).sum(axis=1), (p[neg] < .5).sum(axis=1)
        print(name, "R NR TP TN FP FN", r, nr, tp[0], tn[0], nr-tn[0], r-tp[0],
              "score range", p[idx].min(), p[idx].max())
        # Each draw retains the row order of strata. Score ties receive half credit.
        gap = p[pos][:, :, None] - p[neg][:, None, :]
        credit = (gap > 0) + .5 * (gap == 0)
        auc = credit.mean(axis=(1, 2))
        if archive is not None:
            a = archive[name]
            np.testing.assert_equal([int(a["n"]), int(a["responders"])], [r+nr, r])
            estimates = ((tp+tn)/(r+nr), tp/r, tn/nr, (tp/r+tn/nr)/2, auc)
            for key, values, baseline in zip(METRICS, estimates, (nr/(r+nr), 0, 1, .5, .5)):
                expected = [float(a[k]) for k in (key, key+"_lo", key+"_hi", "always_NR_"+key)]
                observed = [values[0], *np.percentile(values[1:], [2.5, 97.5]), baseline]
                np.testing.assert_allclose(observed, expected, rtol=0, atol=1e-12, err_msg=name+" "+key)
        masks = {name: np.ones((r, nr), dtype=bool)}
        if name == "pooled":
            same = cohort[pos[0]][:, None] == cohort[neg[0]][None, :]
            masks.update(within=same, across=~same)
            np.testing.assert_allclose(credit[:, same].sum(axis=1) + credit[:, ~same].sum(axis=1),
                                       auc * r * nr, rtol=0, atol=1e-10)
        for scope, mask in masks.items():
            scores = credit[:, mask].mean(axis=1)
            wins = (gap[0][mask] > 0).sum()
            ties = (gap[0][mask] == 0).sum()
            lo, hi = np.percentile(scores[1:], [2.5, 97.5])
            results.append([scope, mask.sum(), wins, ties, scores[0], lo, hi])
    with args.out.open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["scope", "pairs", "responder_higher", "tied", "AUROC", "AUROC_lo", "AUROC_hi"])
        writer.writerows(results)


if __name__ == "__main__":
    main()
