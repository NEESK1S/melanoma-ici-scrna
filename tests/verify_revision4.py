"""Read-only numerical audit of the archived Step 12 revision 4 analysis.

Run python tests/verify_revision4.py from the checkout after Step 6. No model
is trained and no analysis script is imported. The original out-of-fold scores
are not archived, so the CV checks concern fold records, rankings and selection.
External probabilities are checked against the frozen equation and Step 6 data.
"""
import argparse
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.model_selection import RepeatedStratifiedKFold


ROOT = Path(__file__).resolve().parents[1]
COUNTS = {"liu": (118, 47), "hugo": (26, 14), "riaz": (51, 10), "gide": (41, 19)}
METRICS = ["accuracy", "sensitivity", "specificity", "balanced_accuracy", "AUROC"]
METHODS = (
    "Filter: ANOVA F (t-test)", "Filter: mutual information", "Filter: Spearman correlation",
    "Wrapper: recursive feature elimination", "Embedded: L1 logistic regression",
    "Embedded: elastic net", "Embedded: random forest", "Embedded: gradient boosted trees",
)
SIZES = range(5, 101, 5)


def check(valid, context):
    if not valid:
        raise AssertionError(context)


def close(actual, expected, context):
    np.testing.assert_allclose(np.asarray(actual, dtype=float), expected, rtol=1e-10, atol=1e-12,
                               equal_nan=False, err_msg=context)


def table(path, index=None):
    frame = pd.read_csv(path, sep="\t", keep_default_na=False, float_precision="round_trip")
    if index is not None:
        frame = frame.set_index(index)
        check(frame.index.is_unique, f"{path} duplicate keys")
    return frame


def input_hash(x, y):
    return sha256(x.assign(_response=y).to_csv(lineterminator="\n").encode()).hexdigest()


def inputs(bulk):
    labels = table(bulk / "bulk_labels.tsv")
    matrices, outcomes = {}, {}
    for c, (total, responders) in COUNTS.items():
        labs = labels.loc[labels.cohort == c].set_index("sample")
        check(labs.index.is_unique and labs.patient.is_unique and len(labs) == total, f"{c} patient count")
        check(labs.response.isin(["R", "NR"]).all() and
              labs.recist.isin(["CR", "PR"]).equals(labs.response == "R"), f"{c} labels")
        x = pd.read_csv(bulk / f"{c}_expr.tsv.gz", sep="\t", index_col=0,
                        keep_default_na=False).T.astype(float)
        # Step 6 keys the averaged Hugo Pt27 measurement by patient.
        if c == "hugo":
            check(labs.at["Pt27A", "patient"] == "Pt27", "Hugo Pt27 key")
            x = x.rename(index={"Pt27": "Pt27A"})
        check(x.columns.is_unique and x.index.is_unique and set(x.index) == set(labs.index),
              f"{c} expression/label keys")
        matrices[c] = x
        outcomes[c] = (labs.loc[x.index, "response"] == "R").to_numpy(dtype=int)
        check(outcomes[c].sum() == responders, f"{c} responders")
    return matrices, outcomes


def verify_spearman(x, y, genes, context):
    # With a binary response, absolute Spearman ranking is equivalent to a
    # ranking by standardized differences in mean ranks between the classes.
    ranks = x.rank(axis=0).to_numpy()
    score = np.abs(ranks[y == 1].mean(0) - ranks[y == 0].mean(0)) / ranks.std(axis=0)
    positions = x.columns.get_indexer(genes)
    check(np.all(positions >= 0), f"{context} Spearman gene pool")
    close(score[positions], np.sort(score)[::-1][:100], f"{context} Spearman top 100 scores")
    check(set(positions[:5]) == set(np.argsort(-score)[:5]), f"{context} Spearman top 5 genes")


def verify_cv(out, x, y):
    folds = table(out / "cv_folds.tsv", ["fold", "method", "n_genes"])
    ranks = table(out / "cv_ranked_lists.tsv", ["fold", "method"])
    check(set(folds.index) == set(product(range(50), METHODS, SIZES)), "8,000 fold records")
    check(set(ranks.index) == set(product(range(50), METHODS)), "400 gene lists")
    check(folds[METRICS].apply(lambda col: col.between(0, 1)).all().all(), "metric range")
    names = ranks.genes.map(json.loads).to_dict()
    split = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=718)
    for i, (train, test) in enumerate(split.split(x, y)):
        data = x.iloc[train]
        pool = data.var().nlargest(5000).index
        eligible = set(pool)
        for m in METHODS:
            genes = names[i, m]
            check(len(genes) == len(set(genes)) == 100 and set(genes) <= eligible,
                  f"fold {i}, {m}: invalid names or outside training variance filter")
        verify_spearman(data[pool], y[train], names[i, "Filter: Spearman correlation"], f"fold {i}")
        f = folds.loc[i]
        pos, neg = y[test].sum(), (1 - y[test]).sum()
        tp, tn = f.sensitivity * pos, f.specificity * neg
        units = np.array([tp, tn, 2 * pos * neg * f.AUROC])
        close(units, np.rint(units), f"fold {i} confusion counts and AUC grid")
        close(f.accuracy, (tp + tn) / len(test), f"fold {i} accuracy")
        close(f.balanced_accuracy, (f.sensitivity + f.specificity) / 2, f"fold {i} BA")

    summary = table(out / "cv_summary.tsv", ["method", "n_genes"])
    check(set(summary.index) == set(product(METHODS, SIZES)), "160 grid rows")
    summary = summary.sort_index()
    by_setting = folds.groupby(level=["method", "n_genes"])
    means = by_setting[METRICS].mean().round(3)
    se = (by_setting.balanced_accuracy.std(ddof=1) / np.sqrt(50)).round(4)
    close(summary[METRICS], means.to_numpy(), "CV means")
    close(summary.balanced_accuracy_se, se, "CV fold-based SE")
    for (method, size), row in summary.iterrows():
        selected = [set(names[i, method][:size]) for i in range(50)]
        jaccard = [len(a & b) / len(a | b) for i in range(0, 50, 5)
                   for a, b in combinations(selected[i:i+5], 2)]
        close(row.stability_jaccard, np.mean(jaccard), f"{method} k={size} stability")
    peak = means.balanced_accuracy.idxmax()
    cutoff = means.at[peak, "balanced_accuracy"] - se[peak]
    eligible = means.balanced_accuracy >= cutoff
    check(eligible.equals(summary.within_one_se), "one-SE eligibility")
    choice = min(means.index[eligible], key=lambda key: (key[1], -means.at[key, "AUROC"]))
    check(summary.index[summary.chosen].tolist() == [choice], "one-SE selection")
    large = table(out / "cv_larger_gene_lists.tsv")
    check(large.n_genes.tolist() == [150, 200, 300, 500], "secondary list sizes")
    close(large.balanced_accuracy, (large.sensitivity + large.specificity) / 2, "secondary BA")
    print(f"8,000 fold records, 400 ranked lists and 160 summaries verified. Peak {peak[0]} "
          f"({peak[1]}), cutoff {cutoff:.4f}, selected {choice[0]} ({choice[1]}).")
    return names, summary[summary.chosen].reset_index().iloc[0].to_dict()


def verify_fit(out, x, y):
    payload = (out / "locked_model.json").read_bytes()
    digest = sha256(payload).hexdigest()
    check(digest == (out / "locked_model.sha256").read_text().strip(), "lock checksum")
    fit = json.loads(payload)
    for key, filename in [("original", "12_v2_cohort_scaling.py"),
                          ("correction", "12_bulk_discovery_feature_selection.py")]:
        source = (ROOT / "scripts" / filename).read_bytes().replace(b"\r\n", b"\n")
        check(sha256(source).hexdigest() == fit["provenance"][key + "_sha256"], key + " source hash")
    check(fit["seed"] == 718 and fit["cohort"] == "liu" and fit["threshold"] == 0.5
          and (fit["n"], fit["responders"]) == COUNTS["liu"], "training design")
    check(x.shape[1] == fit["n_genes_common"] == 16517 and
          sha256("\n".join(x.columns).encode()).hexdigest() == fit["gene_coverage_sha256"],
          "common gene panel")
    check(input_hash(x, y) == fit["liu_input_sha256"], "Liu input hash")
    names, choice = verify_cv(out, x, y)
    check(fit["cv"] == choice and fit["method"] == choice["method"]
          and fit["n_genes"] == choice["n_genes"], "selection copied to lock")
    stats = table(out / "liu_preprocessing.tsv", "gene")
    check(len(stats) == fit["n_genes_analysed"] == 5000 and
          stats.index.equals(x.var().nlargest(5000).index), "full Liu variance filter")
    a = x[stats.index].to_numpy()
    close(stats["mean"], a.mean(axis=0), "Liu means")
    close(stats.scale, np.where(a.std(axis=0) == 0, 1, a.std(axis=0)), "Liu scales")
    close(stats.variance, a.var(axis=0, ddof=1), "Liu variances")
    frozen = table(out / "frozen_model.tsv")
    pd.testing.assert_frame_equal(frozen, pd.DataFrame(fit["features"]), check_exact=True)
    ranked = table(out / "top100_chosen_filter.tsv")
    k = fit["n_genes"]
    check(len(ranked) == 100 and ranked.gene.is_unique and
          frozen.gene.tolist() == ranked.gene[:k].tolist(), "gene order")
    check(fit["method"] == "Filter: Spearman correlation" and k == 5, "archived selection")
    verify_spearman(x[stats.index], y, ranked.gene, "full Liu")
    values = x[ranked.gene].to_numpy()
    direction = np.where(values[y == 1].mean(0) > values[y == 0].mean(0), "responders", "non-responders")
    check(np.array_equal(direction, ranked.higher_in) and
          np.array_equal(direction[:k], frozen.higher_in), "expression direction")
    cols = ["mean", "scale", "variance"]
    close(frozen[cols], stats.loc[frozen.gene, cols].to_numpy(), "frozen preprocessing")
    freq = [sum(g in names[i, fit["method"]][:k] for i in range(50)) / 50 for g in frozen.gene]
    close(frozen.selection_frequency_in_cv, freq, "gene selection frequencies")
    close([fit["always_NR"][m] for m in METRICS], [(y == 0).mean(), 0, 1, .5, .5], "Liu baseline")
    # The locked coefficients should approximately solve the balanced L2
    # logistic score equations (C=1, intercept unpenalized, tol=1e-4).
    z = (values[:, :k] - frozen["mean"].to_numpy()) / frozen.scale.to_numpy()
    beta = frozen.coefficient.to_numpy()
    probability = 1 / (1 + np.exp(-(z @ beta + fit["intercept"])))
    residual = (probability - y) * len(y) / (2 * np.bincount(y)[y])
    gradient = np.r_[z.T @ residual + beta, residual.sum()] / len(y)
    check(np.max(np.abs(gradient)) <= 1e-4, "balanced L2 logistic gradient")
    print(f"Spearman ranks verified in 50 folds and full Liu. Max |gradient| {max(abs(gradient)):.3g}.")
    print("Liu preprocessing, selected features, frequencies and lock verified.", digest)
    return fit, digest


def measures(y, p):
    positive, negative = p[y == 1], p[y == 0]
    sens, spec = (positive >= .5).mean(), (negative < .5).mean()
    # Count pairs directly, including comparisons across cohorts in the pooled analysis.
    delta = positive[:, None] - negative
    auc = (delta > 0).mean() + .5 * (delta == 0).mean()
    return [((p >= .5) == y).mean(), sens, spec, (sens + spec) / 2, auc]


def verify_archive(path, matrices, outcomes, fit, digest):
    archive = json.loads((path / "provenance.json").read_text())
    check(archive["model_sha256"] == digest and archive["seed"] == 718 and
          archive["bootstrap_replicates"] == 2000, "external provenance")
    pred, stats = table(path / "validation_predictions.tsv"), table(path / "validation.tsv")
    external = ["hugo", "riaz", "gide"]
    check(len(pred) == 118 and set(pred.cohort) == set(external)
          and stats.cohort.tolist() == [*external, "pooled"], "validation cohorts")
    features = pd.DataFrame(fit["features"]).set_index("gene")
    rng = np.random.default_rng(718)
    for c in stats.cohort:
        data = pred if c == "pooled" else pred[pred.cohort == c]
        y, p = data.response.to_numpy(), data.prob_responder.to_numpy()
        if c != "pooled":
            x = matrices[c].loc[:, features.index]
            check(x.index.tolist() == data["sample"].tolist() and np.array_equal(y, outcomes[c]),
                  f"{c} patients and responses")
            check(input_hash(x, y) == archive["inputs_sha256"][c], f"{c} input hash")
            z = (x.to_numpy() - features["mean"].to_numpy()) / features.scale.to_numpy()
            logit = fit["intercept"] + (z * features.coefficient.to_numpy()).sum(axis=1)
            np.testing.assert_allclose(p, 1 / (1 + np.exp(-logit)), rtol=0, atol=1e-12,
                                       equal_nan=False, err_msg=f"{c} probabilities")
        row = stats[stats.cohort == c].iloc[0]
        check(row.n == len(y) and row.responders == y.sum(), f"{c} class counts")
        close(row[METRICS], measures(y, p), f"{c} performance")
        close(row[["always_NR_" + key for key in METRICS]], [(y == 0).mean(), 0, 1, .5, .5],
              f"{c} always-NR baseline")
        strata = [np.flatnonzero((data.cohort.to_numpy() == group) & (y == label))
                  for group in sorted(set(data.cohort)) for label in (0, 1)]
        boot = []
        for _ in range(2000):
            indices = np.hstack([rng.choice(s, size=len(s), replace=True) for s in strata])
            boot.append(measures(y[indices], p[indices]))
        for suffix, quantile in [("_lo", .025), ("_hi", .975)]:
            close(row[[key + suffix for key in METRICS]], np.quantile(boot, quantile, axis=0),
                  f"{c} bootstrap {suffix}")
        print(f"{c}: n={len(y)}, predicted R={(p >= .5).sum()}, correct={((p >= .5) == y).sum()}, "
              f"accuracy={row.accuracy:.4f}, BA={row.balanced_accuracy:.4f}, AUROC={row.AUROC:.4f}")
    print("All 118 archived probabilities, 20 intervals and all always-NR metrics verified.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=ROOT / "results/tables/revision4")
    parser.add_argument("--bulk", type=Path, default=ROOT / "data/processed/bulk")
    args = parser.parse_args()
    matrices, outcomes = inputs(args.bulk)
    common = sorted(set.intersection(*(set(x.columns) for x in matrices.values())))
    fit, digest = verify_fit(args.results, matrices["liu"][common], outcomes["liu"])
    verify_archive(args.results / "external", matrices, outcomes, fit, digest)
