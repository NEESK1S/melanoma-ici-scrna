"""Repeated nested validation within cohorts and leave-one-cohort-out validation."""

import warnings

import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold

from inputs import COHORTS
from metrics import SEED, auc, bootstrap_scores

C_GRID = (0.003, 0.01, 0.03, 0.1, 0.3, 1.0)
MODELS = ("L1", "L2")
REPEATS = 5


def training_transform(train, test):
    eligible = train.columns[train.mean() >= 0.5]
    genes = train[eligible].var().nlargest(1000).index
    center = train[genes].mean()
    scale = train[genes].std().replace(0, 1)
    return (train[genes] - center) / scale, (test[genes] - center) / scale


def fit_model(train, y, kind, penalty_strength):
    settings = {"penalty": "l1", "solver": "liblinear"} if kind == "L1" else {}
    model = LogisticRegression(
        C=penalty_strength, class_weight="balanced", max_iter=5000, random_state=SEED, **settings
    )
    with warnings.catch_warnings():
        warnings.simplefilter("error", ConvergenceWarning)
        return model.fit(train, y)


def fit_outer(train, y, test, inner_splits):
    if not train.index.intersection(test.index).empty:
        raise ValueError("Outer train/test patient overlap")
    inner_data = []
    for fit, validation in inner_splits:
        if np.intersect1d(fit, validation).size:
            raise ValueError("Inner train/validation patient overlap")
        fit_features, validation_features = training_transform(train.iloc[fit], train.iloc[validation])
        inner_data.append((fit_features, y.iloc[fit], validation_features, y.iloc[validation]))
    train_features, test_features = training_transform(train, test)
    for kind in MODELS:
        performance = []
        for strength in C_GRID:
            scores = []
            for fit_features, fit_labels, validation_features, validation_labels in inner_data:
                learner = fit_model(fit_features, fit_labels, kind, strength)
                scores.append(roc_auc_score(validation_labels, learner.predict_proba(validation_features)[:, 1]))
            performance.append(np.mean(scores))
        # The first maximum selects the smallest C on ties.
        strength = C_GRID[np.argmax(performance)]
        learner = fit_model(train_features, y, kind, strength)
        prediction = learner.predict_proba(test_features)[:, 1]
        yield kind, prediction, np.count_nonzero(learner.coef_)


def stratified_splits(features, y, folds, seed):
    return StratifiedKFold(folds, shuffle=True, random_state=seed).split(features, y)


def within_predictions(features, response):
    """Keep predictions in outer test-fold order, matching the published repeat AUROCs."""
    for repeat in range(REPEATS):
        for fit, holdout in stratified_splits(features, response, 5, SEED + repeat):
            train, test = features.iloc[fit], features.iloc[holdout]
            y_train = response.iloc[fit]
            inner = stratified_splits(train, y_train, 3, SEED)
            for kind, values, nonzero in fit_outer(train, y_train, test, inner):
                yield {
                    "kind": kind, "repeat": repeat, "train_n": len(train), "nonzero": nonzero,
                    "prediction": pd.Series(values, index=test.index),
                }


def cross_predictions(features, labels, target, archive):
    train_mask = labels.cohort != target
    train, test = features.loc[train_mask], features.loc[~train_mask]
    metadata = labels.loc[train_mask]
    inner = [
        (np.flatnonzero(metadata.cohort != cohort), np.flatnonzero(metadata.cohort == cohort))
        for cohort in metadata.cohort.unique()
    ]
    predictions = {}
    for kind, values, _ in fit_outer(train, metadata.y, test, inner):
        archived = archive.loc[test.index, f"LOCO_{kind}"].to_numpy()
        error = np.max(np.abs(values - archived))
        response = labels.loc[test.index, "y"]
        if error > 1e-5 or auc(response, values) != auc(response, archived):
            raise ValueError(f"{target}/{kind}: Step 9 predictions differ (max error {error:.3g})")
        predictions[kind] = values
    return predictions


def summarize(cohort, kind, response, within_fits, cross, comparators, seed, cross_train_n):
    y = response.to_numpy()
    folds = [fit for fit in within_fits if fit["kind"] == kind]
    by_repeat = []
    repeat_rows = []
    for repeat in range(REPEATS):
        scores = pd.concat([fit["prediction"] for fit in folds if fit["repeat"] == repeat])
        if not scores.index.is_unique or set(scores.index) != set(response.index):
            raise ValueError(f"{cohort}/{kind}: incomplete or duplicate holdout predictions")
        repeat_rows.append({
            "cohort": cohort, "kind": kind, "repeat": repeat,
            "AUROC": auc(response.loc[scores.index], scores),
        })
        by_repeat.append(scores)
    # Identical reduction order to the published groupby mean.
    within = pd.concat(by_repeat).groupby(level=0).mean().loc[response.index].to_numpy()
    scores = np.column_stack((within, cross, comparators))
    boot = bootstrap_scores(y, scores, seed)
    low, high = np.percentile(boot, [2.5, 97.5], axis=0)
    delta_low, delta_high = np.percentile(boot[:, 0] - boot[:, 1], [2.5, 97.5])
    within_auc, cross_auc, cd8a, ayers, signature = (auc(y, scores[:, j]) for j in range(5))
    repeat_auc = [row["AUROC"] for row in repeat_rows]
    return {
        "cohort": cohort, "kind": kind, "n": len(y), "R": int(y.sum()),
        "within_AUROC": within_auc, "within_CI_low": low[0], "within_CI_high": high[0],
        "cross_AUROC": cross_auc, "cross_CI_low": low[1], "cross_CI_high": high[1],
        "difference_within_minus_cross": within_auc - cross_auc,
        "difference_CI_low": delta_low, "difference_CI_high": delta_high,
        "within_repeat_AUROC_mean": np.mean(repeat_auc),
        "within_repeat_AUROC_min": min(repeat_auc), "within_repeat_AUROC_max": max(repeat_auc),
        "within_train_n_min": min(fit["train_n"] for fit in folds),
        "within_train_n_max": max(fit["train_n"] for fit in folds),
        "cross_train_n": cross_train_n, "CD8A_AUROC": cd8a,
        "Ayers_proxy_AUROC": ayers, "frozen_signature_AUROC": signature,
        "within_zero_coefficient_folds": sum(fit["nonzero"] == 0 for fit in folds),
    }, repeat_rows


def analyze(features, labels, archive):
    summaries, repeats = [], []
    for i, cohort in enumerate(COHORTS):
        print(f"Fitting within- and cross-cohort models for {cohort}", flush=True)
        response = labels.loc[labels.cohort == cohort, "y"]
        within = list(within_predictions(features.loc[response.index], response))
        cross = cross_predictions(features, labels, cohort, archive)
        comparators = archive.loc[response.index, ["CD8A", "Ayers", "sc_signature"]]
        for j, kind in enumerate(MODELS):
            summary, repeat_rows = summarize(
                cohort, kind, response, within, cross[kind], comparators,
                SEED + 10 * i + j, len(labels) - len(response),
            )
            summaries.append(summary)
            repeats.extend(repeat_rows)
    return {"within_cross_metrics": pd.DataFrame(summaries), "repeat_metrics": pd.DataFrame(repeats)}
