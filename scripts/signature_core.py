"""Shared pieces of the signature: training pipeline and the bulk-compatible rank score.

Step 4 uses these to build and cross-validate the signature; step 7 will import
`rank_score` to score bulk tumours with exactly the same rule.

Everything inside `fit_signature` sees ONLY the training patients it is given:
gene filtering, scaling, choice of the L1 strength C, and stability selection.
That is what makes the leave-one-patient-out estimate honest.
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore", category=ConvergenceWarning)


import sklearn

_SK = tuple(int(x) for x in sklearn.__version__.split(".")[:2])


def _l1_model(C: float, seed: int) -> LogisticRegression:
    """Pure L1 (LASSO) logistic regression. scikit-learn >= 1.8 deprecates `penalty`
    and silently treats penalty='l1' with the default l1_ratio=0 as L2, so the
    spelling depends on the installed version."""
    if _SK >= (1, 8):
        return LogisticRegression(l1_ratio=1.0, solver="liblinear", C=C, max_iter=2000, random_state=seed)
    return LogisticRegression(penalty="l1", solver="liblinear", C=C, max_iter=2000, random_state=seed)


def prefilter(X: pd.DataFrame, min_mean: float, n_top: int) -> list[str]:
    """Label-free filter on the training patients: expressed, then most variable."""
    m = X.mean(axis=0)
    kept = X.loc[:, m >= min_mean]
    return kept.var(axis=0).nlargest(n_top).index.tolist()


def choose_C(Xs: np.ndarray, y: np.ndarray, grid, seed: int) -> tuple[float, dict]:
    """Inner leave-one-out over the training patients; pooled AUROC per C.
    Ties go to the smaller C (sparser model)."""
    n = len(y)
    scores = {}
    for C in sorted(grid):
        pred = np.zeros(n)
        for i in range(n):
            tr = np.arange(n) != i
            if len(np.unique(y[tr])) < 2:
                pred[i] = 0.5
                continue
            m = _l1_model(C, seed).fit(Xs[tr], y[tr])
            pred[i] = m.predict_proba(Xs[i : i + 1])[0, 1]
        scores[C] = roc_auc_score(y, pred) if len(np.unique(pred)) > 1 else 0.5
    best = max(scores.values())
    C = min(c for c, s in scores.items() if s == best)
    return C, scores


def fit_signature(X: pd.DataFrame, y: np.ndarray, p: dict, seed: int) -> dict:
    """Train on the given patients only. Returns the fitted model and the gene signature."""
    rng = np.random.default_rng(seed)
    feats = prefilter(X, p["min_mean_expr"], p["n_top_variance"])
    scaler = StandardScaler().fit(X[feats].to_numpy())
    Xs = scaler.transform(X[feats].to_numpy())
    C, c_scores = choose_C(Xs, y, p["C_grid"], seed)
    model = _l1_model(C, seed).fit(Xs, y)

    # stability selection: refit on stratified bootstrap resamples, count how often each gene is chosen
    pos, neg = np.where(y == 1)[0], np.where(y == 0)[0]
    counts = np.zeros(len(feats))
    coef_sum = np.zeros(len(feats))
    for _ in range(p["n_bootstrap"]):
        idx = np.concatenate([rng.choice(pos, len(pos)), rng.choice(neg, len(neg))])
        b = _l1_model(C, seed).fit(Xs[idx], y[idx]).coef_.ravel()
        counts += b != 0
        coef_sum += b
    freq = pd.Series(counts / p["n_bootstrap"], index=feats)
    mean_coef = pd.Series(coef_sum / p["n_bootstrap"], index=feats)

    ranked = freq[freq > 0].sort_values(ascending=False)
    chosen = ranked[ranked >= p["stability_threshold"]].index.tolist()
    if len(chosen) < p["min_genes"]:  # too few stable genes: take the most frequently chosen ones
        chosen = ranked.index[: p["min_genes"]].tolist()
    chosen = chosen[: p["max_genes"]]
    sig = pd.DataFrame({"gene": chosen,
                        "direction": ["up_in_R" if mean_coef[g] > 0 else "down_in_R" for g in chosen],
                        "selection_freq": [freq[g] for g in chosen],
                        "mean_coef": [mean_coef[g] for g in chosen]})
    return {"feats": feats, "scaler": scaler, "model": model, "C": C, "C_scores": c_scores,
            "signature": sig, "n_model_genes": int((model.coef_ != 0).sum())}


def predict_proba(fit: dict, X: pd.DataFrame) -> np.ndarray:
    return fit["model"].predict_proba(fit["scaler"].transform(X[fit["feats"]].to_numpy()))[:, 1]


def rank_score(X: pd.DataFrame, up: list[str], down: list[str]) -> pd.Series:
    """Within-sample score: percentile rank of each gene among ALL genes in that one sample,
    averaged over the signature (up genes minus down genes). Uses no other sample, so it is
    immune to scale differences between platforms and labs - the rule used on bulk cohorts."""
    ranks = X.rank(axis=1, pct=True)
    s = pd.Series(0.0, index=X.index)
    if up:
        s += ranks[[g for g in up if g in X.columns]].mean(axis=1)
    if down:
        s -= ranks[[g for g in down if g in X.columns]].mean(axis=1)
    return s


def stratified_bootstrap_auc(y: np.ndarray, scores: dict, n_boot: int, seed: int, ref: str | None = None):
    """95% CIs for AUROC of each score, and (optionally) for its difference vs `ref`, resampling patients."""
    rng = np.random.default_rng(seed)
    pos, neg = np.where(y == 1)[0], np.where(y == 0)[0]
    aucs = {k: [] for k in scores}
    diffs = {k: [] for k in scores if ref and k != ref}
    for _ in range(n_boot):
        idx = np.concatenate([rng.choice(pos, len(pos)), rng.choice(neg, len(neg))])
        a = {k: roc_auc_score(y[idx], s[idx]) for k, s in scores.items()}
        for k in aucs:
            aucs[k].append(a[k])
        for k in diffs:
            diffs[k].append(a[k] - a[ref])
    ci = {k: np.percentile(v, [2.5, 97.5]) for k, v in aucs.items()}
    dci = {k: np.percentile(v, [2.5, 97.5]) for k, v in diffs.items()}
    return ci, dci
