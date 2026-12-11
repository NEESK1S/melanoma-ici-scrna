"""Step 12. Bulk discovery (Liu) -> bulk validation (Hugo, Riaz, Gide).

Design requested by the instructor on 2026-12-11:
  * Discovery set: Liu et al. 2019 (118 patients). Every choice below is made on Liu only.
  * Several feature-selection methods are compared in parallel, each at several gene-list sizes.
  * Each (method, number of genes) is scored by repeated stratified 5-fold cross-validation inside Liu:
    accuracy, sensitivity, specificity (plus balanced accuracy and AUROC). Feature selection is redone
    inside every training fold, so the held-out fold never influences which genes are chosen.
  * Selection rule (fixed before running): highest mean cross-validated balanced accuracy
    (the mean of sensitivity and specificity); among combinations within one standard error of the best,
    the one with the fewest genes; remaining ties by higher AUROC.
  * The chosen method and size are refitted on all of Liu, frozen, and tested once on the three
    validation cohorts. Validation cohorts are never used to choose anything.

Preprocessing: genes measured in all four cohorts; the 2,000 most variable genes in Liu (no labels used);
each cohort standardised gene by gene with its own samples (no labels used), because cohorts use
different expression units.

Positive class = responder (complete or partial response).
"""
from __future__ import annotations

import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import ttest_ind
from sklearn.ensemble import RandomForestClassifier
from sklearn.feature_selection import RFE
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.svm import LinearSVC

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1] if "__file__" in globals() else Path("/home/claude/melanoma-ici-scrna")
BULK = ROOT / "data" / "processed" / "bulk"
OUT = ROOT / "results" / "tables"
SEED = 718
KS = [5, 10, 20, 50, 100]
N_HVG = 2000
DISC, VAL = "liu", ["hugo", "riaz", "gide"]
C_PATH = np.logspace(-2.5, 0.5, 16)


def load():
    lab = pd.read_csv(BULK / "bulk_labels.tsv", sep="\t")
    expr = {c: pd.read_csv(BULK / f"{c}_expr.tsv.gz", sep="\t", index_col=0) for c in [DISC] + VAL}
    common = sorted(set.intersection(*[set(e.index) for e in expr.values()]))
    X, y = {}, {}
    for c, e in expr.items():
        l = lab[lab.cohort == c].drop_duplicates("sample").set_index("sample")
        # one Hugo biopsy is named by patient in the expression file (Pt27) and by sample in the labels (Pt27A)
        by_patient = lab[lab.cohort == c].drop_duplicates("patient").set_index("patient")["sample"]
        e = e.rename(columns={x: by_patient[x] for x in e.columns if x not in l.index and x in by_patient.index})
        s = [x for x in e.columns if x in l.index]
        X[c] = e.loc[common, s].T.astype(float)
        y[c] = (l.loc[s, "response"] == "R").astype(int).to_numpy()
    hv = X[DISC].var().sort_values(ascending=False).index[:N_HVG]
    for c in X:
        d = X[c][hv]
        X[c] = ((d - d.mean()) / d.std(ddof=0).replace(0, 1)).fillna(0.0)
    return X, y, list(hv)


# ---- feature-selection methods: each returns gene indices ranked best first -------------------------
def rank_ttest(X, y):
    t = ttest_ind(X[y == 1], X[y == 0], equal_var=False).statistic
    return np.argsort(-np.abs(np.nan_to_num(t)))


def _rank_path(X, y, penalty, l1_ratio=None):
    entry = np.full(X.shape[1], np.inf)
    last = np.zeros(X.shape[1])
    for i, C in enumerate(C_PATH):
        if penalty == "l1":
            m = LogisticRegression(penalty="l1", C=C, solver="liblinear", class_weight="balanced", max_iter=2000, random_state=SEED)
        else:
            m = LogisticRegression(penalty="elasticnet", l1_ratio=l1_ratio, C=C, solver="saga", class_weight="balanced", max_iter=300, tol=1e-3, random_state=SEED)
        m.fit(X, y)
        coef = np.abs(m.coef_.ravel())
        entry = np.where((coef > 0) & np.isinf(entry), i, entry)
        last = coef
        if (coef > 0).sum() >= max(KS) * 1.5:
            break
    return np.lexsort((-last, entry))            # earliest entry on the path first, then larger weight


def rank_l1(X, y):
    return _rank_path(X, y, "l1")


def rank_enet(X, y):
    return _rank_path(X, y, "elasticnet", 0.5)


def rank_rf(X, y):
    m = RandomForestClassifier(n_estimators=500, class_weight="balanced", random_state=SEED, n_jobs=2).fit(X, y)
    return np.argsort(-m.feature_importances_)


def rank_rfe(X, y):
    pre = rank_ttest(X, y)[:500]                 # RFE on the 500 strongest univariate genes (speed), inside the fold
    r = RFE(LinearSVC(C=0.01, class_weight="balanced", max_iter=5000, random_state=SEED), n_features_to_select=1, step=0.1).fit(X[:, pre], y)
    return pre[np.argsort(r.ranking_, kind="stable")]


METHODS = {
    "Univariate t-test filter": rank_ttest,
    "L1-penalised logistic regression": rank_l1,
    "Elastic net logistic regression": rank_enet,
    "Random forest importance": rank_rf,
    "Recursive feature elimination (linear SVM)": rank_rfe,
}


def classifier():
    return LogisticRegression(penalty="l2", C=1.0, class_weight="balanced", max_iter=2000)


def metrics(y, p):
    pred = (p >= 0.5).astype(int)
    tp, tn = ((pred == 1) & (y == 1)).sum(), ((pred == 0) & (y == 0)).sum()
    sens, spec = tp / max((y == 1).sum(), 1), tn / max((y == 0).sum(), 1)
    return {"accuracy": (tp + tn) / len(y), "sensitivity": sens, "specificity": spec,
            "balanced_accuracy": (sens + spec) / 2, "AUROC": roc_auc_score(y, p) if len(set(y)) == 2 else np.nan}


def main():
    X, y, genes = load()
    Xd, yd = X[DISC].to_numpy(), y[DISC]
    print(f"discovery {DISC}: n={len(yd)} (R={yd.sum()}, NR={(1 - yd).sum()}), genes={len(genes)}")
    cv = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=SEED)
    rows = []
    for f, (tr, te) in enumerate(cv.split(Xd, yd)):
        for name, fn in METHODS.items():
            order = fn(Xd[tr], yd[tr])
            for k in KS:
                idx = order[:k]
                p = classifier().fit(Xd[tr][:, idx], yd[tr]).predict_proba(Xd[te][:, idx])[:, 1]
                rows.append({"fold": f, "method": name, "n_genes": k, **metrics(yd[te], p)})
        if f % 10 == 9:
            print("folds done:", f + 1, flush=True)
    folds = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    folds.to_csv(OUT / "bulkdisc_cv_folds.tsv", sep="\t", index=False)
    M = ["accuracy", "sensitivity", "specificity", "balanced_accuracy", "AUROC"]
    g = folds.groupby(["method", "n_genes"])
    summ = g[M].mean().round(3)
    summ["balanced_accuracy_se"] = (g["balanced_accuracy"].std() / np.sqrt(g["balanced_accuracy"].count())).round(4)
    summ = summ.reset_index()
    best = summ.loc[summ.balanced_accuracy.idxmax()]
    cand = summ[summ.balanced_accuracy >= best.balanced_accuracy - best.balanced_accuracy_se]
    chosen = cand.sort_values(["n_genes", "AUROC"], ascending=[True, False]).iloc[0]
    summ["chosen"] = (summ.method == chosen.method) & (summ.n_genes == chosen.n_genes)
    summ.to_csv(OUT / "bulkdisc_cv_summary.tsv", sep="\t", index=False)
    print(summ.to_string(index=False))
    print("\nbest by balanced accuracy:", best.method, int(best.n_genes), best.balanced_accuracy)
    print("CHOSEN (one-standard-error rule, fewest genes):", chosen.method, int(chosen.n_genes))

    # ---- sensitivity (does not change the choice): larger gene lists for the chosen method, same folds ---
    big = []
    for f, (tr, te) in enumerate(cv.split(Xd, yd)):
        order = METHODS[chosen.method](Xd[tr], yd[tr])
        for k in (200, 500, 1000, len(genes)):
            p = classifier().fit(Xd[tr][:, order[:k]], yd[tr]).predict_proba(Xd[te][:, order[:k]])[:, 1]
            big.append({"fold": f, "method": chosen.method, "n_genes": k, **metrics(yd[te], p)})
    big = pd.DataFrame(big).groupby(["method", "n_genes"])[M].mean().round(3).reset_index()
    big.to_csv(OUT / "bulkdisc_cv_larger_gene_lists.tsv", sep="\t", index=False)
    print("\nsensitivity, larger gene lists (not used for selection):\n", big.to_string(index=False))

    # ---- refit on all of Liu, freeze, test once ------------------------------------------------------
    order = METHODS[chosen.method](Xd, yd)[: int(chosen.n_genes)]
    clf = classifier().fit(Xd[:, order], yd)
    sel = [genes[i] for i in order]
    t = ttest_ind(Xd[yd == 1][:, order], Xd[yd == 0][:, order], equal_var=False).statistic
    frozen = pd.DataFrame({"gene": sel, "coefficient": clf.coef_.ravel().round(4), "higher_in": np.where(t > 0, "responders", "non-responders")})
    frozen.to_csv(OUT / "bulkdisc_frozen_model.tsv", sep="\t", index=False)
    print("\nfrozen genes:\n", frozen.to_string(index=False), "\nintercept", round(float(clf.intercept_[0]), 4))
    rng = np.random.default_rng(SEED)
    res, preds = [], []
    for c in VAL:
        Xv, yv = X[c].to_numpy()[:, order], y[c]
        p = clf.predict_proba(Xv)[:, 1]
        m = metrics(yv, p)
        boot = {k: [] for k in M}
        for _ in range(2000):
            i = np.concatenate([rng.choice(np.where(yv == v)[0], (yv == v).sum()) for v in (0, 1)])
            for k, v in metrics(yv[i], p[i]).items():
                boot[k].append(v)
        row = {"cohort": c, "n": len(yv), "responders": int(yv.sum())}
        for k in M:
            lo, hi = np.percentile(boot[k], [2.5, 97.5])
            row[k], row[k + "_lo"], row[k + "_hi"] = round(m[k], 3), round(lo, 3), round(hi, 3)
        res.append(row)
        preds.append(pd.DataFrame({"cohort": c, "sample": X[c].index, "response": yv, "prob_responder": p}))
    val = pd.DataFrame(res)
    allp = pd.concat(preds)
    pooled = metrics(allp.response.to_numpy(), allp.prob_responder.to_numpy())
    strat = np.average(val.AUROC, weights=val.responders * (val.n - val.responders))
    val.to_csv(OUT / "bulkdisc_validation.tsv", sep="\t", index=False)
    allp.to_csv(OUT / "bulkdisc_validation_predictions.tsv", sep="\t", index=False)
    print("\nvalidation (frozen model, tested once):\n", val.to_string(index=False))
    print("\npooled over 3 validation cohorts (n=%d):" % len(allp), {k: round(v, 3) for k, v in pooled.items()}, "| cohort-stratified AUROC", round(strat, 3))
    json.dump({"chosen_method": chosen.method, "n_genes": int(chosen.n_genes), "genes": sel, "intercept": float(clf.intercept_[0]),
               "cv": {k: float(chosen[k]) for k in M}, "pooled_validation": pooled, "stratified_AUROC": float(strat),
               "selection_rule": "max mean CV balanced accuracy; within 1 SE choose fewest genes; ties by AUROC"},
              open(OUT / "bulkdisc_chosen.json", "w"), indent=1)


if __name__ == "__main__":
    main()
