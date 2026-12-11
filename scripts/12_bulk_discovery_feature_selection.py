"""Step 12 (version 2). Bulk discovery (Liu) -> bulk validation (Hugo, Riaz, Gide).

Design requested by the instructor on 2026-12-11:
  * Discovery set: Liu et al. 2019 (118 patients). Every choice below is made on Liu only.
  * Several feature-selection methods are compared in parallel, each over a range of gene-list sizes.
  * Each (method, number of genes) is scored by repeated stratified 5-fold cross-validation inside Liu:
    accuracy, sensitivity, specificity (plus balanced accuracy and AUROC). Feature selection is redone
    inside every training fold, so the held-out fold never influences which genes are chosen
    (the "selection inside cross-validation" rule of Homework 3, Part C).
  * Selection rule (unchanged from version 1, fixed before any result): highest mean cross-validated
    balanced accuracy; among combinations within one standard error of the best, the fewest genes;
    remaining ties by higher AUROC.
  * The chosen method and size are refitted on all of Liu, frozen, and tested on the validation cohorts.

Version 2 (2026-12-11, afternoon) aligns the method list with the course material. Version 1 used five
methods chosen without reference to the lectures (t-test filter, L1, elastic net, random forest, SVM-RFE)
at five sizes; its script is 12_v1_bulk_discovery_five_methods.py and its results are results/tables/v1_bulkdisc_*.
Methods now cover the three families of Lecture 9, with the homework implementations where one exists:
  Filter    ANOVA F statistic (Lec 9; HW3 Part B/D; equals a t-test for two classes)
            Mutual information / information gain (Lec 9-10; HW3 Part B; n_neighbors=3 as in HW3)
            Spearman rank correlation with the label (Lec 9; correlation ranking as in Lec 12, van't Veer)
  Wrapper   Recursive feature elimination with logistic regression, 5 genes per step (HW3 Part D)
            + the gene-list size itself is chosen by cross-validated performance, in steps of 5 genes
              (Lec 12, van't Veer; Lec 10, Xing et al.)
  Embedded  L1-penalised logistic regression (Lec 9, 10, 13; HW3 Part D)
            Elastic net logistic regression (Lec 14)
            Random forest importance (Lec 13)
            Gradient boosted trees importance (Lec 13)
Also from HW3 Part A/D: variance filter to the 5,000 most variable genes (no labels), and the stability of
each selector (mean Jaccard similarity of the gene lists chosen in different folds).

Preprocessing: genes measured in all four cohorts; the 5,000 most variable genes in Liu; each cohort
standardised gene by gene with its own samples (no labels), because cohorts use different units.
Positive class = responder (complete or partial response).
"""
from __future__ import annotations

import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from scipy.stats import rankdata
from sklearn.ensemble import GradientBoostingClassifier, RandomForestClassifier
from sklearn.feature_selection import RFE, f_classif, mutual_info_classif
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1] if "__file__" in globals() else Path("/home/claude/melanoma-ici-scrna")
BULK = ROOT / "data" / "processed" / "bulk"
OUT = ROOT / "results" / "tables"
SEED = 718
KS = list(range(5, 105, 5))
N_HVG = 5000
DISC, VAL = "liu", ["hugo", "riaz", "gide"]
C_PATH = np.logspace(-2.5, 1.0, 15)
M = ["accuracy", "sensitivity", "specificity", "balanced_accuracy", "AUROC"]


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
    return X, y, list(hv), len(common)


# ---- feature-selection methods: each returns a score per gene (higher = better) ----------------------
def score_anova(X, y):
    return np.nan_to_num(f_classif(X, y)[0])


def score_mi(X, y):
    return mutual_info_classif(X, y, n_neighbors=3, random_state=SEED)


def score_spearman(X, y):
    R = np.apply_along_axis(rankdata, 0, X)
    R = (R - R.mean(0)) / (R.std(0) + 1e-12)
    ry = rankdata(y)
    yy = (ry - ry.mean()) / ry.std()
    return np.abs(R.T @ yy / len(y))


def _score_path(X, y, penalty):
    entry = np.full(X.shape[1], np.inf)
    last = np.zeros(X.shape[1])
    for i, C in enumerate(C_PATH):
        if penalty == "l1":
            m = LogisticRegression(penalty="l1", C=C, solver="liblinear", class_weight="balanced", max_iter=2000, random_state=SEED)
        else:
            m = LogisticRegression(penalty="elasticnet", l1_ratio=0.5, C=C, solver="saga", class_weight="balanced", max_iter=200, tol=1e-2, random_state=SEED)
        m.fit(X, y)
        last = np.abs(m.coef_.ravel())
        entry = np.where((last > 0) & np.isinf(entry), i, entry)
        if (last > 0).sum() >= max(KS) * 1.3:
            break
    return np.where(np.isinf(entry), 0.0, (len(C_PATH) - entry) + last / (last.max() + 1e-12))   # earlier entry first, then larger weight


def score_l1(X, y):
    return _score_path(X, y, "l1")


def score_enet(X, y):
    return _score_path(X, y, "elasticnet")


def score_rf(X, y):
    return RandomForestClassifier(n_estimators=500, class_weight="balanced", random_state=SEED, n_jobs=1).fit(X, y).feature_importances_


def score_gb(X, y):
    return GradientBoostingClassifier(n_estimators=200, max_depth=2, learning_rate=0.05, subsample=0.8, max_features="sqrt", random_state=SEED).fit(X, y).feature_importances_


def score_rfe(X, y):
    pre = np.argsort(-score_anova(X, y), kind="mergesort")[:300]       # as in HW3, RFE runs on a pre-filtered set
    r = RFE(classifier(), n_features_to_select=5, step=5).fit(X[:, pre], y)
    s = np.zeros(X.shape[1])
    s[pre] = r.ranking_.max() + 1 - r.ranking_                           # survived longer = higher score
    return s


METHODS = {
    "Filter: ANOVA F (t-test)": score_anova,
    "Filter: mutual information": score_mi,
    "Filter: Spearman correlation": score_spearman,
    "Wrapper: recursive feature elimination": score_rfe,
    "Embedded: L1 logistic regression": score_l1,
    "Embedded: elastic net": score_enet,
    "Embedded: random forest": score_rf,
    "Embedded: gradient boosted trees": score_gb,
}


def ranked(fn, X, y):
    """Gene indices, best first. Genes a method scores equally (for example exactly zero = not selected) are
    ordered by ANOVA F, so a list can always be completed to the requested size."""
    s = np.asarray(fn(X, y), dtype=float)
    return np.lexsort((-score_anova(X, y), -s))


def classifier():
    return LogisticRegression(penalty="l2", C=1.0, class_weight="balanced", max_iter=2000)


def metrics(y, p):
    pred = (p >= 0.5).astype(int)
    tp, tn = ((pred == 1) & (y == 1)).sum(), ((pred == 0) & (y == 0)).sum()
    sens, spec = tp / max((y == 1).sum(), 1), tn / max((y == 0).sum(), 1)
    return {"accuracy": (tp + tn) / len(y), "sensitivity": sens, "specificity": spec,
            "balanced_accuracy": (sens + spec) / 2, "AUROC": roc_auc_score(y, p) if len(set(y)) == 2 else np.nan}


def one_fold(f, tr, te, Xd, yd):
    rows, tops = [], {}
    for name, fn in METHODS.items():
        order = ranked(fn, Xd[tr], yd[tr])
        tops[name] = order[: max(KS) * 5]
        for k in KS:
            idx = order[:k]
            p = classifier().fit(Xd[tr][:, idx], yd[tr]).predict_proba(Xd[te][:, idx])[:, 1]
            rows.append({"fold": f, "method": name, "n_genes": k, **metrics(yd[te], p)})
    return rows, tops, (tr, te)


def jaccard(a, b):
    a, b = set(a), set(b)
    return len(a & b) / len(a | b)


def main(time_only=False):
    X, y, genes, n_common = load()
    Xd, yd = X[DISC].to_numpy(), y[DISC]
    print(f"discovery {DISC}: n={len(yd)} (R={yd.sum()}, NR={(1 - yd).sum()}), genes in all cohorts={n_common}, analysed={len(genes)}")
    cv = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=SEED)
    splits = list(cv.split(Xd, yd))
    if time_only:
        import time
        tr, te = splits[0]
        for name, fn in METHODS.items():
            t = time.time(); ranked(fn, Xd[tr], yd[tr]); print(f"{name}: {time.time() - t:.1f} s")
        return
    res = Parallel(n_jobs=2)(delayed(one_fold)(f, tr, te, Xd, yd) for f, (tr, te) in enumerate(splits))
    folds = pd.DataFrame([r for rows, _, _ in res for r in rows])
    OUT.mkdir(parents=True, exist_ok=True)
    folds.to_csv(OUT / "bulkdisc_cv_folds.tsv", sep="\t", index=False)
    g = folds.groupby(["method", "n_genes"])
    summ = g[M].mean().round(3)
    summ["balanced_accuracy_se"] = (g["balanced_accuracy"].std() / np.sqrt(g["balanced_accuracy"].count())).round(4)
    # stability (HW3 Part D): mean Jaccard similarity of the lists chosen in different folds of the same repeat
    stab = {}
    for name in METHODS:
        for k in KS:
            js = []
            for rep in range(10):
                L = [res[rep * 5 + i][1][name][:k] for i in range(5)]
                js += [jaccard(L[i], L[j]) for i in range(5) for j in range(i + 1, 5)]
            stab[(name, k)] = np.mean(js)
    summ["stability_jaccard"] = pd.Series(stab).round(3)
    summ = summ.reset_index()
    best = summ.loc[summ.balanced_accuracy.idxmax()]
    cand = summ[summ.balanced_accuracy >= best.balanced_accuracy - best.balanced_accuracy_se]
    chosen = cand.sort_values(["n_genes", "AUROC"], ascending=[True, False]).iloc[0]
    summ["chosen"] = (summ.method == chosen.method) & (summ.n_genes == chosen.n_genes)
    summ.to_csv(OUT / "bulkdisc_cv_summary.tsv", sep="\t", index=False)
    print(summ.pivot(index="method", columns="n_genes", values="balanced_accuracy").loc[list(METHODS)].to_string())
    bm = summ.loc[summ.groupby("method").balanced_accuracy.idxmax()].sort_values("balanced_accuracy", ascending=False)
    print("\nbest size per method:\n", bm[["method", "n_genes"] + M + ["stability_jaccard"]].to_string(index=False))
    print("\nbest by balanced accuracy:", best.method, int(best.n_genes), best.balanced_accuracy, "+/-", best.balanced_accuracy_se)
    print("within one SE of the best:", len(cand), "combinations:\n", cand[["method", "n_genes", "balanced_accuracy", "AUROC"]].to_string(index=False))
    print("CHOSEN (one-standard-error rule, fewest genes):", chosen.method, int(chosen.n_genes), {m: float(chosen[m]) for m in M}, "stability", chosen.stability_jaccard)

    # ---- sensitivity (does not change the choice): larger gene lists for the chosen method, same folds ---
    big = []
    for f, (rows, tops, (tr, te)) in enumerate(res):
        order = tops[chosen.method]
        for k in (150, 200, 300, 500):
            p = classifier().fit(Xd[tr][:, order[:k]], yd[tr]).predict_proba(Xd[te][:, order[:k]])[:, 1]
            big.append({"fold": f, "method": chosen.method, "n_genes": k, **metrics(yd[te], p)})
    big = pd.DataFrame(big).groupby(["method", "n_genes"])[M].mean().round(3).reset_index()
    big.to_csv(OUT / "bulkdisc_cv_larger_gene_lists.tsv", sep="\t", index=False)
    print("\nsensitivity, larger gene lists for the chosen method (not used for selection):\n", big.to_string(index=False))

    # ---- refit on all of Liu, freeze, test ----------------------------------------------------------
    k = int(chosen.n_genes)
    order = ranked(METHODS[chosen.method], Xd, yd)[:k]
    clf = classifier().fit(Xd[:, order], yd)
    sel = [genes[i] for i in order]
    freq = np.mean([[i in set(r[1][chosen.method][:k]) for i in order] for r in res], axis=0)
    mean_diff = Xd[yd == 1][:, order].mean(0) - Xd[yd == 0][:, order].mean(0)
    frozen = pd.DataFrame({"gene": sel, "coefficient": clf.coef_.ravel().round(4), "higher_in": np.where(mean_diff > 0, "responders", "non-responders"),
                           "selection_frequency_in_cv": freq.round(2)})
    frozen.to_csv(OUT / "bulkdisc_frozen_model.tsv", sep="\t", index=False)
    print("\nfrozen genes:\n", frozen.to_string(index=False), "\nintercept", round(float(clf.intercept_[0]), 4))
    rng = np.random.default_rng(SEED)
    out, preds = [], []
    for c in VAL:
        Xv, yv = X[c].to_numpy()[:, order], y[c]
        p = clf.predict_proba(Xv)[:, 1]
        m = metrics(yv, p)
        boot = {q: [] for q in M}
        for _ in range(2000):
            i = np.concatenate([rng.choice(np.where(yv == v)[0], (yv == v).sum()) for v in (0, 1)])
            for q, v in metrics(yv[i], p[i]).items():
                boot[q].append(v)
        row = {"cohort": c, "n": len(yv), "responders": int(yv.sum())}
        for q in M:
            lo, hi = np.percentile(boot[q], [2.5, 97.5])
            row[q], row[q + "_lo"], row[q + "_hi"] = round(m[q], 3), round(lo, 3), round(hi, 3)
        out.append(row)
        preds.append(pd.DataFrame({"cohort": c, "sample": X[c].index, "response": yv, "prob_responder": p}))
    val = pd.DataFrame(out)
    allp = pd.concat(preds)
    pooled = {q: float(v) for q, v in metrics(allp.response.to_numpy(), allp.prob_responder.to_numpy()).items()}
    strat = float(np.average(val.AUROC, weights=val.responders * (val.n - val.responders)))
    val.to_csv(OUT / "bulkdisc_validation.tsv", sep="\t", index=False)
    allp.to_csv(OUT / "bulkdisc_validation_predictions.tsv", sep="\t", index=False)
    print("\nvalidation (frozen model):\n", val.set_index("cohort").T.to_string())
    print("\npooled over 3 validation cohorts (n=%d):" % len(allp), {q: round(v, 3) for q, v in pooled.items()}, "| cohort-stratified AUROC", round(strat, 3))
    json.dump({"version": 2, "chosen_method": chosen.method, "n_genes": k, "genes": sel, "intercept": float(clf.intercept_[0]),
               "cv": {q: float(chosen[q]) for q in M}, "stability_jaccard": float(chosen.stability_jaccard),
               "pooled_validation": pooled, "stratified_AUROC": strat, "n_genes_common": n_common, "n_genes_analysed": len(genes),
               "selection_rule": "max mean CV balanced accuracy; within 1 SE choose fewest genes; ties by AUROC"},
              open(OUT / "bulkdisc_chosen.json", "w"), indent=1)


if __name__ == "__main__":
    main(time_only="--time" in sys.argv)
