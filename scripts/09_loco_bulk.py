"""Step 9 - leave-one-cohort-out (LOCO) bulk model, as written in docs/PREREG_LOCO.md.

Train on three bulk cohorts, test on the fourth, rotate. Answers: is the single-cell -> bulk gap
the problem, or is response prediction from a bulk biopsy hard in general?

Input : data/processed/bulk/*, results/tables/signature_frozen.tsv
Output: results/tables/loco_metrics.tsv, loco_genes.tsv, loco_predictions.tsv,
        results/figures/fig11_loco.png
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

from common import get_logger, load_config, set_seed
from signature_core import _SK, rank_score

log = get_logger("09_loco")
COHORTS = ["hugo", "riaz", "gide", "liu"]
C_GRID = [0.003, 0.01, 0.03, 0.1, 0.3, 1.0]
N_GENES = 1000


def make_model(kind: str, C: float, seed: int) -> LogisticRegression:
    if kind == "L1":
        if _SK >= (1, 8):
            return LogisticRegression(l1_ratio=1.0, solver="liblinear", C=C, class_weight="balanced",
                                      max_iter=5000, random_state=seed)
        return LogisticRegression(penalty="l1", solver="liblinear", C=C, class_weight="balanced",
                                  max_iter=5000, random_state=seed)
    return LogisticRegression(C=C, class_weight="balanced", max_iter=5000, random_state=seed)  # L2 default


def fit_predict(kind, C, Xtr, ytr, Xte, seed):
    """Training-fold-only gene filter + z-scoring, then fit and predict."""
    keep = Xtr.columns[Xtr.mean() >= 0.5]
    genes = Xtr[keep].var().nlargest(N_GENES).index
    mu, sd = Xtr[genes].mean(), Xtr[genes].std().replace(0, 1)
    m = make_model(kind, C, seed).fit((Xtr[genes] - mu) / sd, ytr)
    return m.predict_proba((Xte[genes] - mu) / sd)[:, 1], pd.Series(m.coef_[0], index=genes)


def choose_C(kind, X, y, coh, seed):
    """Inner leave-one-cohort-out over the training cohorts only."""
    scores = {}
    for C in C_GRID:
        aucs = []
        for c in coh.unique():
            tr, te = coh != c, coh == c
            p, _ = fit_predict(kind, C, X[tr], y[tr], X[te], seed)
            aucs.append(roc_auc_score(y[te], p) if y[te].nunique() == 2 else np.nan)
        scores[C] = np.nanmean(aucs)
    return max(scores, key=scores.get), scores


def strat_auc(df, col):
    num = den = 0.0
    for _, g in df.groupby("cohort"):
        w = g.y.sum() * (1 - g.y).sum()
        num += w * roc_auc_score(g.y, g[col]); den += w
    return num / den


def main() -> None:
    cfg = load_config()
    seed = cfg["seed"]
    set_seed(seed)
    nb = cfg["validation"]["n_bootstrap_ci"]
    bulk, tabs, figs = cfg["paths"]["processed"] / "bulk", cfg["paths"]["tables"], cfg["paths"]["figures"]
    labels = pd.read_csv(bulk / "bulk_labels.tsv", sep="\t")
    sig = pd.read_csv(tabs / "signature_frozen.tsv", sep="\t")
    up = sig.loc[sig.direction == "up_in_R", "gene"].tolist()
    down = sig.loc[sig.direction == "down_in_R", "gene"].tolist()

    expr = {c: pd.read_csv(bulk / f"{c}_expr.tsv.gz", sep="\t", index_col=0) for c in COHORTS}
    common = sorted(set.intersection(*(set(e.index) for e in expr.values())))
    log.info("%d genes shared by all four cohorts", len(common))
    Xs, meta = [], []
    for c in COHORTS:
        lab = labels[labels.cohort == c].set_index("patient")
        lab = lab[lab.response.isin(["R", "NR"])]
        full = expr[c].T.loc[lab.index]
        ranks = full[common].rank(axis=1, pct=True)          # features: ranks among shared genes
        Xs.append(ranks)
        meta.append(pd.DataFrame({
            "cohort": c, "y": (lab.response == "R").astype(int).to_numpy(),
            # comparators: unchanged step-7 rules on each cohort's full matrix
            "Ayers": rank_score(full, [g for g in cfg["baselines"]["ayers_tcell_inflamed"] if g in full.columns], []).to_numpy(),
            "CD8A": rank_score(full, ["CD8A"], []).to_numpy(),
            "sc_signature": rank_score(full, up, down).to_numpy()}, index=lab.index))
    X, M = pd.concat(Xs), pd.concat(meta)
    X.index = M.index = [f"{c}:{p}" for c, p in zip(M.cohort, M.index)]

    gene_rows = []
    for kind in ["L1", "L2"]:
        M[f"LOCO_{kind}"] = np.nan
        for test in COHORTS:
            tr, te = M.cohort != test, M.cohort == test
            C, inner = choose_C(kind, X[tr], M.y[tr], M.cohort[tr], seed)
            p, coef = fit_predict(kind, C, X[tr], M.y[tr], X[te], seed)
            M.loc[te, f"LOCO_{kind}"] = p
            log.info("%s held-out %-4s: C=%.3g (inner %s) -> AUROC %.3f", kind, test, C,
                     {k: round(v, 2) for k, v in inner.items()}, roc_auc_score(M.y[te], p))
            if kind == "L1":
                nz = coef[coef != 0]
                gene_rows += [{"held_out": test, "C": C, "gene": g, "coef": v} for g, v in nz.items()]

    methods = ["LOCO_L1", "LOCO_L2", "Ayers", "CD8A", "sc_signature"]
    rng = np.random.default_rng(seed)
    rows, boots = [], {m: {c: [] for c in COHORTS + ["combined"]} for m in methods}
    groups = {c: [M.index[(M.cohort == c) & (M.y == k)].to_numpy() for k in (0, 1)] for c in COHORTS}
    for _ in range(nb):
        idx = np.concatenate([rng.choice(g, len(g)) for c in COHORTS for g in groups[c]])
        b = M.loc[idx]
        for m in methods:
            for c in COHORTS:
                bc = b[b.cohort == c]
                boots[m][c].append(roc_auc_score(bc.y, bc[m]))
            boots[m]["combined"].append(strat_auc(b, m))
    for c in COHORTS + ["combined"]:
        sub = M if c == "combined" else M[M.cohort == c]
        for m in methods:
            a = strat_auc(sub, m) if c == "combined" else roc_auc_score(sub.y, sub[m])
            lo, hi = np.percentile(boots[m][c], [2.5, 97.5])
            d = np.array(boots[m][c]) - np.array(boots["Ayers"][c])
            rows.append({"held_out": c, "method": m, "n": len(sub), "R": int(sub.y.sum()), "AUROC": a,
                         "CI_low": lo, "CI_high": hi,
                         "diff_vs_Ayers_CI": "" if m == "Ayers" else
                         "[{:.2f}, {:.2f}]".format(*np.percentile(d, [2.5, 97.5]))})
    met = pd.DataFrame(rows)
    met.to_csv(tabs / "loco_metrics.tsv", sep="\t", index=False)
    pd.DataFrame(gene_rows).to_csv(tabs / "loco_genes.tsv", sep="\t", index=False)
    M.to_csv(tabs / "loco_predictions.tsv", sep="\t")
    comb = met[met.held_out == "combined"].set_index("method")
    l1 = comb.loc["LOCO_L1"]
    log.info("\n%s", met.round(3).to_string(index=False))
    log.info("Rule 1 (bulk model transfers, CI low > 0.5): %s", l1.CI_low > 0.5)
    log.info("Rule 2 (beats Ayers, diff CI > 0): %s (diff CI %s)", l1.diff_vs_Ayers_CI.startswith("[") and
             float(l1.diff_vs_Ayers_CI.strip("[]").split(",")[0]) > 0, l1.diff_vs_Ayers_CI)

    # figure: AUROC by held-out cohort and method
    labels_ = {"sc_signature": "Single-cell signature (frozen)", "Ayers": "Ayers T-cell-inflamed",
               "CD8A": "CD8A", "LOCO_L1": "Bulk model, LASSO (LOCO)", "LOCO_L2": "Bulk model, ridge (LOCO)"}
    cols = {"sc_signature": "#1f77b4", "Ayers": "#2ca02c", "CD8A": "#d62728", "LOCO_L1": "#9467bd", "LOCO_L2": "#8c564b"}
    order = ["sc_signature", "Ayers", "CD8A", "LOCO_L1", "LOCO_L2"]
    fig, ax = plt.subplots(figsize=(9, 5.4))
    groups_x = COHORTS + ["combined"]
    w = 0.16
    for i, m in enumerate(order):
        d = met[met.method == m].set_index("held_out").loc[groups_x]
        x = np.arange(len(groups_x)) + (i - 2) * w
        ax.errorbar(x, d.AUROC, yerr=[d.AUROC - d.CI_low, d.CI_high - d.AUROC], fmt="o", ms=5,
                    color=cols[m], capsize=2, label=labels_[m])
    ax.axhline(0.5, ls="--", c="grey", lw=0.8)
    ax.set_xticks(range(len(groups_x)),
                  [f"{c.capitalize()}\n(n={int(met[(met.held_out == c)].n.iloc[0])})" for c in groups_x])
    ax.set(ylabel="AUROC on held-out cohort (95% CI)", ylim=(0, 1),
           title="Step 9 - leave-one-cohort-out: train on 3 bulk cohorts, test on the 4th")
    ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=3, frameon=False)
    for i, c in enumerate(groups_x):  # flag the empty LASSO model (constant prediction -> AUROC 0.5 exactly)
        if c != "combined" and not any(r["held_out"] == c for r in gene_rows):
            ax.annotate("LASSO kept\n0 genes", (i + w, 0.5), xytext=(i + w, 0.25), fontsize=7,
                        ha="center", arrowprops=dict(arrowstyle="->", lw=0.6))
    fig.tight_layout()
    fig.savefig(figs / "fig11_loco.png", dpi=200)


if __name__ == "__main__":
    main()
