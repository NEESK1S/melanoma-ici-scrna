"""Step 7c - clinical operating point and age subgroups (rigor-checklist items).

1. Operating point. Clinical use case: before starting anti-PD-1, flag patients unlikely to respond so
   oncologists can consider combination therapy or a trial instead. Wrongly flagging a real responder
   (taking away an effective drug) is the costlier error, so the rule is set for HIGH SENSITIVITY for
   responders: >= 90% of responders must stay above the cutoff.
   The cutoff is fixed on the DISCOVERY out-of-fold scores (19 patients) and expressed as a percentile
   of the score distribution, because rank scores from different platforms aren't on one absolute scale.
   The same percentile is then applied, unchanged, in each bulk cohort. Same rule for every method.
   PPV/NPV are reported at each cohort's own prevalence and at an assumed real-world response rate of 40%.

2. Age subgroups (<65 vs >=65). Age is recorded only in Hugo and Gide (67 patients), so this is
   descriptive. Sex and prior-ipilimumab subgroups are in external_subgroups.tsv (step 7);
   ancestry is not recorded in any cohort.

Output: results/tables/operating_point.tsv, age_subgroups.tsv; results/figures/fig12_operating_point.png
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

from common import get_logger, load_config, set_seed
from signature_core import rank_score

log = get_logger("07c_threshold_age")
MIN_SENS = 0.90
ASSUMED_PREV = 0.40
COHORTS = ["hugo", "riaz", "gide", "liu"]


def ppv_npv(sens, spec, prev):
    ppv = sens * prev / (sens * prev + (1 - spec) * (1 - prev)) if sens * prev + (1 - spec) * (1 - prev) else np.nan
    npv = spec * (1 - prev) / (spec * (1 - prev) + (1 - sens) * prev) if spec * (1 - prev) + (1 - sens) * prev else np.nan
    return ppv, npv


def op_stats(y, pos):
    """Test positive = 'likely responder' (score at/above cutoff)."""
    tp = int(((y == 1) & pos).sum()); fn = int(((y == 1) & ~pos).sum())
    tn = int(((y == 0) & ~pos).sum()); fp = int(((y == 0) & pos).sum())
    sens = tp / (tp + fn) if tp + fn else np.nan
    spec = tn / (tn + fp) if tn + fp else np.nan
    return tp, fn, tn, fp, sens, spec


def main() -> None:
    cfg = load_config()
    seed = cfg["seed"]
    set_seed(seed)
    rng = np.random.default_rng(seed)
    nb = cfg["validation"]["n_bootstrap_ci"]
    tabs, figs, bulk = cfg["paths"]["tables"], cfg["paths"]["figures"], cfg["paths"]["processed"] / "bulk"

    # ---- 1. cutoff percentile from discovery out-of-fold scores ----
    disc = pd.read_csv(tabs / "loocv_predictions.tsv", sep="\t")
    yd = (disc.response == "R").astype(int).to_numpy()
    methods = {"Single-cell signature": "Signature (rank score)", "Ayers T-cell score": "Ayers T-cell-inflamed",
               "CD8A": "CD8A"}
    pct_cut = {}
    for m, col in methods.items():
        s = disc[col].to_numpy()
        pr = pd.Series(s).rank(pct=True, method="max").to_numpy()   # percentile of each patient
        # highest percentile cutoff that keeps >= 90% of responders at or above it
        cands = sorted(set(pr[yd == 1]))
        ok = [c for c in cands if (pr[yd == 1] >= c).mean() >= MIN_SENS]
        cut = max(ok)
        pct_cut[m] = cut - 1 / len(s) / 2   # place the cutoff just below that patient's percentile
        _, _, _, _, se, sp = op_stats(yd, pr >= cut)
        log.info("%s: discovery cutoff at percentile %.2f (sens %.2f, spec %.2f on 19 patients)", m, pct_cut[m], se, sp)

    # ---- apply the same percentile in each bulk cohort ----
    labels = pd.read_csv(bulk / "bulk_labels.tsv", sep="\t")
    sig = pd.read_csv(tabs / "signature_frozen.tsv", sep="\t")
    up = sig.loc[sig.direction == "up_in_R", "gene"].tolist()
    down = sig.loc[sig.direction == "down_in_R", "gene"].tolist()
    rows, scored = [], []
    for c in COHORTS:
        X = pd.read_csv(bulk / f"{c}_expr.tsv.gz", sep="\t", index_col=0).T
        lab = labels[labels.cohort == c].set_index("patient")
        lab = lab[lab.response.isin(["R", "NR"])]
        X = X.loc[lab.index]
        sc = pd.DataFrame({
            "Single-cell signature": rank_score(X, up, down),
            "Ayers T-cell score": rank_score(X, [g for g in cfg["baselines"]["ayers_tcell_inflamed"] if g in X.columns], []),
            "CD8A": rank_score(X, ["CD8A"], [])}, index=lab.index)
        sc["y"] = (lab.response == "R").astype(int)
        sc["age"], sc["cohort"] = lab["age"], c
        scored.append(sc)
    S = pd.concat(scored)

    for m in methods:
        for c in COHORTS + ["all four"]:
            d = S if c == "all four" else S[S.cohort == c]
            # percentile computed within each cohort, then the discovery cutoff applied
            pos = (d.groupby("cohort")[m].rank(pct=True) >= pct_cut[m]).to_numpy()
            y = d.y.to_numpy()
            tp, fn, tn, fp, se, sp = op_stats(y, pos)
            bs = []
            idx_r, idx_n = np.where(y == 1)[0], np.where(y == 0)[0]
            for _ in range(nb):
                ir, inn = rng.choice(idx_r, len(idx_r)), rng.choice(idx_n, len(idx_n))
                bs.append((pos[ir].mean(), (~pos[inn]).mean()))
            bs = np.array(bs)
            prev = y.mean()
            ppv_c, npv_c = ppv_npv(se, sp, prev)
            ppv_a, npv_a = ppv_npv(se, sp, ASSUMED_PREV)
            rows.append({"method": m, "cohort": c, "cutoff_percentile": round(pct_cut[m], 3), "n": len(y),
                         "TP": tp, "FN": fn, "TN": tn, "FP": fp,
                         "sensitivity": se, "sens_CI": "[{:.2f}, {:.2f}]".format(*np.percentile(bs[:, 0], [2.5, 97.5])),
                         "specificity": sp, "spec_CI": "[{:.2f}, {:.2f}]".format(*np.percentile(bs[:, 1], [2.5, 97.5])),
                         "prevalence": prev, "PPV_at_cohort_prev": ppv_c, "NPV_at_cohort_prev": npv_c,
                         "PPV_at_40pct": ppv_a, "NPV_at_40pct": npv_a,
                         "share_flagged_nonresponder": 1 - pos.mean()})
    op = pd.DataFrame(rows)
    op.to_csv(tabs / "operating_point.tsv", sep="\t", index=False)
    log.info("\n%s", op[["method", "cohort", "n", "sensitivity", "sens_CI", "specificity", "spec_CI",
                         "PPV_at_40pct", "NPV_at_40pct", "share_flagged_nonresponder"]].round(2).to_string(index=False))

    # ---- 2. age subgroups ----
    A = S.dropna(subset=["age"]).copy()
    A["age_group"] = np.where(A.age >= 65, ">=65", "<65")
    arows = []
    for c, g in list(A.groupby("cohort")) + [("hugo + gide", A)]:
        for ag, h in g.groupby("age_group"):
            row = {"cohort": c, "age_group": ag, "n": len(h), "R": int(h.y.sum()), "NR": int((1 - h.y).sum()),
                   "median_age": h.age.median()}
            for m in methods:
                if h.y.nunique() < 2:
                    row[m] = np.nan
                    continue
                if c == "hugo + gide":   # cohort-stratified AUROC, weighted by R x NR pairs
                    num = den = 0.0
                    for _, k in h.groupby("cohort"):
                        if k.y.nunique() == 2:
                            w = k.y.sum() * (1 - k.y).sum()
                            num += w * roc_auc_score(k.y, k[m]); den += w
                    row[m] = num / den
                else:
                    row[m] = roc_auc_score(h.y, h[m])
            # 95% CI for the signature: bootstrap within cohort x class (keeps both classes in each cohort)
            grp = [k.index.to_numpy() for _, k in h.reset_index().groupby(["cohort", "y"])]
            hh = h.reset_index(drop=True)
            bs = []
            for _ in range(nb):
                b = hh.iloc[np.concatenate([rng.choice(gi, len(gi)) for gi in grp])]
                num = den = 0.0
                for _, k in b.groupby("cohort"):
                    if k.y.nunique() == 2:
                        w = k.y.sum() * (1 - k.y).sum()
                        num += w * roc_auc_score(k.y, k["Single-cell signature"]); den += w
                bs.append(num / den if den else np.nan)
            row["signature_CI"] = "[{:.2f}, {:.2f}]".format(*np.nanpercentile(bs, [2.5, 97.5]))
            arows.append(row)
    ag = pd.DataFrame(arows)
    ag.to_csv(tabs / "age_subgroups.tsv", sep="\t", index=False)
    log.info("age subgroups (descriptive):\n%s", ag.round(2).to_string(index=False))

    # ---- figure ----
    d = op[op.cohort != "all four"]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.4), sharey=True)
    cols = {"Single-cell signature": "#2a6fdb", "Ayers T-cell score": "#2e933c", "CD8A": "#8a8a8a"}
    for ax, metric, title in [(axes[0], "sensitivity", "Sensitivity: responders kept on therapy"),
                              (axes[1], "specificity", "Specificity: non-responders correctly flagged")]:
        for i, m in enumerate(methods):
            v = d[d.method == m].set_index("cohort").loc[COHORTS, metric]
            ax.bar(np.arange(4) + (i - 1) * 0.26, v, width=0.26, color=cols[m], label=m)
        ax.set_xticks(range(4), [c.capitalize() for c in COHORTS])
        ax.set_title(title, fontsize=11)
        ax.set_ylim(0, 1)
    axes[0].axhline(MIN_SENS, ls="--", c="k", lw=0.8)
    axes[0].text(-0.45, MIN_SENS + 0.015, "target 0.90", fontsize=8, ha="left")
    axes[0].set_ylabel("proportion")
    axes[1].legend(fontsize=8, loc="upper right")
    fig.suptitle("Cutoff fixed on discovery for >=90% sensitivity, applied unchanged to each cohort",
                 fontsize=11, weight="bold", x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(figs / "fig12_operating_point.png", dpi=200)


if __name__ == "__main__":
    main()
