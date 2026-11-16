"""Step 8 - the single pre-registered test on Riaz (docs/PREREG_RIAZ.md).

H1: a two-gene memory-like T-cell score (within-sample rank of LTB and CCR7) is higher in
responders (CR/PR) than non-responders (SD/PD) in Riaz pretreatment biopsies.
Primary: AUROC with a 2,000-resample class-stratified bootstrap CI; success = CI low > 0.5.

This hypothesis is POST-HOC (chosen after Hugo, Gide and Liu). Riaz is its only clean test.
Its values on Hugo / Gide / Liu are printed as descriptive context only - not evidence.

Input : data/processed/bulk/*, config prereg_riaz
Output: results/tables/riaz_prereg_primary.tsv, riaz_prereg_secondary.tsv,
        results/figures/fig10_riaz_prereg.png
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import logrank_test
from sklearn.metrics import average_precision_score, roc_auc_score, roc_curve

from common import get_logger, load_config, set_seed
from signature_core import rank_score, stratified_bootstrap_auc

log = get_logger("08_riaz_prereg")


def auc_row(y, s, n_boot, seed, **extra):
    ci, _ = stratified_bootstrap_auc(y.to_numpy(), {"s": s.to_numpy()}, n_boot, seed)
    return {**extra, "n": len(y), "R": int(y.sum()), "NR": int((1 - y).sum()),
            "AUROC": roc_auc_score(y, s), "CI_low": ci["s"][0], "CI_high": ci["s"][1],
            "AUPRC": average_precision_score(y, s), "prevalence": y.mean()}


def main() -> None:
    cfg = load_config()
    seed = cfg["seed"]
    set_seed(seed)
    pr, nb = cfg["prereg_riaz"], cfg["validation"]["n_bootstrap_ci"]
    bulk = cfg["paths"]["processed"] / "bulk"
    tabs, figs = cfg["paths"]["results"] / "tables", cfg["paths"]["results"] / "figures"
    labels = pd.read_csv(bulk / "bulk_labels.tsv", sep="\t")

    def h1(cohort):
        X = pd.read_csv(bulk / f"{cohort}_expr.tsv.gz", sep="\t", index_col=0).T
        missing = [g for g in pr["up"] if g not in X.columns]
        if missing:
            raise SystemExit(f"{cohort}: H1 genes missing {missing}")
        lab = labels[labels.cohort == cohort].set_index("patient").loc[X.index]
        keep = lab["response"].isin(["R", "NR"])
        return rank_score(X[keep], pr["up"], pr["down"]), lab[keep]

    # ---------------- primary: Riaz, exactly as pre-registered ----------------
    s, lab = h1("riaz")
    y = (lab["response"] == "R").astype(int)
    prim = auc_row(y, s, nb, seed, cohort="riaz", analysis="PRIMARY (pre-registered H1)")
    prim["success_criterion"] = f"CI_low > {pr['success_ci_low_above']}"
    prim["H1_supported"] = bool(prim["CI_low"] > pr["success_ci_low_above"])
    pd.DataFrame([prim]).to_csv(tabs / "riaz_prereg_primary.tsv", sep="\t", index=False)
    log.info("PRIMARY H1 on Riaz: AUROC %.3f [%.3f-%.3f], n=%d (R=%d) -> H1 %s",
             prim["AUROC"], prim["CI_low"], prim["CI_high"], prim["n"], prim["R"],
             "SUPPORTED" if prim["H1_supported"] else "NOT supported")

    # ---------------- secondary (pre-listed) ----------------
    rows = []
    for t, g in lab.groupby("treatment"):
        yy = (g["response"] == "R").astype(int)
        if yy.nunique() == 2:
            rows.append(auc_row(yy, s[g.index], nb, seed, cohort="riaz", analysis=f"subgroup: {t}"))
    nosd = lab["recist"] != "SD"
    rows.append(auc_row(y[nosd], s[nosd], nb, seed, cohort="riaz", analysis="SD excluded (CR/PR vs PD)"))
    # descriptive context on the cohorts the hypothesis was derived from (NOT evidence)
    for c in ["hugo", "gide", "liu"]:
        if (bulk / f"{c}_expr.tsv.gz").exists():
            sc, lc = h1(c)
            rows.append(auc_row((lc["response"] == "R").astype(int), sc, nb, seed, cohort=c,
                                analysis="descriptive only - hypothesis derived from this cohort"))
    sec = pd.DataFrame(rows)

    # survival on Riaz: log-rank (median split) and Cox HR per 1 SD of the H1 score
    sv = lab.assign(score=s).dropna(subset=["os_days", "os_event"])
    hi = sv["score"] >= sv["score"].median()
    lr = logrank_test(sv.os_days[hi], sv.os_days[~hi], sv.os_event[hi], sv.os_event[~hi])
    cph = CoxPHFitter().fit(pd.DataFrame({"time": sv.os_days, "event": sv.os_event,
                                          "z": (sv.score - sv.score.mean()) / sv.score.std()}),
                            "time", "event")
    hr = cph.summary.loc["z"]
    sec = pd.concat([sec, pd.DataFrame([{
        "cohort": "riaz", "analysis": "overall survival", "n": len(sv),
        "logrank_p": lr.p_value, "HR_per_SD": hr["exp(coef)"],
        "HR_CI_low": hr["exp(coef) lower 95%"], "HR_CI_high": hr["exp(coef) upper 95%"],
        "events": int(sv.os_event.sum())}])], ignore_index=True)
    sec.to_csv(tabs / "riaz_prereg_secondary.tsv", sep="\t", index=False)
    log.info("secondary:\n%s", sec.round(3).to_string(index=False))

    # ---------------- figure ----------------
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.5))
    fpr, tpr, _ = roc_curve(y, s)
    ax[0].plot(fpr, tpr, lw=2, label=f"LTB+CCR7  AUROC {prim['AUROC']:.2f} [{prim['CI_low']:.2f}-{prim['CI_high']:.2f}]")
    ax[0].plot([0, 1], [0, 1], "k--", lw=0.8)
    ax[0].set(xlabel="1 - specificity", ylabel="sensitivity",
              title=f"Riaz pre-registered test (n={prim['n']}, R={prim['R']})")
    ax[0].legend(loc="lower right", fontsize=8)
    for i, (resp, col) in enumerate([("NR", "#d62728"), ("R", "#1f77b4")]):
        v = s[lab["response"] == resp]
        ax[1].boxplot(v, positions=[i], widths=0.5, showfliers=False)
        ax[1].scatter(np.full(len(v), i) + np.random.default_rng(seed).uniform(-0.12, 0.12, len(v)), v, s=14, c=col)
    ax[1].set_xticks([0, 1], ["non-responder\n(SD/PD)", "responder\n(CR/PR)"])
    ax[1].set(ylabel="LTB+CCR7 within-sample rank score", title="Score by response")
    fig.suptitle("Step 8 - post-hoc hypothesis, single pre-registered test (docs/PREREG_RIAZ.md)", fontsize=10)
    fig.tight_layout()
    fig.savefig(figs / "fig10_riaz_prereg.png", dpi=200)


if __name__ == "__main__":
    main()
