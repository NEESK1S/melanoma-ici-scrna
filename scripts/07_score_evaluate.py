"""Step 7 - external validation: score the FROZEN signature once on each bulk cohort.

Nothing is refit. Every cohort is scored with the same within-sample rank rule used
in step 4 (signature_core.rank_score), so lab and platform scale do not matter.
Baselines (Ayers T-cell-inflamed profile, CD8A, TCF7) use the same rule.

Primary endpoint (declared in step 4): AUROC of the signature rank score, per cohort.
Also reported: AUPRC, bootstrap 95% CIs, paired bootstrap CI of the difference vs Ayers
and vs TCF7, sensitivity/specificity/PPV/NPV at a label-free threshold (the cohort's
median score), a stable-disease-excluded sensitivity analysis, subgroups, overall
survival (signature-high vs -low), and a rank-saturation check.

Input : results/tables/signature_frozen.tsv, data/processed/bulk/*
Output: results/tables/external_*.tsv, results/figures/fig7_external_roc.png,
        fig8_external_forest.png, fig9_external_survival.png
"""
from __future__ import annotations

import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score, roc_curve

from common import get_logger, load_config, set_seed
from signature_core import rank_score, stratified_bootstrap_auc

log = get_logger("07_external")
METHODS = ["Signature (rank score)", "Ayers T-cell-inflamed", "CD8A", "TCF7"]
COLORS = {"Signature (rank score)": "#1f77b4", "Ayers T-cell-inflamed": "#2ca02c", "CD8A": "#d62728", "TCF7": "#ff7f0e"}


def score_cohort(expr: pd.DataFrame, sig: pd.DataFrame, cfg: dict) -> pd.DataFrame:
    X = expr.T  # patients x genes
    up = sig.loc[sig.direction == "up_in_R", "gene"].tolist()
    down = sig.loc[sig.direction == "down_in_R", "gene"].tolist()
    ayers = [g for g in cfg["baselines"]["ayers_tcell_inflamed"] if g in X.columns]
    missing = sorted(set(cfg["baselines"]["ayers_tcell_inflamed"]) - set(ayers))
    if missing:
        log.warning("Ayers profile: %d of %d genes present; missing %s", len(ayers),
                    len(cfg["baselines"]["ayers_tcell_inflamed"]), missing)
    return pd.DataFrame({"Signature (rank score)": rank_score(X, up, down),
                         "Ayers T-cell-inflamed": rank_score(X, ayers, []),
                         "CD8A": rank_score(X, ["CD8A"], []), "TCF7": rank_score(X, ["TCF7"], [])})


def metrics_for(y, scores: pd.DataFrame, n_boot, seed) -> list[dict]:
    S = {k: scores[k].to_numpy() for k in METHODS}
    ci, d_ay = stratified_bootstrap_auc(y, S, n_boot, seed, ref="Ayers T-cell-inflamed")
    _, d_tc = stratified_bootstrap_auc(y, S, n_boot, seed, ref="TCF7")
    rows = []
    for k in METHODS:
        s = S[k]
        thr = np.median(s)  # label-free operating point
        pred = s > thr
        tp, fp = (pred & (y == 1)).sum(), (pred & (y == 0)).sum()
        fn, tn = (~pred & (y == 1)).sum(), (~pred & (y == 0)).sum()
        rows.append({"method": k, "n": len(y), "R": int(y.sum()), "NR": int((1 - y).sum()),
                     "AUROC": roc_auc_score(y, s), "CI_low": ci[k][0], "CI_high": ci[k][1],
                     "AUPRC": average_precision_score(y, s), "prevalence": y.mean(),
                     "diff_vs_Ayers_CI": f"[{d_ay[k][0]:.2f}, {d_ay[k][1]:.2f}]" if k in d_ay else "",
                     "diff_vs_TCF7_CI": f"[{d_tc[k][0]:.2f}, {d_tc[k][1]:.2f}]" if k in d_tc else "",
                     "sens_at_median": tp / max(tp + fn, 1), "spec_at_median": tn / max(tn + fp, 1),
                     "PPV_at_median": tp / max(tp + fp, 1), "NPV_at_median": tn / max(tn + fn, 1)})
    return rows


def main() -> int:
    cfg = load_config()
    set_seed(cfg["seed"])
    v, seed = cfg["validation"], cfg["seed"]
    tabs, figs, bulk = cfg["paths"]["tables"], cfg["paths"]["figures"], cfg["paths"]["processed"] / "bulk"
    sig = pd.read_csv(tabs / "signature_frozen.tsv", sep="\t")
    labels = pd.read_csv(bulk / "bulk_labels.tsv", sep="\t")
    cohorts = [c for c in labels["cohort"].unique() if (bulk / f"{c}_expr.tsv.gz").exists()]
    log.info("frozen signature: %s; cohorts ready: %s", ", ".join(sig.gene), cohorts)

    all_scores, metric_rows, sens_rows, sat_rows, sub_rows, surv_rows = [], [], [], [], [], []
    for c in cohorts:
        expr = pd.read_csv(bulk / f"{c}_expr.tsv.gz", sep="\t", index_col=0)
        lab = labels[labels.cohort == c].set_index("patient").loc[expr.columns]
        present = [g for g in sig.gene if g in expr.index]
        if len(present) < len(sig):
            log.warning("%s: signature genes missing: %s", c, sorted(set(sig.gene) - set(present)))

        # rank saturation: where do signature genes sit within each sample?
        pct = expr.rank(axis=0, pct=True).loc[present]
        for g in present:
            sat_rows.append({"cohort": c, "gene": g, "median_within_sample_percentile": pct.loc[g].median(),
                             "IQR": pct.loc[g].quantile(0.75) - pct.loc[g].quantile(0.25)})
            if pct.loc[g].median() > v["saturation_warn_percentile"]:
                log.warning("%s: %s sits at the %.0fth percentile in a typical sample (rank saturation risk)",
                            c, g, 100 * pct.loc[g].median())

        sc = score_cohort(expr, sig, cfg)
        y = (lab["response"] == "R").astype(int).to_numpy()
        for r in metrics_for(y, sc, v["n_bootstrap_ci"], seed):
            metric_rows.append({"cohort": c, "analysis": "primary (R = CR/PR vs NR = SD/PD)", **r})
        if v["sensitivity_exclude_sd"] and (lab.recist == "SD").any():
            keep = (lab.recist != "SD").to_numpy()
            for r in metrics_for(y[keep], sc[keep], v["n_bootstrap_ci"], seed):
                sens_rows.append({"cohort": c, "analysis": "stable disease excluded", **r})

        # subgroups (only where both classes have >= 3 patients)
        for col in ("sex", "treatment"):
            if col in lab and lab[col].notna().any() and lab[col].nunique() > 1:
                for level, idx in lab.groupby(col).indices.items():
                    yy = y[idx]
                    if yy.sum() >= 3 and (1 - yy).sum() >= 3:
                        sub_rows.append({"cohort": c, "subgroup": f"{col} = {level}", "n": len(idx),
                                         "R": int(yy.sum()), "NR": int((1 - yy).sum()),
                                         "AUROC_signature": roc_auc_score(yy, sc["Signature (rank score)"].to_numpy()[idx])})

        # overall survival: signature-high vs -low (cohort median, label-free)
        if lab["os_days"].notna().sum() >= 10 and lab["os_event"].notna().any():
            from lifelines import CoxPHFitter, KaplanMeierFitter
            from lifelines.statistics import logrank_test
            d = pd.DataFrame({"time": lab["os_days"].to_numpy(), "event": lab["os_event"].to_numpy(),
                              "score": sc["Signature (rank score)"].to_numpy()}).dropna()
            d["high"] = (d["score"] > d["score"].median()).astype(int)
            lr = logrank_test(d.time[d.high == 1], d.time[d.high == 0], d.event[d.high == 1], d.event[d.high == 0])
            cph = CoxPHFitter().fit(d.assign(score_z=(d.score - d.score.mean()) / d.score.std())[["time", "event", "score_z"]],
                                    duration_col="time", event_col="event")
            hr = cph.summary.loc["score_z"]
            surv_rows.append({"cohort": c, "n": len(d), "events": int(d.event.sum()), "logrank_p": lr.p_value,
                              "HR_per_SD": hr["exp(coef)"], "HR_CI_low": hr["exp(coef) lower 95%"],
                              "HR_CI_high": hr["exp(coef) upper 95%"], "cox_p": hr["p"], "_d": d})

        sc = sc.assign(cohort=c, response=lab["response"].to_numpy(), recist=lab["recist"].to_numpy())
        all_scores.append(sc)

    scores = pd.concat(all_scores)
    scores.to_csv(tabs / "external_scores.tsv", sep="\t", float_format="%.4f")
    met = pd.DataFrame(metric_rows)
    # Combined across cohorts: cohort-STRATIFIED AUROC (each cohort's AUROC weighted by its number of
    # responder x non-responder pairs). Raw pooling would mix between-cohort score offsets (different
    # platforms and units) with real discrimination. Bootstrap resamples patients within cohort x class.
    if len(cohorts) > 1:
        rng = np.random.default_rng(seed)
        def strat_auc(df, k):
            num = den = 0.0
            for _, g in df.groupby("cohort"):
                yy = (g["response"] == "R").astype(int)
                if yy.nunique() < 2:
                    continue
                w = yy.sum() * (1 - yy).sum()
                num += w * roc_auc_score(yy, g[k]); den += w
            return num / den
        groups = [g.index.to_numpy() for _, g in scores.reset_index().groupby(["cohort", "response"])]
        flat = scores.reset_index(drop=True)
        boots = {k: [] for k in METHODS}
        for _ in range(v["n_bootstrap_ci"]):
            idx = np.concatenate([rng.choice(gi, len(gi)) for gi in groups])
            b = flat.iloc[idx]
            for k in METHODS:
                boots[k].append(strat_auc(b, k))
        diffs = {k: np.array(boots[k]) - np.array(boots["Ayers T-cell-inflamed"]) for k in METHODS}
        y_all = (flat["response"] == "R").astype(int)
        for k in METHODS:
            lo, hi = np.percentile(boots[k], [2.5, 97.5])
            dlo, dhi = np.percentile(diffs[k], [2.5, 97.5])
            met = pd.concat([met, pd.DataFrame([{
                "cohort": "combined", "analysis": "cohort-stratified AUROC (secondary)", "method": k,
                "n": len(flat), "R": int(y_all.sum()), "NR": int((1 - y_all).sum()),
                "AUROC": strat_auc(flat, k), "CI_low": lo, "CI_high": hi,
                "diff_vs_Ayers_CI": f"[{dlo:.2f}, {dhi:.2f}]" if k != "Ayers T-cell-inflamed" else ""}])])
    met.to_csv(tabs / "external_metrics.tsv", sep="\t", index=False, float_format="%.3f")
    pd.DataFrame(sens_rows).to_csv(tabs / "external_metrics_sd_excluded.tsv", sep="\t", index=False, float_format="%.3f")
    pd.DataFrame(sat_rows).to_csv(tabs / "external_saturation.tsv", sep="\t", index=False, float_format="%.3f")
    pd.DataFrame(sub_rows).to_csv(tabs / "external_subgroups.tsv", sep="\t", index=False, float_format="%.3f")
    surv = pd.DataFrame([{k: v_ for k, v_ in r.items() if k != "_d"} for r in surv_rows])
    surv.to_csv(tabs / "external_survival.tsv", sep="\t", index=False, float_format="%.3g")
    log.info("external validation (primary):\n%s",
             met[["cohort", "method", "n", "R", "NR", "AUROC", "CI_low", "CI_high", "AUPRC",
                  "diff_vs_Ayers_CI", "diff_vs_TCF7_CI"]].round(3).to_string(index=False))
    if sens_rows:
        log.info("stable disease excluded:\n%s",
                 pd.DataFrame(sens_rows)[["cohort", "method", "n", "AUROC", "CI_low", "CI_high"]].round(3).to_string(index=False))
    if len(surv):
        log.info("overall survival:\n%s", surv.round(3).to_string(index=False))

    # ---- figures ------------------------------------------------------------------------
    fig, axes = plt.subplots(1, len(cohorts), figsize=(5 * len(cohorts), 4.8), squeeze=False)
    for ax, c in zip(axes.flat, cohorts):
        s = scores[scores.cohort == c]
        y = (s["response"] == "R").astype(int)
        m = met[met.cohort == c].set_index("method")
        for k in METHODS:
            fpr, tpr, _ = roc_curve(y, s[k])
            ax.plot(fpr, tpr, color=COLORS[k], lw=2.4 if k.startswith("Signature") else 1.2,
                    label=f"{k}: {m.loc[k, 'AUROC']:.2f} [{m.loc[k, 'CI_low']:.2f}-{m.loc[k, 'CI_high']:.2f}]")
        ax.plot([0, 1], [0, 1], ls="--", c="grey", lw=0.8)
        ax.set(title=f"{c.capitalize()} (n = {len(s)}: {int(y.sum())} R / {int((1 - y).sum())} NR)",
               xlabel="False positive rate", ylabel="True positive rate")
        ax.legend(fontsize=7, loc="lower right")
    fig.suptitle("Step 7 - frozen signature on independent bulk cohorts (no refitting)", fontsize=11)
    fig.tight_layout()
    fig.savefig(figs / "fig7_external_roc.png", dpi=200)
    plt.close(fig)

    rows = met.copy()
    fig, ax = plt.subplots(figsize=(7, 0.42 * len(rows) + 1.5))
    labels_y = []
    for i, (_, r) in enumerate(rows.iterrows()):
        ax.errorbar(r.AUROC, i, xerr=[[r.AUROC - r.CI_low], [r.CI_high - r.AUROC]], fmt="o",
                    color=COLORS[r.method], ms=6 if r.method.startswith("Signature") else 4, capsize=2)
        labels_y.append(f"{r.cohort}: {r.method}")
    ax.axvline(0.5, ls="--", c="grey", lw=0.8)
    ax.set_yticks(range(len(rows)), labels_y, fontsize=8)
    ax.invert_yaxis()
    ax.set(xlim=(0, 1), xlabel="AUROC with 95% bootstrap CI (0.5 = chance)",
           title="External validation: AUROC by cohort and method")
    fig.tight_layout()
    fig.savefig(figs / "fig8_external_forest.png", dpi=200)
    plt.close(fig)

    if surv_rows:
        from lifelines import KaplanMeierFitter
        fig, axes = plt.subplots(1, len(surv_rows), figsize=(5 * len(surv_rows), 4.2), squeeze=False)
        for ax, r in zip(axes.flat, surv_rows):
            d = r["_d"]
            for grp, lbl, col in [(1, "signature high", "#1f77b4"), (0, "signature low", "#d62728")]:
                KaplanMeierFitter().fit(d.time[d.high == grp] / 30.44, d.event[d.high == grp],
                                        label=f"{lbl} (n={int((d.high == grp).sum())})").plot_survival_function(ax=ax, color=col)
            ax.set(title=f"{r['cohort'].capitalize()}: log-rank p = {r['logrank_p']:.3f}",
                   xlabel="Months", ylabel="Overall survival")
        fig.suptitle("Overall survival by frozen-signature score (split at cohort median)", fontsize=11)
        fig.tight_layout()
        fig.savefig(figs / "fig9_external_survival.png", dpi=200)
        plt.close(fig)
    log.info("done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
