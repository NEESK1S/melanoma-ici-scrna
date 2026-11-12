"""Step 3b - how well do PRE-SPECIFIED predictors separate responders in the 19 biopsies?

No model is fitted: each predictor is a fixed score whose direction comes from the
literature (Sade-Feldman 2018; Ayers 2017), so this is a first, honest discrimination
check before step 4 fits a signature. It is NOT validation - the same 19 biopsies
showed these differences in step 3, so the numbers are optimistic. External cohorts
(step 7) are the real test.

Input : results/tables/state_proportions_pre.tsv, data/processed/pseudobulk_pre.tsv.gz
Output: results/tables/prelim_auroc_pre.tsv, results/figures/fig3_prelim_roc.png
"""
from __future__ import annotations

import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score, roc_curve

from common import get_logger, load_config, set_seed

log = get_logger("03b_prespecified_auroc")
N_BOOT = 2000


def boot_ci(y, scores: dict, rng, ref: str):
    """Stratified bootstrap over biopsies: AUROC CI per score, and CI of the difference vs `ref`."""
    pos, neg = np.where(y == 1)[0], np.where(y == 0)[0]
    aucs = {k: [] for k in scores}
    diffs = {k: [] for k in scores if k != ref}
    for _ in range(N_BOOT):
        idx = np.concatenate([rng.choice(pos, len(pos)), rng.choice(neg, len(neg))])
        a = {k: roc_auc_score(y[idx], s[idx]) for k, s in scores.items()}
        for k in scores:
            aucs[k].append(a[k])
        for k in diffs:
            diffs[k].append(a[k] - a[ref])
    q = lambda v: np.percentile(v, [2.5, 97.5])
    return {k: q(v) for k, v in aucs.items()}, {k: q(v) for k, v in diffs.items()}


def main() -> int:
    cfg = load_config()
    set_seed(cfg["seed"])
    tabs, figs, proc = cfg["paths"]["tables"], cfg["paths"]["figures"], cfg["paths"]["processed"]

    props = pd.read_csv(tabs / "state_proportions_pre.tsv", sep="\t", index_col=0)
    pb = pd.read_csv(proc / "pseudobulk_pre.tsv.gz", sep="\t", index_col=0).loc[props.index]
    y = (props["response"] == "R").astype(int).to_numpy()

    ayers = [g for g in cfg["baselines"]["ayers_tcell_inflamed"] if g in pb.columns]
    log.info("Ayers genes found: %d / %d", len(ayers), len(cfg["baselines"]["ayers_tcell_inflamed"]))
    z = (pb[ayers] - pb[ayers].mean()) / pb[ayers].std(ddof=0)

    # every score oriented so that HIGHER = predicted responder (direction fixed in advance)
    scores = {
        "Memory-like share of CD8 (Sade-Feldman)": props["memory_like_share_of_CD8"].to_numpy(),
        "Exhausted CD8 fraction (lower = R)": -props["CD8_exhausted"].to_numpy(),
        "Ayers T-cell-inflamed score": z.mean(axis=1).to_numpy(),
        "CD8A expression": pb["CD8A"].to_numpy(),
        "TCF7 expression": pb["TCF7"].to_numpy(),
    }
    # Legacy score: unsigned mean z-expression, not the published weighted Ayers assay.
    # Preserve its archived table key for recovery checks, but label plots accurately.
    # Its low discovery AUC does not establish a biological cause or assay superiority.
    ref = "Ayers T-cell-inflamed score"
    rng = np.random.default_rng(cfg["seed"])
    ci, _ = boot_ci(y, scores, rng, ref)

    rows = []
    for k, s in scores.items():
        rows.append({"predictor": k, "AUROC": roc_auc_score(y, s), "CI_low": ci[k][0], "CI_high": ci[k][1]})
    res = pd.DataFrame(rows)
    res.to_csv(tabs / "prelim_auroc_pre.tsv", sep="\t", index=False, float_format="%.3f")
    log.info("pre-specified predictors, 19 pretreatment biopsies (%d R / %d NR):\n%s",
             y.sum(), (1 - y).sum(), res.round(3).to_string(index=False))

    fig, ax = plt.subplots(figsize=(5.2, 5.5))
    for k, s in scores.items():
        fpr, tpr, _ = roc_curve(y, s)
        r = res.set_index("predictor").loc[k]
        display_name = "Legacy unsigned Ayers-gene proxy" if k == ref else k
        ax.plot(fpr, tpr, lw=2 if k.startswith("Memory") or k == ref else 1.2,
                label=f"{display_name}: {r.AUROC:.2f} [{r.CI_low:.2f}-{r.CI_high:.2f}]")
    ax.plot([0, 1], [0, 1], ls="--", c="grey", lw=0.8)
    ax.set_xlabel("False positive rate")
    ax.set_ylabel("True positive rate")
    ax.set_title("Pre-specified predictors, discovery set only\n(19 pretreatment biopsies; optimistic, not validation)",
                 fontsize=10)
    fig.text(0.5, 0.01, "The legacy unsigned gene proxy is not the published weighted Ayers assay.\n"
             "These discovery-only scores do not establish clinical prediction or a mechanism.", ha="center", fontsize=7, color="dimgray")
    ax.legend(fontsize=7, loc="lower right")
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(figs / "fig3_prelim_roc.png", dpi=200)
    plt.close(fig)
    return 0


if __name__ == "__main__":
    sys.exit(main())
