"""Step 3 - which cell states differ between responders and non-responders?

Statistics are patient-level only (one value per pretreatment biopsy), never
cell-level, to avoid pseudoreplication. Python stand-in for the planned limma
pseudobulk analysis; the proportion test below is the check-in deliverable.

Input : data/processed/sc_annotated.h5ad
Output: results/tables/state_proportions_pre.tsv, state_association_pre.tsv
        data/processed/pseudobulk_pre.tsv.gz     (sample x gene mean log-expression, for step 4)
        results/figures/fig2_state_proportions_by_response.png
"""
from __future__ import annotations

import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

from common import get_logger, load_config

log = get_logger("03_association")


def main() -> int:
    cfg = load_config()
    figs, tabs, proc = cfg["paths"]["figures"], cfg["paths"]["tables"], cfg["paths"]["processed"]
    adata = sc.read_h5ad(proc / "sc_annotated.h5ad")

    keep = (adata.obs["timepoint"] == "pre") & adata.obs["response"].isin(["R", "NR"])
    if "sort" in adata.obs:  # enriched sorts would bias proportions
        keep &= adata.obs["sort"] == "CD45+"
    pre = adata[keep].copy()
    samples = pre.obs.groupby("sample", observed=True).agg(patient=("patient", "first"),
                                                           response=("response", "first"))
    log.info("pretreatment biopsies: %d (R=%d, NR=%d) from %d patients", len(samples),
             (samples.response == "R").sum(), (samples.response == "NR").sum(), samples.patient.nunique())

    # ---- per-biopsy cell-state proportions --------------------------------
    counts = pd.crosstab(pre.obs["sample"], pre.obs["cell_state"])
    props = counts.div(counts.sum(axis=1), axis=0)
    if {"CD8_memory_like", "CD8_exhausted"} <= set(props.columns):
        cd8 = counts["CD8_memory_like"] + counts["CD8_exhausted"]
        props["memory_like_share_of_CD8"] = (counts["CD8_memory_like"] / cd8.replace(0, np.nan))
    props = props.join(samples)
    props.to_csv(tabs / "state_proportions_pre.tsv", sep="\t")

    rows = []
    for state in [c for c in props.columns if c not in ("patient", "response")]:
        r = props.loc[props.response == "R", state].dropna()
        nr = props.loc[props.response == "NR", state].dropna()
        if len(r) < 2 or len(nr) < 2:
            continue
        stat, p = mannwhitneyu(r, nr, alternative="two-sided")
        rows.append({"cell_state": state, "median_R": r.median(), "median_NR": nr.median(),
                     "n_R": len(r), "n_NR": len(nr), "U": stat, "p": p})
    res = pd.DataFrame(rows)
    res["q_BH"] = multipletests(res["p"], method="fdr_bh")[1]
    res = res.sort_values("p")
    res.to_csv(tabs / "state_association_pre.tsv", sep="\t", index=False, float_format="%.4g")
    log.info("association (pretreatment, patient-level):\n%s", res.to_string(index=False))

    # ---- figure: one panel per state, R vs NR, one dot per biopsy ----------
    states = res["cell_state"].tolist()
    ncol = 4
    nrow = int(np.ceil(len(states) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(3.0 * ncol, 2.8 * nrow), squeeze=False)
    rng = np.random.default_rng(cfg["seed"])
    for ax, state in zip(axes.flat, states):
        for i, grp in enumerate(["R", "NR"]):
            v = props.loc[props.response == grp, state].dropna().to_numpy()
            ax.boxplot(v, positions=[i], widths=0.5, showfliers=False)
            ax.scatter(i + rng.uniform(-0.12, 0.12, len(v)), v, s=14,
                       color="#4C78A8" if grp == "R" else "#E45756", zorder=3)
        q = res.set_index("cell_state").loc[state, "q_BH"]
        ax.set_xticks([0, 1], ["R", "NR"])
        ax.set_title(f"{state}\nq = {q:.2g}", fontsize=9)
        ax.tick_params(labelsize=8)
    for ax in list(axes.flat)[len(states):]:
        ax.axis("off")
    fig.suptitle("Pretreatment cell-state proportions by response (one dot per biopsy)", fontsize=11)
    fig.tight_layout()
    fig.savefig(figs / "fig2_state_proportions_by_response.png", dpi=200)
    plt.close(fig)

    # ---- pseudobulk for step 4 (signature derivation) ----------------------
    X = pre.X
    means = []
    for s in samples.index:
        m = X[(pre.obs["sample"] == s).to_numpy()].mean(axis=0)
        means.append(np.asarray(m).ravel())
    pb = pd.DataFrame(np.vstack(means), index=samples.index, columns=pre.var_names)
    pb.to_csv(proc / "pseudobulk_pre.tsv.gz", sep="\t", float_format="%.4f")
    log.info("wrote pseudobulk: %d biopsies x %d genes", *pb.shape)
    return 0


if __name__ == "__main__":
    sys.exit(main())
