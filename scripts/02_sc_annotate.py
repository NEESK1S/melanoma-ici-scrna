"""Step 2 - label every cluster with an immune cell state.

Lineage is assigned per Leiden cluster from canonical marker scores; CD8 T-cell
clusters are then split into memory-like (TCF7+) vs exhausted, the two states
Sade-Feldman et al. linked to response. No response labels are used here.

Input : data/processed/sc_integrated.h5ad
Output: data/processed/sc_annotated.h5ad
        results/tables/cluster_annotation.tsv, cell_states.tsv
        results/figures/fig1c_umap_cell_states.png, fig1d_marker_dotplot.png
"""
from __future__ import annotations

import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

from common import get_logger, load_config, set_seed

log = get_logger("02_annotate")


def present(adata, genes):
    found = [g for g in genes if g in adata.var_names]
    return found


def score_sets(adata, sets: dict, seed: int) -> list[str]:
    cols = []
    for name, genes in sets.items():
        g = present(adata, genes)
        if not g:
            log.warning("no marker genes found for %s - skipped", name)
            continue
        sc.tl.score_genes(adata, g, score_name=f"score_{name}", random_state=seed)
        cols.append(name)
        log.info("%-16s markers used: %s", name, ", ".join(g))
    return cols


def main() -> int:
    cfg = load_config()
    set_seed(cfg["seed"])
    figs, tabs, proc = cfg["paths"]["figures"], cfg["paths"]["tables"], cfg["paths"]["processed"]
    adata = sc.read_h5ad(proc / "sc_integrated.h5ad")

    lineages = score_sets(adata, cfg["markers"], cfg["seed"])
    states = score_sets(adata, cfg["cd8_states"], cfg["seed"])

    # z-score each lineage score across cells so markers of different strength compare fairly
    z = pd.DataFrame({l: adata.obs[f"score_{l}"] for l in lineages}, index=adata.obs_names)
    z = (z - z.mean()) / z.std(ddof=0)
    cl = z.groupby(adata.obs["leiden"], observed=True).mean()

    # mean log-expression of gating genes per cluster
    g = cfg["gates"]
    def cmean(genes):
        genes = present(adata, genes)
        x = adata[:, genes].X
        x = x.toarray() if hasattr(x, "toarray") else np.asarray(x)
        return pd.Series(x.mean(axis=1), index=adata.obs_names).groupby(adata.obs["leiden"], observed=True).mean()
    cd3 = cmean(g["t_cell"]["genes"])
    foxp3 = cmean(g["treg"]["genes"])
    cd8 = cmean([g["cd8_vs_cd4"]["cd8"]])
    cd4 = cmean([g["cd8_vs_cd4"]["cd4"]])

    t_lineages = {"CD8_T", "CD4_T", "Treg"}
    lineage, margin = {}, {}
    for c in cl.index:
        if cd3[c] >= g["t_cell"]["min_mean"]:  # T cell: decide by gates, not by NK-overlapping scores
            if foxp3[c] >= g["treg"]["min_mean"]:
                lineage[c] = "Treg"
            elif max(cd8[c], cd4[c]) < g["cd8_vs_cd4"]["min_mean"]:
                lineage[c] = "T_other"
            else:
                lineage[c] = "CD8_T" if cd8[c] >= cd4[c] else "CD4_T"
            margin[c] = abs(cd8[c] - cd4[c])
        else:  # non-T: best marker score among non-T lineages
            r = cl.loc[c, [l for l in cl.columns if l not in t_lineages]]
            lineage[c] = r.idxmax()
            margin[c] = r.nlargest(2).diff().abs().iloc[-1]
    lineage, margin = pd.Series(lineage), pd.Series(margin)

    label = lineage.copy()
    if len(states) == 2:
        cd8_means = adata.obs.groupby("leiden", observed=True)[[f"score_{s}" for s in states]].mean()
        for c in label.index[label == "CD8_T"]:
            label[c] = states[int(np.argmax(cd8_means.loc[c].to_numpy()))]

    ann = pd.DataFrame({"lineage": lineage, "cell_state": label, "margin": margin.round(2),
                        "n_cells": adata.obs["leiden"].value_counts().reindex(cl.index),
                        "mean_CD3": cd3.round(1), "mean_FOXP3": foxp3.round(1),
                        "mean_CD8A": cd8.round(1), "mean_CD4": cd4.round(1)})
    ann = pd.concat([ann, cl.round(2).add_prefix("z_")], axis=1)
    ann.index.name = "leiden"
    ann.to_csv(tabs / "cluster_annotation.tsv", sep="\t")
    low = ann.index[(ann["lineage"].isin(["CD8_T", "CD4_T"])) & (ann["margin"] < 1.0)].tolist()
    if low:
        log.warning("T clusters with CD8A/CD4 means within 1.0: %s - review by hand", low)

    adata.obs["cell_state"] = adata.obs["leiden"].map(label).astype(str)

    # Ambiguous T clusters (CD8A ~ CD4): split cell by cell instead of labelling the whole
    # cluster, so a mixed CD4/CD8 cluster cannot inflate a CD8 state.
    amb = ann.index[(ann["lineage"].isin(["CD8_T", "CD4_T"])) & (ann["margin"] < 1.0)]
    if len(amb):
        x8 = adata[:, g["cd8_vs_cd4"]["cd8"]].X
        x4 = adata[:, g["cd8_vs_cd4"]["cd4"]].X
        x8 = np.asarray(x8.toarray() if hasattr(x8, "toarray") else x8).ravel()
        x4 = np.asarray(x4.toarray() if hasattr(x4, "toarray") else x4).ravel()
        cd8_state = {}
        if len(states) == 2:
            cd8_means = adata.obs.groupby("leiden", observed=True)[[f"score_{s}" for s in states]].mean()
            cd8_state = {c: states[int(np.argmax(cd8_means.loc[c].to_numpy()))] for c in amb}
        for c in amb:
            m = (adata.obs["leiden"] == c).to_numpy()
            lab = np.where(x8[m] > x4[m], cd8_state.get(c, "CD8_T"),
                  np.where(x4[m] > x8[m], "CD4_T", "T_mixed"))
            adata.obs.loc[m, "cell_state"] = lab
            ann.loc[c, "cell_state"] = "split by cell: " + ", ".join(
                f"{k} {v}" for k, v in pd.Series(lab).value_counts().items())
            log.info("cluster %s split by cell: %s", c, ann.loc[c, "cell_state"])
        ann.to_csv(tabs / "cluster_annotation.tsv", sep="\t")
    adata.obs["cell_state"] = adata.obs["cell_state"].astype("category")
    adata.obs[["sample", "patient", "timepoint", "response", "leiden", "cell_state"]].to_csv(
        tabs / "cell_states.tsv", sep="\t")
    log.info("cell states:\n%s", adata.obs["cell_state"].value_counts().to_string())

    fig = sc.pl.umap(adata, color="cell_state", legend_loc="on data", legend_fontsize=7,
                     title="Immune cell states (all biopsies)", show=False, return_fig=True)
    fig.savefig(figs / "fig1c_umap_cell_states.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    markers = {k: present(adata, v) for k, v in {**cfg["markers"], **cfg["cd8_states"]}.items()}
    markers = {k: v for k, v in markers.items() if v}
    dp = sc.pl.dotplot(adata, markers, groupby="cell_state", show=False, return_fig=True)
    dp.savefig(figs / "fig1d_marker_dotplot.png", dpi=200, bbox_inches="tight")
    plt.close("all")

    adata.write_h5ad(proc / "sc_annotated.h5ad", compression="gzip")
    log.info("wrote %s", proc / "sc_annotated.h5ad")
    return 0


if __name__ == "__main__":
    sys.exit(main())
