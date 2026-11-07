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
    lineage = cl.idxmax(axis=1)
    margin = cl.apply(lambda r: r.nlargest(2).diff().abs().iloc[-1], axis=1)

    label = lineage.copy()
    if len(states) == 2:
        cd8_means = adata.obs.groupby("leiden", observed=True)[[f"score_{s}" for s in states]].mean()
        for c in label.index[label == "CD8_T"]:
            label[c] = states[int(np.argmax(cd8_means.loc[c].to_numpy()))]

    ann = pd.DataFrame({"lineage": lineage, "cell_state": label, "top_margin_z": margin.round(2),
                        "n_cells": adata.obs["leiden"].value_counts().reindex(cl.index)})
    ann = pd.concat([ann, cl.round(2).add_prefix("z_")], axis=1)
    ann.index.name = "leiden"
    ann.to_csv(tabs / "cluster_annotation.tsv", sep="\t")
    low = ann.index[ann["top_margin_z"] < 0.25].tolist()
    if low:
        log.warning("clusters with ambiguous labels (top-2 margin < 0.25 z): %s - review by hand", low)

    adata.obs["cell_state"] = adata.obs["leiden"].map(label).astype("category")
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
