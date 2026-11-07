"""Step 1 - load GSE120575, QC, normalise, Harmony-integrate, cluster.

Input : data/raw/sade_feldman/*TPM*.txt.gz, *patient_ID*.txt.gz
Output: data/processed/sc_integrated.h5ad
        results/tables/qc_per_sample.tsv
        results/figures/fig1a_qc.png, fig1b_umap_overview.png
"""
from __future__ import annotations

import sys
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import re

import numpy as np
import pandas as pd
import scanpy as sc

from common import get_logger, load_config, set_seed
from io_sade_feldman import read_expression, read_patient_table

log = get_logger("01_qc_integrate")


def find_one(folder: Path, pattern: str) -> Path:
    hits = sorted(folder.glob(pattern))
    if not hits:
        raise FileNotFoundError(f"no file matching {pattern} in {folder}; run scripts/00_download.py first")
    return hits[0]


def main() -> int:
    cfg = load_config()
    set_seed(cfg["seed"])
    q = cfg["qc"]
    raw = cfg["paths"]["raw"] / "sade_feldman"
    figs, tabs = cfg["paths"]["figures"], cfg["paths"]["tables"]

    X, cells, genes, sample_line = read_expression(find_one(raw, "*TPM*"), min_cells=q["min_cells_per_gene"])
    meta = read_patient_table(find_one(raw, "*patient_ID*"))

    adata = ad.AnnData(X=X)
    adata.obs_names = cells
    adata.var_names = genes
    adata.var_names_make_unique()

    # ---- attach metadata; every cell must be labelled ----------------------
    shared = adata.obs_names.intersection(meta.index)
    log.info("cells with metadata: %d / %d", len(shared), adata.n_obs)
    if len(shared) < 0.95 * adata.n_obs:
        raise ValueError("fewer than 95% of cells matched the patient table - check the file versions")
    adata = adata[shared].copy()
    adata.obs = adata.obs.join(meta)
    # The expression file marks extra sorts (e.g. Post_P4_T_enriched); the patient file does not.
    # Enriched sorts distort cell-type proportions, so record the sort for every cell.
    adata.obs["sort"] = "CD45+"
    if sample_line is not None:
        lab = dict(zip(cells, sample_line))
        expr_lab = pd.Series([lab[c] for c in adata.obs_names], index=adata.obs_names)
        enriched = expr_lab.str.extract(r"_(T|myeloid)_enriched$", flags=re.IGNORECASE)[0]
        adata.obs.loc[enriched.notna(), "sort"] = enriched[enriched.notna()] + "_enriched"
        base = expr_lab.str.replace(r"_(T|myeloid)_enriched$", "", regex=True, flags=re.IGNORECASE)
        agree = (base == adata.obs["sample"]).mean()
        log.info("biopsy labels agree between files for %.1f%% of cells (after removing sort suffix)", 100 * agree)
        log.info("sort fractions:\n%s", pd.crosstab(adata.obs["sort"], adata.obs["timepoint"]).to_string())

    # ---- scale check: GEO values may already be log-transformed ------------
    vmax = float(adata.X.max())
    if vmax > 50:
        log.info("max value %.1f -> treating as linear TPM, applying log1p", vmax)
        sc.pp.log1p(adata)
        adata.uns["input_scale"] = "linear TPM, log1p applied"
    else:
        log.info("max value %.1f -> values already log-scale, used as is", vmax)
        adata.uns["input_scale"] = "already log-scale (as deposited)"

    # ---- QC -----------------------------------------------------------------
    sc.pp.calculate_qc_metrics(adata, percent_top=None, log1p=False, inplace=True)
    n0_cells, n0_genes = adata.n_obs, adata.n_vars
    sc.pp.filter_cells(adata, min_genes=q["min_genes_per_cell"])
    sc.pp.filter_genes(adata, min_cells=q["min_cells_per_gene"])
    log.info("QC: cells %d -> %d, genes %d -> %d", n0_cells, adata.n_obs, n0_genes, adata.n_vars)
    adata.uns["qc_counts"] = {"cells_before": n0_cells, "cells_after": adata.n_obs,
                              "genes_before": n0_genes, "genes_after": adata.n_vars}

    per_sample = (adata.obs.groupby("sample", observed=True)
                  .agg(patient=("patient", "first"), timepoint=("timepoint", "first"),
                       response=("response", "first"), therapy=("therapy", "first"),
                       n_cells=("n_genes_by_counts", "size"),
                       median_genes=("n_genes_by_counts", "median"))
                  .sort_values(["timepoint", "response", "patient"]))
    per_sample.to_csv(tabs / "qc_per_sample.tsv", sep="\t")

    fig, axes = plt.subplots(1, 2, figsize=(11, 3.8))
    order = per_sample.index.tolist()
    data = [adata.obs.loc[adata.obs["sample"] == s, "n_genes_by_counts"].to_numpy() for s in order]
    axes[0].boxplot(data, showfliers=False)
    axes[0].set_xticks(range(1, len(order) + 1), order, rotation=90, fontsize=6)
    axes[0].set_ylabel("genes detected per cell")
    axes[0].set_title("Detected genes per cell, by biopsy")
    axes[1].bar(range(len(order)), per_sample["n_cells"],
                color=["#4C78A8" if t == "pre" else "#BAB0AC" for t in per_sample["timepoint"]])
    axes[1].set_xticks(range(len(order)), order, rotation=90, fontsize=6)
    axes[1].set_ylabel("cells")
    axes[1].set_title("Cells per biopsy (blue = pretreatment)")
    fig.tight_layout()
    fig.savefig(figs / "fig1a_qc.png", dpi=200)
    plt.close(fig)

    # ---- HVG, PCA, Harmony, neighbours, UMAP, Leiden -----------------------
    # HVG = top genes by variance of log expression. Scanpy's 'seurat' flavour
    # back-transforms with expm1 (natural log), which distorts log2-scale GEO values.
    mean = np.asarray(adata.X.mean(axis=0)).ravel()
    sq = np.asarray(adata.X.multiply(adata.X).mean(axis=0)).ravel()
    adata.var["log_variance"] = sq - mean ** 2
    top = adata.var["log_variance"].nlargest(q["n_hvg"]).index
    adata.var["highly_variable"] = adata.var_names.isin(top)
    log.info("selected %d highly variable genes by log-variance", adata.var["highly_variable"].sum())
    hvg = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(hvg, max_value=10)
    sc.tl.pca(hvg, n_comps=q["n_pcs"], random_state=cfg["seed"])
    adata.obsm["X_pca"] = hvg.obsm["X_pca"]
    adata.uns["pca"] = hvg.uns["pca"]

    # call harmonypy directly: its output orientation changed between versions
    import harmonypy
    ho = harmonypy.run_harmony(adata.obsm["X_pca"], adata.obs, q["batch_key"],
                               random_state=cfg["seed"], verbose=False)
    Z = np.asarray(ho.Z_corr)
    adata.obsm["X_pca_harmony"] = Z if Z.shape[0] == adata.n_obs else Z.T
    sc.pp.neighbors(adata, use_rep="X_pca_harmony", random_state=cfg["seed"])
    sc.tl.umap(adata, random_state=cfg["seed"])
    sc.tl.leiden(adata, resolution=q["leiden_resolution"], flavor="igraph",
                 n_iterations=2, directed=False, random_state=cfg["seed"])
    log.info("Leiden clusters: %d", adata.obs["leiden"].nunique())

    sc.settings.figdir = figs
    fig = sc.pl.umap(adata, color=["leiden", "timepoint", "response"], ncols=3,
                     legend_fontsize=7, show=False, return_fig=True)
    fig.savefig(figs / "fig1b_umap_overview.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    out = cfg["paths"]["processed"] / "sc_integrated.h5ad"
    adata.write_h5ad(out, compression="gzip")
    log.info("wrote %s", out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
