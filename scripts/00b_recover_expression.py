"""Recover expression inputs using the committed cell annotations, without reclustering.

This does NOT recreate the teammate's original AnnData object's embeddings or
uns metadata. It joins the deposited expression matrix to the exact committed
cell IDs/annotations and verifies clinical metadata and pretreatment proportions.
The recovered mean-log matrix reproduces step 3's aggregation, not raw counts.
Cross-platform feature design must be specified before training or external scoring.
"""
from __future__ import annotations

import hashlib
import gzip
import importlib.metadata
import json
import subprocess
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from common import ROOT, get_logger, load_config
from io_sade_feldman import read_expression, read_patient_table

log = get_logger("recover_expression")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def unique_file(folder: Path, pattern: str) -> Path:
    paths = list(folder.glob(pattern))
    if len(paths) != 1:
        raise ValueError(f"Expected one {pattern} in {folder}; found {len(paths)}")
    return paths[0]


def main() -> None:
    cfg = load_config()
    raw = cfg["paths"]["raw"] / "sade_feldman"
    proc, tabs = cfg["paths"]["processed"], cfg["paths"]["tables"]
    expr = unique_file(raw, "*TPM*.gz")
    clinical = unique_file(raw, "*patient_ID*.gz")
    soft = raw / "GSE120575_family.soft.gz"
    with gzip.open(soft, "rt") as f:
        scale_lines = sorted({line.strip() for line in f if line.startswith("!Sample_data_processing") and "containing log2(TPM+1) values" in line})
    if not scale_lines:
        raise ValueError("Official metadata does not confirm the expected log2(TPM+1) scale")
    ann_path = tabs / "cell_states.tsv"
    ann = pd.read_csv(ann_path, sep="\t", index_col=0)
    if not ann.index.is_unique or ann.isna().any().any():
        raise ValueError("Committed cell annotations contain duplicates or missing values")
    meta = read_patient_table(clinical)
    missing_meta = ann.index.difference(meta.index)
    if len(missing_meta):
        raise ValueError(f"{len(missing_meta)} annotated cells lack public clinical metadata")
    for col in ["sample", "patient", "timepoint", "response"]:
        if not ann[col].equals(meta.loc[ann.index, col]):
            raise ValueError(f"Committed {col} differs from deposited patient table")

    X, cells, genes, sample_labels = read_expression(
        expr, min_cells=cfg["qc"]["min_cells_per_gene"]
    )
    cell_index = pd.Index(cells)
    if not cell_index.is_unique:
        raise ValueError("Duplicate cell IDs in deposited expression")
    idx = cell_index.get_indexer(ann.index)
    if (idx < 0).any():
        raise ValueError("Committed annotations refer to cells absent from expression")
    data = ad.AnnData(X=X[idx].tocsr(), obs=ann.copy())
    del X
    data.var_names = pd.Index(genes)
    data.var_names_make_unique()
    # Repeat the original gene-detection filter after restricting to committed cells.
    detected = np.asarray((data.X > 0).sum(axis=0)).ravel()
    data = data[:, detected >= cfg["qc"]["min_cells_per_gene"]].copy()
    if not np.isfinite(data.X.data).all() or (data.X.data < 0).any():
        raise ValueError("Expression values must be finite and nonnegative")
    if data.X.max() > 50:
        raise ValueError("Unexpected scale; stop rather than apply an inferred transformation")
    min_genes = int(np.asarray((data.X > 0).sum(axis=1)).min())
    if min_genes < cfg["qc"]["min_genes_per_cell"]:
        raise ValueError("An annotated cell fails the original detection filter")
    data.obs["therapy"] = meta.loc[data.obs_names, "therapy"]
    data.obs["sort"] = "CD45+"
    if sample_labels is None:
        raise ValueError("Missing per-cell sample labels needed to identify enriched sorts")
    expr_labels = pd.Series(sample_labels, index=cells).loc[data.obs_names]
    enrich = expr_labels.str.extract(r"_(T|myeloid)_enriched$", expand=False)
    data.obs.loc[enrich.notna(), "sort"] = enrich.loc[enrich.notna()] + "_enriched"
    base = expr_labels.str.replace(r"_(T|myeloid)_enriched$", "", regex=True)
    if not base.eq(data.obs["sample"]).all():
        raise ValueError("Biopsy IDs differ between expression and metadata")

    keep = (data.obs.timepoint == "pre") & data.obs.response.isin(["R", "NR"]) & (data.obs["sort"] == "CD45+")
    obs = data.obs.loc[keep]
    reference = pd.read_csv(tabs / "state_proportions_pre.tsv", sep="\t", index_col=0)
    counts = pd.crosstab(obs["sample"], obs["cell_state"])
    props = counts.div(counts.sum(axis=1), axis=0)
    denom = counts["CD8_memory_like"] + counts["CD8_exhausted"]
    if (denom == 0).any():
        raise ValueError("A pretreatment sample has no annotated CD8 cells")
    props["memory_like_share_of_CD8"] = counts["CD8_memory_like"] / denom
    if set(props.index) != set(reference.index):
        raise ValueError("Pretreatment sample set differs from committed results")
    numeric = reference.columns.difference(["patient", "response"])
    np.testing.assert_allclose(props.loc[reference.index, numeric], reference[numeric], atol=1e-12, rtol=0)
    patients = obs.groupby("sample", observed=True).agg(
        patient=("patient", "first"), response=("response", "first"),
        therapy=("therapy", "first"), n_cells=("patient", "size")
    ).loc[reference.index]
    if patients.patient.duplicated().any():
        raise ValueError("More than one pretreatment sample per patient")
    for col in ["patient", "response"]:
        if not patients[col].equals(reference[col]):
            raise ValueError(f"Recovered patient-level {col} differs from reference")
    means = []
    for sample in reference.index:
        rows = keep.to_numpy() & data.obs["sample"].eq(sample).to_numpy()
        means.append(np.asarray(data.X[rows].mean(axis=0)).ravel())
    pb = pd.DataFrame(np.vstack(means), index=reference.index, columns=data.var_names)
    data.uns["recovery_note"] = "Deposited expression plus committed cell annotations; no embeddings reconstructed."
    data.uns["expression_scale"] = "log2(TPM+1), confirmed by GEO SOFT; no additional transformation; not raw counts"
    data.write_h5ad(proc / "sc_annotated_recovered.h5ad", compression="gzip")
    pb.to_csv(proc / "pseudobulk_pre_recovered.tsv.gz", sep="\t", float_format="%.4f")
    patients.to_csv(proc / "discovery_patients.tsv", sep="\t")
    report = {
        "source_commit": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "source_sha256": {str(p.relative_to(ROOT)): sha256(p) for p in [expr, clinical, soft, ann_path]},
        "expression_scale_evidence": scale_lines,
        "versions": {p: importlib.metadata.version(p) for p in ["anndata", "numpy", "pandas", "scipy"]},
        "cells": data.n_obs, "genes": data.n_vars,
        "biopsies": data.obs["sample"].nunique(), "patients": data.obs.patient.nunique(),
        "pretreatment_patients": len(patients), "response_counts": patients.response.value_counts().to_dict(),
        "pretreatment_proportions_match_committed": True,
        "clinical_labels_match_deposited": True,
        "aggregation": "Mean as-deposited log-expression per pretreatment biopsy; reproduces step 3, not raw-count pseudobulk",
        "limitations": ["Original h5ad embeddings and full metadata not recovered", "No independent reannotation performed", "Cross-platform feature transformation not yet chosen", "Not a trained model or external validation result"],
    }
    (proc / "recovery_audit.json").write_text(json.dumps(report, indent=2) + "\n")
    log.info("Recovery passed: %s", json.dumps({k:report[k] for k in ["cells","genes","pretreatment_patients","response_counts"]}))


if __name__ == "__main__":
    main()
