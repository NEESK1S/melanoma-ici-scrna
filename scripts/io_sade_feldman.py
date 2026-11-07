"""Readers for the Sade-Feldman (GSE120575) GEO files.

The GEO files have a few quirks this module absorbs:
  * the expression file may carry a second header line with the biopsy name
    of every cell (e.g. ``Pre_P1``) before the gene rows start;
  * rows can end with a trailing tab, which pandas reads as an empty column;
  * the patient file has free-text metadata lines above the real header and
    is not UTF-8.
Every assumption is checked and logged rather than silently trusted.
"""
from __future__ import annotations

import gzip
import io
import re
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

from common import get_logger

log = get_logger("io_sade_feldman")


def _open_text(path: Path):
    path = Path(path)
    if path.suffix == ".gz":
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="latin-1")
    return open(path, encoding="latin-1")


def _looks_numeric(tokens: list[str], frac: float = 0.9) -> bool:
    vals = [t for t in tokens if t != ""]
    if not vals:
        return False
    ok = 0
    for t in vals:
        try:
            float(t)
            ok += 1
        except ValueError:
            pass
    return ok / len(vals) >= frac


def read_expression(path: Path, chunk_genes: int = 2000, min_cells: int = 0) -> tuple[sp.csr_matrix, list[str], list[str], list[str] | None]:
    """Return (cells x genes CSR float32, cell_ids, gene_names, per-cell sample labels or None)."""
    with _open_text(path) as fh:
        first = fh.readline().rstrip("\r\n").split("\t")
        second = fh.readline().rstrip("\r\n").split("\t")

    cells = [t for t in first[1:] if t.strip() != ""]
    n = len(cells)
    if n == 0:
        raise ValueError("no cell identifiers found on the first line of " + str(path))

    sample_line = None
    skip = 1
    if not _looks_numeric(second[1 : n + 1]):
        sample_line = [t for t in second[1:] if t.strip() != ""][:n]
        skip = 2
        log.info("second header line detected (per-cell biopsy labels, e.g. %s)", sample_line[:2])

    blocks, genes = [], []
    reader = pd.read_csv(path, sep="\t", header=None, skiprows=skip, index_col=0,
                         chunksize=chunk_genes, encoding="latin-1", low_memory=False)
    for i, chunk in enumerate(reader):
        vals = chunk.iloc[:, :n].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float32)
        if np.isnan(vals).any():
            vals = np.nan_to_num(vals, nan=0.0)
        keep = (vals > 0).sum(axis=1) >= min_cells  # drop near-silent genes early to save memory
        blocks.append(sp.csr_matrix(vals[keep]))
        genes.extend(chunk.index.astype(str)[keep].tolist())
        if i % 10 == 0:
            log.info("read %d genes", len(genes))
    genes_x_cells = sp.vstack(blocks).tocsr()
    log.info("kept genes detected in >= %d cells", min_cells)
    log.info("expression matrix: %d genes x %d cells, %.1f%% non-zero",
             genes_x_cells.shape[0], n, 100 * genes_x_cells.nnz / np.prod(genes_x_cells.shape))
    return genes_x_cells.T.tocsr(), cells, genes, sample_line


def read_patient_table(path: Path) -> pd.DataFrame:
    """Return one row per cell with columns: cell, sample, patient, timepoint, response, therapy."""
    with _open_text(path) as fh:
        lines = fh.read().splitlines()

    # The real header has a cell exactly 'title' plus a 'characteristics: response' cell.
    # (The GEO series block above it also has a 'title' row mentioning 'response'.)
    header_idx = None
    for i, line in enumerate(lines):
        toks = [t.strip().strip('"').lower() for t in line.split("\t")]
        if "title" in toks and any("response" in t and "characteristic" in t for t in toks):
            header_idx = i
            break
    if header_idx is None:
        raise ValueError("could not find a header line with 'title' and 'response' in " + str(path))

    body = "\n".join(lines[header_idx:])
    df = pd.read_csv(io.StringIO(body), sep="\t", dtype=str).dropna(how="all")

    def col(*keys):
        for c in df.columns:
            if all(k in c.lower() for k in keys):
                return c
        return None

    c_title = col("title")
    c_sample = col("patient") or col("patinet")  # GEO header is misspelt 'patinet'
    c_resp = col("response")
    c_ther = col("therapy")
    missing = [n for n, c in [("title", c_title), ("patient/sample", c_sample), ("response", c_resp)] if c is None]
    if missing:
        raise ValueError(f"patient table is missing columns {missing}; found {list(df.columns)}")

    out = pd.DataFrame({
        "cell": df[c_title].str.strip(),
        "sample": df[c_sample].str.strip(),
        "response": df[c_resp].str.strip(),
        "therapy": df[c_ther].str.strip() if c_ther else "unknown",
    }).dropna(subset=["cell", "sample"])
    out = out[out["cell"] != ""]
    # keep only real biopsy rows (Pre_P1, Post_P1_2, ...); later GEO sections add stray rows
    out = out[out["sample"].str.match(r"^(Pre|Post)_P\d+", case=False)]

    out["timepoint"] = np.where(out["sample"].str.lower().str.startswith("pre"), "pre",
                        np.where(out["sample"].str.lower().str.startswith("post"), "post", "unknown"))
    out["patient"] = out["sample"].str.extract(r"(P\d+)", flags=re.IGNORECASE)[0].str.upper()
    out["response"] = out["response"].str.replace(r"\s+", " ", regex=True)
    out["response"] = np.where(out["response"].str.lower().str.startswith("non"), "NR",
                       np.where(out["response"].str.lower().str.startswith("resp"), "R", out["response"]))
    log.info("patient table: %d cells, %d biopsies, %d patients", len(out),
             out["sample"].nunique(), out["patient"].nunique())
    return out.drop_duplicates("cell").set_index("cell")
