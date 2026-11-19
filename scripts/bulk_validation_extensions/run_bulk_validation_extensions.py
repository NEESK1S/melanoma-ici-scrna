"""Rebuild the published tables and figures from verified study supplements."""

import argparse
import os
import tempfile
from pathlib import Path

# Keep BLAS settings consistent across the statistical and model fitting steps.
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np
import pandas as pd

import state_abundance
import within_vs_cross_cohort
from figures import render
from inputs import REPO, REPORT_DIR, cross_inputs, stage_inputs, state_scores


def check_tables(tables):
    """Require the published row and column identities and numerical agreement."""
    references = REPORT_DIR / "tables"
    for name, actual in tables.items():
        expected = pd.read_csv(references / f"{name}.tsv", sep="\t")
        pd.testing.assert_frame_equal(
            actual.reset_index(drop=True), expected,
            check_dtype=False, check_exact=False, rtol=1e-7, atol=1e-10,
            obj=name,
        )
        numeric = expected.select_dtypes(include="number").columns
        max_error = np.max(np.abs(actual[numeric].to_numpy() - expected[numeric].to_numpy()))
        print(f"Verified {name}.tsv (maximum absolute difference {max_error:.3g})", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=REPO / "data/raw/analysis_reproduction")
    parser.add_argument("--output", type=Path, default=REPO / "data/processed/analysis_reproduction")
    args = parser.parse_args()
    output = args.output.resolve()
    cache = args.cache.resolve()
    protected = (REPORT_DIR, REPO / "results")
    if any(path.is_relative_to(directory) for path in (cache, output) for directory in protected):
        parser.error("Use cache and output paths outside the published analysis and results directories")
    if output.exists():
        parser.error(f"Output already exists: {output}. Choose a new directory with --output.")
    if cache.is_relative_to(output) or output.is_relative_to(cache):
        parser.error("--cache and --output must be separate directories")

    with tempfile.TemporaryDirectory(prefix="melanoma-reproduce-") as work:
        temporary = Path(work)
        raw = temporary / "raw"
        stage_inputs(cache, raw)
        print("Fitting state and abundance models", flush=True)
        tables = state_abundance.analyze(state_scores(raw, temporary))
        tables.update(within_vs_cross_cohort.analyze(*cross_inputs(raw, temporary)))
        check_tables(tables)
        # Round trip through TSV before plotting, matching the published figure inputs.
        output.mkdir(parents=True, exist_ok=False)
        table_dir, figure_dir = output / "tables", output / "figures"
        table_dir.mkdir()
        figure_dir.mkdir()
        for name, data in tables.items():
            dest = table_dir / f"{name}.tsv"
            data.to_csv(dest, sep="\t", index=False, float_format="%.17g")
            tables[name] = pd.read_csv(dest, sep="\t")
        render(tables, figure_dir)
    print(f"Reproduced five summary tables and two figures in {output}")


if __name__ == "__main__":
    main()
