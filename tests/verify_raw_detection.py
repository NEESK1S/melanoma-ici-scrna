"""Check Step 13 directly from GEO, independent of the project's expression reader."""
from pathlib import Path
import gzip
import re

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu


ROOT = Path(__file__).resolve().parents[1]
TAB = ROOT / "results/tables"
GEO = ROOT / "data/raw/sade_feldman/GSE120575_Sade_Feldman_melanoma_single_cells_TPM_GEO.txt.gz"


def main():
    out = TAB / "revision4"
    genes = pd.read_table(out / "top100_chosen_filter.tsv", index_col=0)
    cells = pd.read_table(TAB / "cell_states.tsv", index_col=0)
    single = pd.read_table(out / "bulkdisc_top100_singlecell_summary.tsv", index_col=0)
    selected = pd.read_table(out / "bulkdisc_genes_singlecell_summary.tsv", index_col=0)
    found = {}
    with gzip.open(GEO, "rt", encoding="latin-1") as handle:
        names, biopsies = [[x for x in next(handle).rstrip().split("\t")[1:] if x] for _ in range(2)]
        assert len(names) == len(set(names)) == len(biopsies) == len(cells) == 16291
        assert set(names) == set(cells.index)
        cells = cells.loc[names]
        assert cells["sample"].tolist() == [
            re.sub("_(T|myeloid)_enriched$", "", s, flags=re.I) for s in biopsies]
        for line in handle:
            key, _, values = line.partition("\t")
            if key in genes.index:
                assert key not in found
                x = np.fromstring(values, sep="\t")
                assert len(x) == len(names) and np.isfinite(x).all()
                found[key] = x
    assert set(found) == set(genes.index)
    expr = pd.DataFrame(found, index=names)
    assert (expr.GLRA2 > 0).sum() == 9
    expr = expr.loc[:, (expr > 0).sum() >= 10]
    assert set(expr.columns) == set(single.index)
    fractions = (expr > 0).groupby(cells.cell_state).mean().T
    pre = cells.loc[cells.timepoint == "pre"]
    baseline = expr.loc[pre.index].groupby(pre["sample"]).mean()
    responders = pre.groupby("sample").response.first() == "R"
    for table in [single, selected]:
        np.testing.assert_allclose(fractions.max(axis=1).loc[table.index], table.max_frac_any_state)
        assert (genes.higher_in.loc[table.index] == table.bulk_higher_in).all()
        for gene, row in table.iterrows():
            x = baseline.loc[responders, gene]
            y = baseline.loc[~responders, gene]
            if x.mean() == y.mean():
                assert gene == "GPR37" and row.singlecell_higher_in == "tie"
                assert pd.isna(row.direction_agrees) and pd.isna(row.singlecell_p)
                continue
            direction = "responders" if x.mean() > y.mean() else "non-responders"
            assert direction == row.singlecell_higher_in
            assert row.direction_agrees == (row.bulk_higher_in == direction)
            assert round(mannwhitneyu(x, y).pvalue, 3) == row.singlecell_p
    print("Raw GEO checked against 16,291 cell IDs, 99 filtered genes and the five-gene panel.")


if __name__ == "__main__":
    main()
