"""Step 13. Exploratory: where are the bulk-derived signature genes expressed among immune cell states?

Uses the single-cell data (Sade-Feldman, GSE120575) only to interpret the genes chosen in step 12.
Nothing here feeds back into gene selection or model fitting.
For each frozen gene: mean log2(TPM+1) and fraction of cells expressing it (>0) in each annotated cell state,
and the state with the highest mean. Also: in the 19 pretreatment patients, the patient-level mean expression
in all immune cells, responders vs non-responders (Mann-Whitney), as a direction check.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

ROOT = Path(__file__).resolve().parents[1] if "__file__" in globals() else Path("/home/claude/melanoma-ici-scrna")
sys.path.insert(0, str(ROOT / "scripts"))
from io_sade_feldman import read_expression  # noqa: E402

OUT = ROOT / "results" / "tables"


def main():
    src = sys.argv[1] if len(sys.argv) > 1 else "bulkdisc_frozen_model.tsv"      # gene table with columns gene, higher_in
    tag = sys.argv[2] if len(sys.argv) > 2 else "bulkdisc_genes"
    frozen = pd.read_csv(OUT / src, sep="\t")
    if "coefficient" not in frozen: frozen["coefficient"] = np.nan
    X, cells, genes, _ = read_expression(ROOT / "data/raw/sade_feldman/GSE120575_Sade_Feldman_melanoma_single_cells_TPM_GEO.txt.gz", min_cells=10)
    lab = pd.read_csv(OUT / "cell_states.tsv", sep="\t", index_col=0).reindex(cells)
    gi = {g: i for i, g in enumerate(genes)}
    present = [g for g in frozen.gene if g in gi]
    print("genes in single-cell data:", len(present), "of", len(frozen), "| missing:", [g for g in frozen.gene if g not in gi])
    sub = pd.DataFrame(X[:, [gi[g] for g in present]].toarray(), index=cells, columns=present)
    ok = lab.cell_state.notna().to_numpy()
    sub, lab = sub[ok], lab[ok]
    mean = sub.groupby(lab.cell_state.to_numpy()).mean().T
    frac = (sub > 0).groupby(lab.cell_state.to_numpy()).mean().T
    summ = frozen.set_index("gene").loc[present, ["coefficient", "higher_in"]].rename(columns={"higher_in": "bulk_higher_in"})
    summ["top_cell_state"] = mean.idxmax(axis=1)
    summ["top_state_mean"] = mean.max(axis=1).round(2)
    summ["top_state_frac_expressing"] = [round(frac.loc[g, summ.loc[g, "top_cell_state"]], 2) for g in present]
    summ["max_frac_any_state"] = frac.max(axis=1).round(2)
    pre = lab.timepoint.astype(str).str.lower().str.startswith("pre").to_numpy()
    pm = sub[pre].groupby(lab.patient[pre].to_numpy()).mean()
    resp = lab[pre].drop_duplicates("patient").set_index("patient").response.reindex(pm.index)
    dirs, ps = [], []
    for g in present:
        r, n = pm.loc[resp == "R", g], pm.loc[resp == "NR", g]
        dirs.append("responders" if r.mean() > n.mean() else "non-responders")
        ps.append(round(mannwhitneyu(r, n).pvalue, 3))
    summ["singlecell_higher_in"], summ["singlecell_p"] = dirs, ps
    summ["direction_agrees"] = summ.bulk_higher_in == summ.singlecell_higher_in
    mean.round(3).to_csv(OUT / f"{tag}_by_cell_state_mean.tsv", sep="\t")
    frac.round(3).to_csv(OUT / f"{tag}_by_cell_state_frac.tsv", sep="\t")
    summ.to_csv(OUT / f"{tag}_singlecell_summary.tsv", sep="\t")
    print(summ.head(12).to_string())
    ex = summ[summ.max_frac_any_state >= 0.10]
    print("\nexpressed genes by top state:", ex.top_cell_state.value_counts().to_dict(), "| bulk direction among expressed:", ex.bulk_higher_in.value_counts().to_dict(),
          "| direction agrees among expressed:", int(ex.direction_agrees.sum()), "of", len(ex), "| bulk direction all:", summ.bulk_higher_in.value_counts().to_dict())
    print("\ntop cell state counts:\n", summ.top_cell_state.value_counts().to_string())
    print("\ngenes expressed in >=10% of cells of some immune state:", int((summ.max_frac_any_state >= 0.10).sum()), "of", len(summ))
    print("direction agrees (bulk vs single-cell patient means):", int(summ.direction_agrees.sum()), "of", len(summ), "| pretreatment patients:", len(pm), dict(resp.value_counts()))


if __name__ == "__main__":
    main()
