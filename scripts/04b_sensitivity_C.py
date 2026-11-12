"""Step 4b - sensitivity check: does widening the C grid change the cross-validated result?

The primary analysis (step 4) chose C at the top of its pre-set grid in 8 of 19 folds.
This reruns the same nested leave-one-patient-out procedure with a wider grid and reports
both results side by side. It does NOT replace the frozen signature: changing the primary
procedure after seeing its result would bias the estimate. Reported as a sensitivity analysis.

Output: results/tables/sensitivity_C_grid.tsv
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

from common import get_logger, load_config

log = get_logger("04b_sensitivity")
spec = importlib.util.spec_from_file_location("step4", Path(__file__).with_name("04_signature.py"))
step4 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(step4)


def main() -> int:
    cfg = load_config()
    p, seed = cfg["signature"], cfg["seed"]
    tabs, proc, raw = (cfg["paths"][k] for k in ("tables", "processed", "raw"))
    pb = pd.read_csv(proc / "pseudobulk_pre.tsv.gz", sep="\t", index_col=0)
    props = pd.read_csv(tabs / "state_proportions_pre.tsv", sep="\t", index_col=0).loc[pb.index]
    y = (props["response"] == "R").astype(int).to_numpy()
    hugo = sorted((raw / "hugo").glob("*.xlsx"))
    X = pb
    if p["restrict_to_bulk_genes"] and hugo:
        bulk = set(pd.read_excel(hugo[0], usecols=[0]).iloc[:, 0].astype(str))
        X = pb[[g for g in pb.columns if g in bulk]]

    rows = []
    for label, grid in [("primary (pre-set)", p["C_grid"]),
                        ("wider grid", sorted(set(p["C_grid"]) | {3.0, 5.0, 10.0, 20.0}))]:
        q = dict(p, C_grid=grid)
        cv = step4.outer_lopo(X, y, q, seed)
        at_top = sum(c == max(grid) for c in cv["C"])
        rows.append({"grid": label, "C_values": str(grid),
                     "AUROC_rank_score": roc_auc_score(y, cv["score"]),
                     "AUROC_model_probability": roc_auc_score(y, cv["prob"]),
                     "folds_at_top_of_grid": f"{at_top}/{len(y)}",
                     "median_C": float(np.median(cv["C"])),
                     "distinct_genes_across_folds": cv["sigs"]["gene"].nunique()})
        log.info("%s: %s", label, rows[-1])
    pd.DataFrame(rows).to_csv(tabs / "sensitivity_C_grid.tsv", sep="\t", index=False, float_format="%.3f")
    return 0


if __name__ == "__main__":
    sys.exit(main())
