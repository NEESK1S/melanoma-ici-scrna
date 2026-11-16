"""Step 7b - EXPLORATORY: why did the frozen signature not transfer?

Not part of the pre-specified analysis and not a validation of anything. It looks at
each frozen signature gene on its own (within-sample percentile rank -> AUROC per
cohort) to see which genes carry the discovery direction into bulk tumours.
Results here generate hypotheses only: choosing genes after seeing these cohorts and
then re-testing on the same cohorts would be circular.

Output: results/tables/external_gene_diagnostics.tsv
"""
import sys

import pandas as pd
from sklearn.metrics import roc_auc_score

from common import get_logger, load_config

log = get_logger("07b_exploratory")


def main() -> int:
    cfg = load_config()
    tabs, bulk = cfg["paths"]["tables"], cfg["paths"]["processed"] / "bulk"
    sig = pd.read_csv(tabs / "signature_frozen.tsv", sep="\t")
    lab = pd.read_csv(bulk / "bulk_labels.tsv", sep="\t")
    scored = set(pd.read_csv(tabs / "external_scores.tsv", sep="\t")["cohort"])  # only cohorts already unblinded
    rows = []
    for c in sorted(scored):
        e = pd.read_csv(bulk / f"{c}_expr.tsv.gz", sep="\t", index_col=0)
        l = lab[lab.cohort == c].set_index("patient").loc[e.columns]
        y = (l.response == "R").astype(int)
        pct = e.rank(axis=0, pct=True)
        for g, d, f in zip(sig.gene, sig.direction, sig.selection_freq):
            if g in e.index:
                a = roc_auc_score(y, pct.loc[g])
                rows.append({"cohort": c, "gene": g, "discovery_direction": d, "selection_freq": f,
                             "AUROC_single_gene": a,
                             "agrees_with_discovery": (a > 0.5) == (d == "up_in_R")})
    out = pd.DataFrame(rows)
    out.to_csv(tabs / "external_gene_diagnostics.tsv", sep="\t", index=False, float_format="%.3f")
    log.info("EXPLORATORY single-gene AUROC (>0.5 = higher in responders):\n%s",
             out.pivot(index=["gene", "discovery_direction"], columns="cohort", values="AUROC_single_gene").round(2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
