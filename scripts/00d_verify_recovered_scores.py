"""Check recovered expression against three archived discovery-set AUROCs.

This is a recovery check, NOT external evaluation or an endorsement of the
original unsigned/unweighted Ayers proxy. Uses pairwise ordering independently
of the archived script's sklearn ROC implementation.
"""
import json
import numpy as np
import pandas as pd
from common import load_config


def main():
    cfg = load_config()
    proc = cfg["paths"]["processed"]
    pb = pd.read_csv(proc / "pseudobulk_pre_recovered.tsv.gz", sep="\t", index_col=0)
    clinical = pd.read_csv(proc / "discovery_patients.tsv", sep="\t", index_col=0).loc[pb.index]
    y = clinical.response.eq("R").to_numpy()
    if not y.any() or y.all():
        raise ValueError("Need both response groups")

    def auc(v):
        if not np.isfinite(v).all():
            raise ValueError("Non-finite score")
        differences = v[y, None] - v[~y][None, :]
        return float((np.sum(differences > 0) + 0.5 * np.sum(differences == 0)) / differences.size)

    genes = [g for g in cfg["baselines"]["ayers_tcell_inflamed"] if g in pb.columns]
    z = (pb[genes] - pb[genes].mean()) / pb[genes].std(ddof=0)
    actual = {
        "TCF7 expression": auc(pb.TCF7.to_numpy()),
        "CD8A expression": auc(pb.CD8A.to_numpy()),
        "Ayers T-cell-inflamed score": auc(z.mean(axis=1).to_numpy()),
    }
    reference = pd.read_csv(cfg["paths"]["tables"] / "prelim_auroc_pre.tsv", sep="\t").set_index("predictor").AUROC
    for key, value in actual.items():
        if abs(value - reference[key]) > 0.00051:
            raise ValueError(f"Recovered {key} AUROC {value} differs from archived {reference[key]}")
    result = {"matrix_shape": list(pb.shape), "discovery_AUROCs": actual,
              "Ayers_genes_present": len(genes), "matches_committed_rounded_AUROCs": True,
              "note": "Existing discovery scores reproduced; Ayers is an unsigned/unweighted proxy. No external scores calculated."}
    (proc / "recovery_score_checks.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
