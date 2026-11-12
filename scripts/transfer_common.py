"""Shared, fixed feature definitions for the single-cell-to-bulk experiment."""
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from common import ROOT


def load_plan():
    p = ROOT / "config/analysis_v1.json"
    plan = json.loads(p.read_text())
    lock = json.loads((ROOT / "docs/analysis_plan_lock.json").read_text())
    if file_hash(p) != lock["plan_sha256"]:
        raise ValueError("Analysis plan changed after lock; record a new version explicitly")
    return plan


def file_hash(p):
    h = hashlib.sha256()
    with Path(p).open("rb") as f:
        for b in iter(lambda:f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def state_genes(plan):
    return plan["memory_genes"] + plan["exhausted_genes"]


def feature_columns(model, plan):
    if model == "state9_l1":
        return ["gene::" + g for g in state_genes(plan)]
    if model == "ayers_plus_states_l1":
        return plan["secondary_features"]
    raise ValueError(model)


def rank_features(expression, universe, plan):
    """Rows are patients. Every score depends on that patient's expression only."""
    if len(universe) < 1000 or len(universe) != len(set(universe)):
        raise ValueError("Invalid fixed gene universe")
    if not set(universe) <= set(expression.columns):
        raise ValueError("Assayed genes missing from frozen universe; do not fill missing genes with zero")
    values = expression.loc[:, universe]
    if not np.isfinite(values.to_numpy()).all() or (values.to_numpy() < 0).any():
        raise ValueError("Expression must be finite nonnegative abundance")
    ranks = (values.rank(axis=1, method="average") - 1) / (len(universe) - 1)
    needed = set(state_genes(plan) + plan["ayers_available_genes"] + ["CD8A", "TCF7"])
    if not needed <= set(universe):
        raise ValueError(f"Required genes absent: {needed - set(universe)}")
    out = pd.DataFrame(index=expression.index)
    for g in state_genes(plan):
        out["gene::" + g] = ranks[g]
    out["memory_rank_mean"] = ranks[plan["memory_genes"]].mean(axis=1)
    out["exhausted_rank_mean"] = ranks[plan["exhausted_genes"]].mean(axis=1)
    out["memory_minus_exhausted"] = out.memory_rank_mean - out.exhausted_rank_mean
    signs = pd.Series(1.0, index=plan["ayers_available_genes"])
    signs.loc[plan["ayers_negative_gene"]] = -1
    out["ayers17_signed_rank_proxy"] = ranks[plan["ayers_available_genes"]].mul(signs).mean(axis=1)
    out["TCF7_rank"] = ranks.TCF7
    out["CD8A_rank"] = ranks.CD8A
    return out


def portable_predict(features, model):
    x = features.loc[:, model["features"]].to_numpy(dtype=float)
    z = (x - np.asarray(model["scaler_mean"])) / np.asarray(model["scaler_scale"])
    eta = z @ np.asarray(model["coefficients"]) + model["intercept"]
    from scipy.special import expit
    return expit(eta)
