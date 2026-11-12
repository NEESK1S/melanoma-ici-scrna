"""Step 4 - build, cross-validate and freeze the gene signature.

Model : L1 (LASSO) logistic regression on pretreatment pseudobulk expression
        (one row per biopsy = mean log-expression of its CD45+ cells).
Honest estimate: nested leave-one-patient-out (LOPO) cross-validation. In every outer
        fold, gene filtering, scaling, the choice of C (inner LOO) and stability
        selection see only the 18 training patients; the held-out patient is scored once.
Bulk form: the signature is applied as a within-sample rank score (signature_core.rank_score),
        exactly as it will be in the bulk cohorts. Baselines use the same rank rule.
Null  : the whole nested procedure is rerun on shuffled labels (permutation test).
Freeze: the same procedure on all 19 patients gives the final signature, written once.

Input : data/processed/pseudobulk_pre.tsv.gz, results/tables/state_proportions_pre.tsv,
        data/processed/sc_annotated.h5ad (interpretation only), data/raw/hugo/*.xlsx (gene list only)
Output: results/tables/signature_frozen.tsv, signature_meta.json, loocv_predictions.tsv,
        loocv_metrics.tsv, loocv_fold_genes.tsv, signature_cell_states.tsv
        results/figures/fig4_loocv_evaluation.png, fig5_signature_heatmap.png, fig6_signature_cell_states.png
"""
from __future__ import annotations

import json
import subprocess
import sys
from datetime import date

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score, roc_curve

from common import ROOT, get_logger, load_config, set_seed
from signature_core import fit_signature, predict_proba, rank_score, stratified_bootstrap_auc

log = get_logger("04_signature")


def outer_lopo(X: pd.DataFrame, y: np.ndarray, p: dict, seed: int) -> dict:
    """Nested leave-one-patient-out. Returns held-out predictions and each fold's signature."""
    n = len(y)
    prob, score, Cs, sigs = np.zeros(n), np.zeros(n), [], []
    for i in range(n):
        tr = np.arange(n) != i
        f = fit_signature(X.iloc[tr], y[tr], p, seed + i)
        Xi = X.iloc[[i]]
        prob[i] = predict_proba(f, Xi)[0]
        s = f["signature"]
        score[i] = rank_score(Xi, s.loc[s.direction == "up_in_R", "gene"].tolist(),
                              s.loc[s.direction == "down_in_R", "gene"].tolist()).iloc[0]
        Cs.append(f["C"])
        sigs.append(s.assign(fold=X.index[i]))
    return {"prob": prob, "score": score, "C": Cs, "sigs": pd.concat(sigs, ignore_index=True)}


def _perm_once(X, y, p, seed, k):
    yp = np.random.default_rng(seed + 10_000 + k).permutation(y)
    r = outer_lopo(X, yp, p, seed)
    return roc_auc_score(yp, r["score"]), roc_auc_score(yp, r["prob"])


def main() -> int:
    cfg = load_config()
    set_seed(cfg["seed"])
    p, seed = cfg["signature"], cfg["seed"]
    tabs, figs, proc, raw = (cfg["paths"][k] for k in ("tables", "figures", "processed", "raw"))

    pb = pd.read_csv(proc / "pseudobulk_pre.tsv.gz", sep="\t", index_col=0)
    props = pd.read_csv(tabs / "state_proportions_pre.tsv", sep="\t", index_col=0).loc[pb.index]
    y = (props["response"] == "R").astype(int).to_numpy()
    X = pb
    hugo = sorted((raw / "hugo").glob("*.xlsx")) if (raw / "hugo").exists() else []
    if p["restrict_to_bulk_genes"] and hugo:
        bulk_genes = set(pd.read_excel(hugo[0], usecols=[0]).iloc[:, 0].astype(str))
        X = pb[[g for g in pb.columns if g in bulk_genes]]
        log.info("restricted to genes measured in bulk (Hugo): %d of %d", X.shape[1], pb.shape[1])
    elif p["restrict_to_bulk_genes"]:
        log.warning("restrict_to_bulk_genes is on but no Hugo file was found in %s - using ALL genes; "
                    "the signature may contain genes that bulk cohorts lack", raw / "hugo")
    log.info("patients: %d (R=%d, NR=%d); candidate genes: %d", len(y), y.sum(), (1 - y).sum(), X.shape[1])

    # ---- 1. nested leave-one-patient-out --------------------------------------------
    cv = outer_lopo(X, y, p, seed)
    base_sets = {"Ayers T-cell-inflamed": [g for g in cfg["baselines"]["ayers_tcell_inflamed"] if g in X.columns],
                 "CD8A": ["CD8A"], "TCF7": ["TCF7"]}
    scores = {"Signature (rank score)": cv["score"], "Signature (model probability)": cv["prob"]}
    for name, genes in base_sets.items():  # fixed gene sets, no fitting -> same rank rule
        scores[name] = rank_score(X, genes, []).to_numpy()
    preds = pd.DataFrame({"response": np.where(y == 1, "R", "NR"), "fold_C": cv["C"]}, index=X.index)
    for k, v in scores.items():
        preds[k] = v
    preds.to_csv(tabs / "loocv_predictions.tsv", sep="\t", float_format="%.4f")

    ci, dci = stratified_bootstrap_auc(y, scores, p["n_bootstrap_ci"], seed, ref="Ayers T-cell-inflamed")
    _, dci_tcf7 = stratified_bootstrap_auc(y, scores, p["n_bootstrap_ci"], seed, ref="TCF7")

    log.info("held-out AUROC (before permutation test): %s",
             {k: round(roc_auc_score(y, v), 3) for k, v in scores.items()})
    log.info("C chosen per fold: %s", cv["C"])

    # ---- 2. permutation null for the cross-validated AUROC ---------------------------
    log.info("permutation test: %d label shuffles of the full nested procedure", p["n_permutations"])
    null = Parallel(n_jobs=-1)(delayed(_perm_once)(X, y, p, seed, k) for k in range(p["n_permutations"]))
    null = np.array(null)
    obs_score, obs_prob = roc_auc_score(y, cv["score"]), roc_auc_score(y, cv["prob"])
    p_score = (1 + (null[:, 0] >= obs_score).sum()) / (1 + len(null))
    p_prob = (1 + (null[:, 1] >= obs_prob).sum()) / (1 + len(null))

    rows = []
    for k, s in scores.items():
        rows.append({"method": k, "AUROC": roc_auc_score(y, s), "CI_low": ci[k][0], "CI_high": ci[k][1],
                     "AUPRC": average_precision_score(y, s),
                     "diff_vs_Ayers": roc_auc_score(y, s) - roc_auc_score(y, scores["Ayers T-cell-inflamed"])
                     if k != "Ayers T-cell-inflamed" else np.nan,
                     "diff_vs_Ayers_CI": f"[{dci[k][0]:.2f}, {dci[k][1]:.2f}]" if k in dci else "",
                     "diff_vs_TCF7_CI": f"[{dci_tcf7[k][0]:.2f}, {dci_tcf7[k][1]:.2f}]" if k in dci_tcf7 else "",
                     "permutation_p": {"Signature (rank score)": p_score,
                                       "Signature (model probability)": p_prob}.get(k, np.nan),
                     "Brier": brier_score_loss(y, s) if k == "Signature (model probability)" else np.nan})
    metrics = pd.DataFrame(rows)
    metrics.to_csv(tabs / "loocv_metrics.tsv", sep="\t", index=False, float_format="%.3f")
    log.info("cross-validated performance (prevalence of responders = %.2f):\n%s",
             y.mean(), metrics.round(3).to_string(index=False))

    # how stable is the gene choice across the 19 folds?
    fold_genes = (cv["sigs"].groupby("gene").agg(n_folds=("fold", "nunique"),
                                                 direction=("direction", lambda d: d.mode().iat[0]))
                  .sort_values("n_folds", ascending=False))
    fold_genes["share_of_folds"] = fold_genes["n_folds"] / len(y)
    fold_genes.to_csv(tabs / "loocv_fold_genes.tsv", sep="\t", float_format="%.2f")

    # ---- 3. freeze: same procedure on all 19 patients ---------------------------------
    final = fit_signature(X, y, p, seed)
    sig = final["signature"].merge(fold_genes[["n_folds"]], left_on="gene", right_index=True, how="left")
    sig["n_folds"] = sig["n_folds"].fillna(0).astype(int)
    log.info("frozen signature (C = %s):\n%s", final["C"], sig.round(3).to_string(index=False))

    # ---- 4. interpretation: which cell states express each signature gene? -----------
    import scanpy as sc
    ad = sc.read_h5ad(proc / "sc_annotated.h5ad")
    keep = (ad.obs["timepoint"] == "pre") & (ad.obs.get("sort", "CD45+") == "CD45+")
    ad = ad[keep, [g for g in sig.gene if g in ad.var_names]]
    ex = pd.DataFrame(ad.X.toarray() if hasattr(ad.X, "toarray") else ad.X, columns=ad.var_names, index=ad.obs_names)
    by_state = ex.groupby(ad.obs["cell_state"], observed=True).mean().T
    frac = (ex > 0).groupby(ad.obs["cell_state"], observed=True).mean().T
    by_state.round(3).to_csv(tabs / "signature_cell_states.tsv", sep="\t")
    sig["top_cell_state"] = sig.gene.map(by_state.idxmax(axis=1))
    sig["second_cell_state"] = sig.gene.map(by_state.apply(lambda r: r.nlargest(2).index[-1], axis=1))
    sig.to_csv(tabs / "signature_frozen.tsv", sep="\t", index=False, float_format="%.3f")

    try:
        commit = subprocess.check_output(["git", "-C", str(ROOT), "rev-parse", "--short", "HEAD"], text=True).strip()
    except Exception:
        commit = "unknown"
    meta = {"frozen_on": date.today().isoformat(), "code_commit_at_freeze": commit, "C": final["C"],
            "inner_C_scores": final["C_scores"], "n_patients": int(len(y)), "n_candidate_genes": int(X.shape[1]),
            "params": p, "score_rule": "mean within-sample percentile rank of up_in_R genes minus down_in_R genes",
            "primary_endpoint": "AUROC of the rank score (the form applied to bulk cohorts); "
                                "model probability is secondary and does not transfer",
            "note": "Do not refit after external scoring starts."}
    (tabs / "signature_meta.json").write_text(json.dumps(meta, indent=2, default=float))

    # ---- 5. figures --------------------------------------------------------------------
    colors = {"Signature (rank score)": "#1f77b4", "Signature (model probability)": "#9467bd",
              "Ayers T-cell-inflamed": "#2ca02c", "CD8A": "#d62728", "TCF7": "#ff7f0e"}
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8))
    ax = axes[0]
    for k, s in scores.items():
        fpr, tpr, _ = roc_curve(y, s)
        m = metrics.set_index("method").loc[k]
        ax.plot(fpr, tpr, color=colors[k], lw=2.2 if k.startswith("Signature (rank") else 1.2,
                label=f"{k}: {m.AUROC:.2f} [{m.CI_low:.2f}-{m.CI_high:.2f}]")
    ax.plot([0, 1], [0, 1], ls="--", c="grey", lw=0.8)
    ax.set(xlabel="False positive rate", ylabel="True positive rate",
           title="a. Held-out predictions (nested leave-one-patient-out)")
    ax.legend(fontsize=7, loc="lower right")
    ax = axes[1]
    ax.hist(null[:, 0], bins=20, color="lightgray", edgecolor="gray")
    ax.axvline(obs_score, color=colors["Signature (rank score)"], lw=2)
    ax.set(xlabel="Cross-validated AUROC under shuffled labels", ylabel="count",
           title=f"b. Permutation test: observed {obs_score:.2f}, p = {p_score:.3f}")
    ax = axes[2]
    order = np.argsort(cv["prob"])
    bins = np.array_split(order, 4)
    ax.plot([0, 1], [0, 1], ls="--", c="grey", lw=0.8)
    ax.plot([cv["prob"][b].mean() for b in bins], [y[b].mean() for b in bins], "o-", color=colors["Signature (model probability)"])
    ax.set(xlim=(0, 1), ylim=(0, 1), xlabel="Predicted probability of response (quartile mean)",
           ylabel="Observed responder fraction",
           title=f"c. Calibration of model probability (Brier {brier_score_loss(y, cv['prob']):.2f})")
    fig.suptitle("Step 4 - how well the signature predicts patients it never saw (19 pretreatment biopsies)", fontsize=11)
    fig.tight_layout()
    fig.savefig(figs / "fig4_loocv_evaluation.png", dpi=200)
    plt.close(fig)

    genes = sig.gene.tolist()
    z = (X[genes] - X[genes].mean()) / X[genes].std(ddof=0)
    ordr = np.argsort(-y, kind="stable")
    fig, ax = plt.subplots(figsize=(max(6, 0.45 * len(y) + 3), 0.45 * len(genes) + 2))
    im = ax.imshow(z.iloc[ordr].T.to_numpy(), cmap="RdBu_r", vmin=-2.5, vmax=2.5, aspect="auto")
    ax.set_yticks(range(len(genes)), [f"{g} ({d.replace('_in_R', '')} in R, {f:.0%})" for g, d, f in
                                      zip(sig.gene, sig.direction, sig.selection_freq)], fontsize=8)
    ax.set_xticks(range(len(y)), [f"{pid}\n{'R' if yy else 'NR'}" for pid, yy in
                                  zip(X.index[ordr], y[ordr])], fontsize=6.5, rotation=90)
    ax.axvline(y.sum() - 0.5, color="black", lw=1.2)
    fig.colorbar(im, ax=ax, label="z-score across patients", shrink=0.8)
    ax.set_title("Frozen signature genes across the 19 patients (responders left)\n"
                 "label: direction, selection frequency in stability selection", fontsize=10)
    fig.tight_layout()
    fig.savefig(figs / "fig5_signature_heatmap.png", dpi=200)
    plt.close(fig)

    states = by_state.columns.tolist()
    fig, ax = plt.subplots(figsize=(1.0 * len(states) + 3, 0.45 * len(genes) + 2))
    for i, g in enumerate(genes):
        if g not in by_state.index:
            continue
        mx = by_state.loc[g].max() or 1
        for j, st in enumerate(states):
            ax.scatter(j, i, s=300 * frac.loc[g, st], c=[[by_state.loc[g, st] / mx]], cmap="Reds", vmin=0, vmax=1,
                       edgecolors="gray", linewidths=0.4)
    ax.set_yticks(range(len(genes)), genes, fontsize=8)
    ax.set_xticks(range(len(states)), states, rotation=45, ha="right", fontsize=8)
    ax.invert_yaxis()
    ax.set_title("Which immune cells express each signature gene\n(dot size = fraction of cells expressing; "
                 "colour = mean expression, scaled per gene)", fontsize=10)
    fig.tight_layout()
    fig.savefig(figs / "fig6_signature_cell_states.png", dpi=200)
    plt.close(fig)
    log.info("done")
    return 0


if __name__ == "__main__":
    sys.exit(main())
