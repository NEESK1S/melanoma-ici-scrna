"""Step 12, revision 4. Refit preprocessing on the training set at every split.

    python scripts/12_bulk_discovery_feature_selection.py --out data/processed/replay
    python scripts/12_bulk_discovery_feature_selection.py --out data/processed/replay --evaluate-external

The first command runs Liu model selection only. It uses the other assays' gene
names to specify coverage. The optional second command only scores that saved
fit. It is another look at previously examined cohorts, not a new blind test.
Inputs are the log-expression matrices and labels produced by Step 6. Fixing
scaling does not make FPKM, TPM and normalised counts biologically equivalent.
"""
import argparse
import csv
import hashlib
import json
import platform
from joblib import Parallel, delayed, parallel_config
import runpy
import warnings
from datetime import datetime, timezone
from itertools import combinations
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd
import scipy
import sklearn
from scipy.special import expit
from sklearn.model_selection import RepeatedStratifiedKFold
from threadpoolctl import threadpool_limits

SOURCE = "12_v2_cohort_scaling.py"
SHA256 = "dd209f7bb1c65489f8aacf7436ab1e65ca20a30ba9fd3842555a600a4dd53088"
FOLDS, REPEATS, BOOT = 5, 10, 2000
LARGER = (150, 200, 300, 500)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def provenance():
    return dict(utc=datetime.now(timezone.utc).isoformat(), python=platform.python_version(),
                numpy=np.__version__, pandas=pd.__version__, sklearn=sklearn.__version__,
                scipy=scipy.__version__, original_sha256=SHA256,
                correction_sha256=digest(Path(__file__).read_bytes()))


def original(repo):
    # Reuse the exact eight scorers, tie handling, classifier and metrics.
    path = repo / "scripts" / SOURCE
    if digest(path.read_bytes().replace(b"\r\n", b"\n")) != SHA256:
        raise ValueError("Expected the original Step 12 v2 from git 7c958ec.")
    with warnings.catch_warnings():  # avoid inheriting Step 12's global ignore
        return SimpleNamespace(**{k: v for k, v in runpy.run_path(str(path)).items() if not k.startswith("__")})


def write_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def save(df, path):
    df.to_csv(path, sep="\t", index=False)


def coverage(bulk, cohorts):
    sets = []
    for c in cohorts:
        ids = pd.read_csv(bulk / f"{c}_expr.tsv.gz", sep="\t", usecols=[0],
                          dtype=str, keep_default_na=False).iloc[:, 0]
        if ids.duplicated().any() or ids.eq("").any():
            raise ValueError(f"{c}: invalid gene IDs")
        sets.append(set(ids))
    return sorted(set.intersection(*sets))


def load_cohort(bulk, c, genes):
    # Step 6 averages replicate biopsies and sometimes keys expression by patient (Pt27).
    with (bulk / "bulk_labels.tsv").open(encoding="utf-8", newline="") as fh:
        labs = pd.DataFrame(row for row in csv.DictReader(fh, delimiter="\t") if row["cohort"] == c)
    if labs.empty or labs.patient.duplicated().any() or labs["sample"].duplicated().any():
        raise ValueError(f"{c}: expected one label per patient")
    if set(labs.response) != {"R", "NR"}:
        raise ValueError(f"{c}: both R and NR are required")
    expr = pd.read_csv(bulk / f"{c}_expr.tsv.gz", sep="\t", index_col=0, keep_default_na=False)
    expr.index = expr.index.astype(str)
    lookup = labs.set_index("patient")["sample"].to_dict()
    samples = set(labs["sample"])
    order = [x if x in samples else lookup.get(x) for x in expr.columns]
    if set(order) != samples or len(order) != len(samples) or not expr.index.is_unique:
        raise ValueError(f"{c}: check expression IDs against labels")
    expr.columns = order
    X = expr.loc[genes].T.astype(float)
    if not np.isfinite(X.to_numpy()).all():
        raise ValueError(f"{c}: non-finite expression")
    y = labs.set_index("sample").loc[order, "response"].eq("R").to_numpy(dtype=int)
    return X, y


def fit_stats(train, n):
    if train.shape[1] < n:
        raise ValueError(f"Need {n} shared genes, found {train.shape[1]}")
    var = train.var().sort_values(ascending=False).iloc[:n]
    selected = train[var.index]
    return pd.DataFrame({"mean": selected.mean(), "scale": selected.std(ddof=0).replace(0, 1),
                         "variance": var}).rename_axis("gene")


def transform(X, stats):
    return ((X[stats.index] - stats["mean"]) / stats["scale"]).to_numpy()


def fit_fold(s, fold, X, y, tr, te):
    stats = fit_stats(X.iloc[tr], s.N_HVG)
    a, b = transform(X.iloc[tr], stats), transform(X.iloc[te], stats)
    rows, tops = [], {}
    for name, scorer in s.METHODS.items():
        rank = s.ranked(scorer, a, y[tr])
        # Fold-specific positions are not interchangeable. Compare names for stability.
        tops[name] = stats.index[rank[:max(max(s.KS), *LARGER)]].tolist()
        for k in s.KS:
            cols = rank[:k]
            pred = s.classifier().fit(a[:, cols], y[tr]).predict_proba(b[:, cols])[:, 1]
            rows.append(dict(fold=fold, method=name, n_genes=k, **s.metrics(y[te], pred)))
    return rows, tops


def choose(s, folds, lists):
    grouped = folds.groupby(["method", "n_genes"])
    # Match v2 selection on rounded means. This SE is a heuristic for correlated folds.
    summary = grouped[s.M].mean().round(3)
    summary["balanced_accuracy_se"] = grouped.balanced_accuracy.sem().round(4)
    pairs = [pair for i in range(0, len(lists), FOLDS)
             for pair in combinations(range(i, i + FOLDS), 2)]
    summary["stability_jaccard"] = [np.mean([s.jaccard(lists[i][m][:k], lists[j][m][:k])
                                            for i, j in pairs]) for m, k in summary.index]
    summary = summary.reset_index()
    best = summary.loc[summary.balanced_accuracy.idxmax()]
    summary["within_one_se"] = summary.balanced_accuracy >= best.balanced_accuracy - best.balanced_accuracy_se
    chosen = summary[summary.within_one_se].sort_values(["n_genes", "AUROC"], ascending=[True, False]).iloc[0]
    summary["chosen"] = summary.index == chosen.name
    return summary, chosen.method, int(chosen.n_genes)


def baseline(s, y):
    return {k: float(v) for k, v in s.metrics(y, np.zeros(len(y))).items()}


def train(s, bulk, out, jobs=1):
    genes = coverage(bulk, [s.DISC, *s.VAL])
    X, y = load_cohort(bulk, s.DISC, genes)
    if np.bincount(y).min() < FOLDS or s.N_HVG < max(max(s.KS), *LARGER):
        raise ValueError("Insufficient class counts or candidate genes")
    out.mkdir(parents=True, exist_ok=False)
    cv = RepeatedStratifiedKFold(n_splits=FOLDS, n_repeats=REPEATS, random_state=s.SEED)
    splits = list(cv.split(X, y))
    rows, tops = [], []
    with parallel_config(backend="loky", inner_max_num_threads=1):
        batches = Parallel(n_jobs=jobs, return_as="generator")(
            delayed(fit_fold)(s, i, X, y, tr, te) for i, (tr, te) in enumerate(splits))
    for i, (batch, names) in enumerate(batches):
        rows.extend(batch)
        tops.append(names)
        print(f"Liu fold {i+1}/{len(splits)}", flush=True)
    # Keep the gene identities behind Jaccard and frequency estimates auditable.
    save(pd.DataFrame([dict(fold=i, method=m, genes=json.dumps(ids[:max(s.KS)]))
                       for i, rank in enumerate(tops) for m, ids in rank.items()]),
         out / "cv_ranked_lists.tsv")
    folds = pd.DataFrame(rows)
    save(folds, out / "cv_folds.tsv")
    summary, method, k = choose(s, folds, tops)
    save(summary, out / "cv_summary.tsv")
    # Match the original secondary larger-list check, without changing the choice.
    large = []
    for i, (tr, te) in enumerate(splits):
        stats = fit_stats(X.iloc[tr][tops[i][method]], max(LARGER)).loc[tops[i][method][:max(LARGER)]]
        a, b = transform(X.iloc[tr], stats), transform(X.iloc[te], stats)
        for size in LARGER:
            p = s.classifier().fit(a[:, :size], y[tr]).predict_proba(b[:, :size])[:, 1]
            large.append(dict(n_genes=size, **s.metrics(y[te], p)))
    save(pd.DataFrame(large).groupby("n_genes").mean().reset_index(), out / "cv_larger_gene_lists.tsv")

    stats = fit_stats(X, s.N_HVG)
    save(stats.reset_index(), out / "liu_preprocessing.tsv")
    Z = transform(X, stats)
    ranked = s.ranked(s.METHODS[method], Z, y)
    idx = ranked[:k]
    model = s.classifier().fit(Z[:, idx], y)
    directions = np.where(Z[y == 1].mean(0) > Z[y == 0].mean(0), "responders", "non-responders")
    save(pd.DataFrame({"gene": stats.index[ranked[:100]], "higher_in": directions[ranked[:100]]}),
         out / "top100_chosen_filter.tsv")
    frozen = stats.iloc[idx].copy()
    frozen["coefficient"] = model.coef_[0]
    frozen["higher_in"] = directions[idx]
    frozen["selection_frequency_in_cv"] = [np.mean([g in d[method][:k] for d in tops]) for g in frozen.index]
    frozen = frozen.reset_index()
    save(frozen, out / "frozen_model.tsv")
    fit = dict(provenance=provenance(), seed=s.SEED, cohort=s.DISC, n=len(y), responders=int(y.sum()),
               n_genes_common=len(genes), n_genes_analysed=len(stats), method=method, n_genes=k,
               classifier="L2 logistic, C=1, balanced classes", threshold=0.5,
               intercept=float(model.intercept_[0]), features=frozen.to_dict("records"),
               cv=summary.loc[summary.chosen].to_dict("records")[0], always_NR=baseline(s, y),
               cv_design=f"{REPEATS} repeats of stratified {FOLDS}-fold CV for model selection",
               selection="Fewest genes within one fold-based SE of peak mean BA, then highest AUROC",
               gene_coverage_sha256=digest("\n".join(genes).encode()),
               liu_input_sha256=digest(X.assign(_response=y).to_csv().encode()))
    write_json(out / "locked_model.json", fit)
    checksum = digest((out / "locked_model.json").read_bytes())
    (out / "locked_model.sha256").write_text(checksum + "\n")
    print(f"Locked {method} ({k} genes), SHA-256 {checksum}. External cohorts not scored.")


def score(X, fit):
    features = pd.DataFrame(fit["features"]).set_index("gene")
    return expit(transform(X, features) @ features.coefficient.to_numpy() + fit["intercept"])


def report(s, name, data, rng):
    y, p = data.response.to_numpy(), data.prob_responder.to_numpy()
    row = dict(cohort=name, n=len(y), responders=int(y.sum()), **s.metrics(y, p))
    row.update({"always_NR_" + k: v for k, v in baseline(s, y).items()})
    groups = data.reset_index(drop=True).groupby(["cohort", "response"], sort=True).indices.values()
    boot = []
    for _ in range(BOOT):
        i = np.concatenate([rng.choice(g, len(g)) for g in groups])
        boot.append(s.metrics(y[i], p[i]))
    for k, values in pd.DataFrame(boot).items():
        row[k+"_lo"], row[k+"_hi"] = np.percentile(values, [2.5, 97.5])
    return row


def evaluate(s, bulk, out):
    payload = (out / "locked_model.json").read_bytes()
    checksum = digest(payload)
    if checksum != (out / "locked_model.sha256").read_text().strip():
        raise ValueError("Frozen model checksum mismatch")
    fit = json.loads(payload)
    if fit["provenance"]["correction_sha256"] != provenance()["correction_sha256"] or fit["threshold"] != 0.5:
        raise ValueError("Use the script version and threshold frozen during training")
    dest = out / "external"
    dest.mkdir(exist_ok=False)
    rng = np.random.default_rng(s.SEED)
    predictions, results, hashes = [], [], {}
    for c in s.VAL:
        X, y = load_cohort(bulk, c, [r["gene"] for r in fit["features"]])
        pred = pd.DataFrame(dict(cohort=c, sample=X.index, response=y, prob_responder=score(X, fit)))
        predictions.append(pred)
        results.append(report(s, c, pred, rng))
        hashes[c] = digest(X.assign(_response=y).to_csv().encode())
    allp = pd.concat(predictions, ignore_index=True)
    results.append(report(s, "pooled", allp, rng))
    save(allp, dest / "validation_predictions.tsv")
    save(pd.DataFrame(results), dest / "validation.tsv")
    write_json(dest / "provenance.json", dict(provenance=provenance(), model_sha256=checksum,
               inputs_sha256=hashes, seed=s.SEED, bootstrap_replicates=BOOT,
               uncertainty="95% percentile intervals conditional on fixed scores, resampling within cohort and class",
               pooled="Patients concatenated, including cross-cohort pairs in AUROC",
               caveat="Additional evaluation on previously examined cohorts. No refitting or re-selection."))


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--repo", default=Path(__file__).resolve().parents[1], type=Path)
    parser.add_argument("--jobs", type=int, default=1, help="Parallel training folds")
    parser.add_argument("--out", required=True, type=Path, help="New output directory, reused only for evaluation.")
    parser.add_argument("--evaluate-external", action="store_true", help="Score an already locked model once.")
    args = parser.parse_args()
    repo, out = args.repo.resolve(), args.out.resolve()
    if args.evaluate_external and not (out / "locked_model.json").is_file():
        parser.error("Train first without --evaluate-external")
    if not args.evaluate_external and out.exists():
        parser.error("Choose a new output directory. Existing results are never overwritten.")
    with threadpool_limits(limits=1):
        s = original(repo)
        bulk = repo / "data" / "processed" / "bulk"
        if args.evaluate_external:
            evaluate(s, bulk, out)
        else:
            train(s, bulk, out, args.jobs)


if __name__ == "__main__":
    main()
