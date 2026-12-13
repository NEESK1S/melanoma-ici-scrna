"""Read-only check of the report's CD8 results and Step 13 summaries.

Run after Step 6. Uses the archived cell assignments and processed bulk expression.
No clustering, deconvolution, or model fitting is performed.
"""
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from scipy.stats import false_discovery_control, mannwhitneyu


ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results/tables"
BULK = ROOT / "data/processed/bulk"
SCORE = "state-marker score, memory minus exhausted"


def read(path):
    return pd.read_csv(path, sep="\t", index_col=0, float_precision="round_trip")


def verify_lesions():
    cells = read(TABLES / "cell_states.tsv")
    pre = cells.loc[cells.timepoint == "pre"]
    meta = pre[["sample", "patient", "response"]].drop_duplicates().set_index("sample")
    assert len(pre) == 5928 and len(meta) == meta.patient.nunique() == meta.index.nunique() == 19
    assert meta.response.value_counts().to_dict() == {"R": 9, "NR": 10}
    n = pd.crosstab(pre["sample"], pre.cell_state)
    props = n.div(n.sum(axis=1), axis=0)
    key = "memory_like_share_of_CD8"
    props[key] = n.CD8_memory_like / (n.CD8_memory_like + n.CD8_exhausted)
    saved = read(TABLES / "state_proportions_pre.tsv")
    np.testing.assert_allclose(props, saved.loc[props.index, props.columns])
    r = meta.loc[props.index, "response"] == "R"
    u, p = mannwhitneyu(props[r], props[~r], alternative="two-sided", axis=0)
    q = false_discovery_control(p, method="bh")
    result = pd.DataFrame({"median_R": props[r].median(), "median_NR": props[~r].median(),
                           "U": u, "p": p, "q_BH": q})
    archived = read(TABLES / "state_association_pre.tsv")
    assert len(result) == len(archived) == 12
    # Step 3 writes four significant figures.
    np.testing.assert_allclose(result, archived.loc[result.index, result.columns], rtol=5e-4)
    print("19 pretreatment biopsies, 12 tests.", result.loc[key].to_dict())


def verify_bulk():
    markers = yaml.safe_load((ROOT / "config/config.yaml").read_text())["cd8_states"]
    m, e = markers["CD8_memory_like"], markers["CD8_exhausted"]
    assert (len(m), len(e), len(set(m + e))) == (4, 5, 9)
    labels = read(BULK / "bulk_labels.tsv")  # patient ID, including the averaged Hugo Pt27
    scores = read(TABLES / "aligned_fractions.tsv")
    metrics = read(TABLES / "aligned_metrics.tsv")
    auc = metrics[metrics.quantity == SCORE].AUROC
    assert len(labels) == len(scores) == 236 and labels.cohort.nunique() == 4
    wins = pairs = 0
    for cohort, group in labels.groupby("cohort"):
        x = read(BULK / f"{cohort}_expr.tsv.gz").loc[m + e, group.index]
        assert x.shape == (9, len(group)) and np.isfinite(x).all().all()
        s = x.loc[m].mean() - x.loc[e].mean()
        saved = scores.loc[scores.cohort == cohort].loc[group.index]
        assert group.index.is_unique and group.response.equals(saved.response)
        np.testing.assert_allclose(s, saved[SCORE], atol=1e-12, rtol=0)
        diff = s[group.response == "R"].to_numpy()[:, None] - s[group.response == "NR"].to_numpy()
        u = (diff > 0).sum() + .5 * (diff == 0).sum()
        np.testing.assert_allclose(u / diff.size, auc[cohort])
        wins += u
        pairs += diff.size
    assert (wins, pairs) == (2504.5, 4333)
    np.testing.assert_allclose(wins / pairs, auc["combined (cohort-stratified)"])
    print(f"Nine markers, 236 patients. Within-cohort AUROC {wins}/{pairs} = {wins / pairs:.6f}.")


def verify_detection():
    revised = TABLES / "revision4"
    top = read(revised / "bulkdisc_top100_singlecell_summary.tsv")
    model = read(revised / "bulkdisc_genes_singlecell_summary.tsv")
    peaks = {"CDON": 8/1476, "UNC80": 16/659, "RIMS2": 6/342, "ATPIF1": 2112/4304, "MYRF": 8/342}
    assert set(model.index) == set(peaks)
    np.testing.assert_allclose(model.max_frac_any_state, pd.Series(peaks).loc[model.index])
    assert model.at["ATPIF1", "bulk_higher_in"] == "responders"
    assert model.at["ATPIF1", "singlecell_higher_in"] == "non-responders"
    assert top.at["GPR37", "singlecell_higher_in"] == "tie" and pd.isna(top.at["GPR37", "direction_agrees"])
    assert top.at["ZNF571", "max_frac_any_state"] < .10
    detected = top.loc[top.max_frac_any_state >= .10]
    assert (len(top), len(detected), detected.direction_agrees.sum()) == (99, 37, 15)
    print("Step 13 peak fractions verified. 37/99 reach 10% detection and 15/37 agree in direction.")



def verify_intervals():
    """Follow Step 11's RNG order, computing AUROC by direct pair comparisons."""
    config = yaml.safe_load((ROOT / "config/config.yaml").read_text())
    rng = np.random.default_rng(config["seed"])
    n = config["validation"]["n_bootstrap_ci"]
    data = read(TABLES / "aligned_fractions.tsv").reset_index(drop=True)
    metrics = read(TABLES / "aligned_metrics.tsv")

    def wins(r, nr):
        diff = r[:, None] - nr[None, :]
        return np.sum(diff > 0) + 0.5 * np.sum(diff == 0)

    def verify(values, name):
        ci = metrics.loc[(metrics.index == name) & (metrics.quantity == SCORE), ["CI_low", "CI_high"]]
        np.testing.assert_allclose(np.percentile(values, [2.5, 97.5]), ci.to_numpy()[0])

    # Draw for all quantities to preserve the original random sequence.
    for cohort in ["hugo", "riaz", "gide", "liu"]:
        sub = data[data.cohort == cohort]
        for column in metrics.loc[cohort, "quantity"]:
            r = sub.loc[sub.response == "R", column].dropna().to_numpy()
            nr = sub.loc[sub.response == "NR", column].dropna().to_numpy()
            boot = []
            for _ in range(n):
                a, b = rng.choice(r, len(r)), rng.choice(nr, len(nr))
                if column == SCORE:
                    boot.append(wins(a, b) / (len(a) * len(b)))
            if column == SCORE:
                verify(boot, cohort)
    name = "combined (cohort-stratified)"
    groups = [g.index.to_numpy() for _, g in data.groupby(["cohort", "response"])]
    for column in metrics.loc[name, "quantity"]:
        boot = []
        x = data[column].to_numpy()
        for _ in range(n):
            samples = [x[rng.choice(g, len(g))] for g in groups]
            if column == SCORE:
                # Groups are sorted by cohort, then NR and R.
                boot.append(sum(wins(samples[j + 1], samples[j]) for j in range(0, 8, 2)) / 4333)
        if column == SCORE:
            verify(boot, name)
            print("Verified four cohort intervals and the combined 95% interval", np.percentile(boot, [2.5, 97.5]))
            break


if __name__ == "__main__":
    verify_lesions()
    verify_bulk()
    verify_intervals()
    verify_detection()
