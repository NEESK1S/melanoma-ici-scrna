"""Step 11 - cell-type-aligned validation: the SAME quantity in discovery and in bulk.

Discovery finding (step 3): responders have a higher memory-like share of CD8 T cells.
Here that same quantity is estimated in every bulk tumour sample by reference-based deconvolution
with our own single-cell data as the reference, and compared between responders and non-responders.

Fixed before running (written 2026-12-08, after the frozen-signature results were known, so this
analysis is not pre-registered):
  primary quantity   : memory-like share of CD8 T cells = f(CD8 memory-like) / (f(CD8 memory-like) + f(CD8 exhausted))
  expected direction : higher in responders
  primary statistic  : AUROC per cohort (2,000 class-stratified bootstraps) and cohort-stratified combined AUROC
  secondary          : exhausted CD8 fraction and B-cell fraction (the other discovery findings);
                       a unit-free marker log-ratio as a sensitivity analysis

Method
  reference : mean linear TPM of each annotated cell state (single cells, GSE120575)
  markers   : per state, the N_MARK genes most specific to it (log2 fold change vs the highest other state),
              restricted to genes measured in all four bulk cohorts
  estimate  : non-negative least squares, bulk ~ reference x fractions, each gene weighted equally;
              fractions rescaled to sum to 1 (relative immune composition)
  benchmark : leave-one-patient-out on the discovery data: reference built without a patient, that patient's
              biopsy pseudobulk deconvolved, estimate compared with the true (labelled) proportion

Amendment (2026-12-08, made after the first run, using no response labels): in whole-tumour samples the
first run estimated a memory-like CD8 fraction of exactly zero in most patients, because some marker genes
are also expressed by tumour or stromal cells, which the immune-only reference does not contain. The
markers are therefore restricted to immune-specific genes: genes whose bulk expression correlates with the
pan-immune gene PTPRC (CD45) (Spearman >= 0.3 in at least three of the four cohorts). This filter and its
check (share of samples with a defined estimate) do not use response. Both versions are saved; the
unfiltered run is kept as "v1 (all markers)".

Output: results/tables/aligned_benchmark.tsv, aligned_fractions.tsv, aligned_metrics.tsv,
        results/figures/fig13_aligned_validation.png
"""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.optimize import nnls
from scipy.stats import mannwhitneyu, spearmanr
from sklearn.metrics import roc_auc_score

from common import get_logger, load_config, set_seed
from io_sade_feldman import read_expression

log = get_logger("11_aligned")
N_MARK = 40
MIN_TPM = 5.0            # a marker must average at least this in its own state
DROP = {"T_other"}       # too few cells for a stable reference profile
COHORTS = ["hugo", "riaz", "gide", "liu"]
MEM, EXH = "CD8_memory_like", "CD8_exhausted"


def pick_markers(ref: pd.DataFrame, n: int, allowed=None) -> dict[str, list[str]]:
    """ref: genes x states, linear. Most specific genes per state (optionally among `allowed` genes)."""
    lg = np.log2(ref + 1)
    out = {}
    for s in ref.columns:
        other = lg.drop(columns=s).max(axis=1)
        spec = (lg[s] - other)[ref[s] >= MIN_TPM]
        if allowed is not None:
            spec = spec[spec.index.isin(allowed)]
        out[s] = spec.nlargest(n).index.tolist()
    return out


def deconvolve(ref: pd.DataFrame, markers: dict, mix: pd.DataFrame) -> pd.DataFrame:
    """mix: genes x samples, linear. Returns samples x states fractions (sum to 1)."""
    genes = sorted({g for v in markers.values() for g in v})
    S = ref.loc[genes].to_numpy(float)
    w = 1.0 / S.mean(axis=1, keepdims=True)          # equal weight per gene
    rows = {}
    for smp in mix.columns:
        f, _ = nnls(S * w, mix.loc[genes, smp].to_numpy(float) * w[:, 0])
        rows[smp] = f / f.sum() if f.sum() > 0 else f
    return pd.DataFrame(rows, index=ref.columns).T


def mem_share(fr: pd.DataFrame) -> pd.Series:
    den = fr[MEM] + fr[EXH]
    return (fr[MEM] / den).where(den > 0)


def boot_auc(y, s, n_boot, rng):
    pos, neg = np.where(y == 1)[0], np.where(y == 0)[0]
    b = [roc_auc_score(y[i], s[i]) for i in
         (np.concatenate([rng.choice(pos, len(pos)), rng.choice(neg, len(neg))]) for _ in range(n_boot))]
    return np.percentile(b, [2.5, 97.5])


def main() -> None:
    cfg = load_config()
    seed = cfg["seed"]
    set_seed(seed)
    rng = np.random.default_rng(seed)
    nb = cfg["validation"]["n_bootstrap_ci"]
    raw, bulk = cfg["paths"]["raw"], cfg["paths"]["processed"] / "bulk"
    tabs, figs = cfg["paths"]["tables"], cfg["paths"]["figures"]

    # ---------- single-cell reference ----------
    X, cells, genes, _ = read_expression(next((raw / "sade_feldman").glob("*TPM*")), min_cells=10)
    lab = pd.read_csv(tabs / "cell_states.tsv", sep="\t", index_col=0)
    keep = [i for i, c in enumerate(cells) if c in lab.index and lab.at[c, "cell_state"] not in DROP]
    X = X[keep].tocsr()
    lab = lab.loc[[cells[i] for i in keep]]
    X.data = np.expm1(X.data * np.log(2.0))           # log2(TPM+1) -> linear TPM, keeps sparsity
    log.info("reference cells: %d, states: %s", X.shape[0], lab.cell_state.value_counts().to_dict())

    expr = {c: pd.read_csv(bulk / f"{c}_expr.tsv.gz", sep="\t", index_col=0) for c in COHORTS}
    common = sorted(set(genes).intersection(*(set(e.index) for e in expr.values())))
    gi = pd.Index(genes).get_indexer(common)
    X = X[:, gi]
    log.info("genes shared by single-cell data and all four bulk cohorts: %d", len(common))

    # label-blind immune-specific gene set: tracks PTPRC (CD45) across samples in >= 3 of 4 bulk cohorts
    votes = sum(((expr[c].loc[common].T.rank().corrwith(expr[c].loc["PTPRC"].rank())) >= 0.3).astype(int) for c in COHORTS)
    immune = set(votes.index[votes >= 3])
    log.info("immune-specific genes (track PTPRC in >= 3 cohorts): %d of %d", len(immune), len(common))

    # sums per (biopsy, state) so any leave-one-patient-out reference is cheap
    grp = lab["sample"].astype(str) + "|" + lab["cell_state"].astype(str)
    codes, uniq = pd.factorize(grp)
    ind = sp.csr_matrix((np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(uniq), len(codes)))
    sums = pd.DataFrame((ind @ X).toarray(), index=uniq, columns=common)
    cnt = pd.Series(np.asarray(ind.sum(axis=1)).ravel(), index=uniq)
    g_sample = pd.Series([u.split("|")[0] for u in uniq], index=uniq)
    g_state = pd.Series([u.split("|")[1] for u in uniq], index=uniq)
    samp_pat = lab.drop_duplicates("sample").set_index("sample")["patient"].astype(str)
    states = sorted(g_state.unique())

    def reference(exclude_patient=None) -> pd.DataFrame:
        m = np.ones(len(uniq), bool) if exclude_patient is None else (g_sample.map(samp_pat) != exclude_patient).to_numpy()
        s = sums[m].groupby(g_state[m]).sum()
        n = cnt[m].groupby(g_state[m]).sum()
        return (s.T / n).reindex(columns=states)

    # ---------- benchmark: leave-one-patient-out on discovery biopsies ----------
    true_n = cnt.groupby([g_sample, g_state]).sum().unstack(fill_value=0).reindex(columns=states, fill_value=0)
    true_fr = true_n.div(true_n.sum(axis=1), axis=0)
    VERSIONS = {"immune-specific markers (main)": immune, "v1 (all markers)": None}
    bench, est_by = [], {}
    for ver, allowed in VERSIONS.items():
        est_rows = []
        for pat in sorted(samp_pat.unique()):
            ref = reference(pat)
            mk = pick_markers(ref, N_MARK, allowed)
            smps = samp_pat.index[samp_pat == pat]
            pb = pd.DataFrame({s: sums[(g_sample == s).to_numpy()].sum() / cnt[(g_sample == s).to_numpy()].sum() for s in smps})
            est_rows.append(deconvolve(ref, mk, pb))
        est = pd.concat(est_rows).loc[true_fr.index]
        est_by[ver] = est
        bench.append({"version": ver, "quantity": "memory-like share of CD8 (primary)", "n_biopsies": len(est),
                      "spearman": spearmanr(mem_share(est), mem_share(true_fr), nan_policy="omit")[0]})
        for s in states:
            bench.append({"version": ver, "quantity": f"fraction: {s}", "n_biopsies": len(est),
                          "spearman": spearmanr(est[s], true_fr[s])[0]})
    est = est_by["immune-specific markers (main)"]
    bench = pd.DataFrame(bench)
    bench.to_csv(tabs / "aligned_benchmark.tsv", sep="\t", index=False)
    log.info("benchmark (leave-one-patient-out, discovery pseudobulk):\n%s", bench.round(2).to_string(index=False))

    # ---------- bulk cohorts ----------
    ref = reference()
    mk = pick_markers(ref, N_MARK, immune)
    mk_v1 = pick_markers(ref, N_MARK)
    pd.DataFrame([(s, g) for s, v in mk.items() for g in v], columns=["cell_state", "gene"]).to_csv(
        tabs / "aligned_marker_genes.tsv", sep="\t", index=False)
    # within-CD8 contrast for the unit-free sensitivity score
    lg = np.log2(ref + 1)
    okm = (ref[[MEM, EXH]].max(axis=1) >= MIN_TPM) & ref.index.isin(immune)
    d = (lg[MEM] - lg[EXH])[okm]
    up, down = d.nlargest(20).index.tolist(), d.nsmallest(20).index.tolist()
    log.info("log-ratio markers: memory-like %s ... ; exhausted %s ...", up[:8], down[:8])

    labels = pd.read_csv(bulk / "bulk_labels.tsv", sep="\t")
    fr_all, rows = [], []
    quantities = {"memory-like share of CD8 (primary)": +1, "CD8 exhausted fraction": -1, "B-cell fraction": +1,
                  "marker log-ratio memory/exhausted (sensitivity)": +1, "memory-like share of CD8, v1 (all markers)": +1}
    for c in COHORTS:
        L = labels[labels.cohort == c].set_index("patient")
        L = L[L.response.isin(["R", "NR"])]
        E = expr[c].loc[common, L.index]
        fr = deconvolve(ref, mk, np.power(2.0, E) - 1)
        fr["memory-like share of CD8 (primary)"] = mem_share(fr)
        fr["memory-like share of CD8, v1 (all markers)"] = mem_share(deconvolve(ref, mk_v1, np.power(2.0, E) - 1))
        fr["CD8 exhausted fraction"] = fr[EXH]
        fr["B-cell fraction"] = fr["B"]
        fr["marker log-ratio memory/exhausted (sensitivity)"] = E.loc[up].mean() - E.loc[down].mean()
        fr["cohort"], fr["response"] = c, L.response
        fr_all.append(fr)
        y = (L.response == "R").astype(int).to_numpy()
        for q, sign in quantities.items():
            v = fr[q].to_numpy(float)
            ok = ~np.isnan(v)
            a = roc_auc_score(y[ok], v[ok])
            lo, hi = boot_auc(y[ok], v[ok], nb, rng)
            p = mannwhitneyu(v[ok][y[ok] == 1], v[ok][y[ok] == 0], alternative="two-sided")[1]
            rows.append({"cohort": c, "quantity": q, "expected_direction": "higher in R" if sign > 0 else "lower in R",
                         "n": int(ok.sum()), "n_undefined": int((~ok).sum()), "share_zero": float(np.mean(v[ok] == 0)), "median_R": np.median(v[ok][y[ok] == 1]), "median_NR": np.median(v[ok][y[ok] == 0]),
                         "AUROC": a, "CI_low": lo, "CI_high": hi, "mannwhitney_p": p})
    F = pd.concat(fr_all)
    F.to_csv(tabs / "aligned_fractions.tsv", sep="\t")

    # cohort-stratified combined AUROC with bootstrap within cohort x class
    def strat(df, q):
        num = den = 0.0
        for _, g in df.groupby("cohort"):
            g = g.dropna(subset=[q])
            yy = (g.response == "R").astype(int)
            w = yy.sum() * (1 - yy).sum()
            num += w * roc_auc_score(yy, g[q]); den += w
        return num / den
    Fi = F.reset_index(drop=True)
    groups = [g.index.to_numpy() for _, g in Fi.groupby(["cohort", "response"])]
    for q, sign in quantities.items():
        bs = [strat(Fi.iloc[np.concatenate([rng.choice(g, len(g)) for g in groups])], q) for _ in range(nb)]
        lo, hi = np.percentile(bs, [2.5, 97.5])
        rows.append({"cohort": "combined (cohort-stratified)", "quantity": q,
                     "expected_direction": "higher in R" if sign > 0 else "lower in R", "n": int(Fi[q].notna().sum()),
                     "AUROC": strat(Fi, q), "CI_low": lo, "CI_high": hi})
    met = pd.DataFrame(rows)
    met.to_csv(tabs / "aligned_metrics.tsv", sep="\t", index=False)
    log.info("\n%s", met.round(3).to_string(index=False))

    # ---------- figure ----------
    q = "memory-like share of CD8 (primary)"
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.2), gridspec_kw={"width_ratios": [1, 1.6, 1.2]})
    ax[0].scatter(mem_share(true_fr) * 100, mem_share(est) * 100, s=18, color="#14213D")
    ax[0].plot([0, 100], [0, 100], "--", c="grey", lw=0.8)
    ax[0].set(xlabel="true memory-like share of CD8 (%)", ylabel="estimated by deconvolution (%)",
              title=f"Benchmark on discovery biopsies\nSpearman = {bench.spearman.iloc[0]:.2f}")
    r = np.random.default_rng(0)
    for i, c in enumerate(COHORTS):
        for j, (resp, col) in enumerate([("R", "#2a6fdb"), ("NR", "#d1495b")]):
            v = F[(F.cohort == c) & (F.response == resp)][q].dropna() * 100
            x0 = i * 2.4 + j * 0.9
            ax[1].boxplot(v, positions=[x0], widths=0.6, showfliers=False, medianprops=dict(color="black", lw=1.6))
            ax[1].scatter(x0 + r.uniform(-0.15, 0.15, len(v)), v, s=9, color=col, alpha=0.7)
    ax[1].set_xticks([i * 2.4 + 0.45 for i in range(4)], [c.capitalize() for c in COHORTS])
    ax[1].set(ylabel="estimated memory-like share of CD8 (%)", title="Bulk cohorts: responders (blue) vs non-responders (red)")
    m = met[met.quantity == q]
    yy = np.arange(len(m))[::-1]
    ax[2].errorbar(m.AUROC, yy, xerr=[m.AUROC - m.CI_low, m.CI_high - m.AUROC], fmt="o", color="#14213D", capsize=3)
    ax[2].axvline(0.5, ls="--", c="grey", lw=0.8)
    ax[2].set_yticks(yy, [c.split(" (")[0].capitalize() for c in m.cohort])
    ax[2].set(xlim=(0.1, 1.0), xlabel="AUROC (95% CI)", title="Memory-like share of CD8 vs response")
    for a in ax:
        a.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(figs / "fig13_aligned_validation.png", dpi=200)


if __name__ == "__main__":
    main()
