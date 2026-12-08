"""Step 10 - clean presentation / report figures, redrawn from saved result tables.

No analysis happens here: every number is read from results/tables (and the UMAP coordinates from
data/processed/sc_annotated.h5ad). Plain-English labels, one message per figure, one palette.

Output: results/figures/presentation/P1_...png - P8_...png
"""
from __future__ import annotations

import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch
from sklearn.metrics import roc_curve

from common import get_logger, load_config

log = get_logger("10_figures")
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titleweight": "bold", "axes.titlesize": 12, "savefig.dpi": 220,
                     "savefig.bbox": "tight"})
R_COL, NR_COL = "#2a6fdb", "#d1495b"
METHOD_COL = {"Single-cell signature": "#2a6fdb", "Ayers T-cell score": "#2e933c", "CD8A": "#8a8a8a",
              "Bulk model, LASSO": "#7b4fb3", "Bulk model, ridge": "#b5835a"}
NICE = {"CD8_memory_like": "CD8 memory-like", "CD8_exhausted": "CD8 exhausted", "CD4_T": "CD4 T",
        "Treg": "Regulatory T", "NK": "NK", "B": "B cells", "Plasma": "Plasma", "Myeloid": "Myeloid",
        "DC": "Dendritic", "T_mixed": "T (mixed CD4/CD8)", "T_other": "T (other)",
        "memory_like_share_of_CD8": "Memory-like share of CD8 T cells"}
COHORT = {"hugo": "Hugo", "riaz": "Riaz", "gide": "Gide", "liu": "Liu", "combined": "All four\n(combined)"}


def p1_design(out):
    fig, ax = plt.subplots(figsize=(13, 2.9))
    ax.axis("off")
    boxes = [
        ("Discover", "Single-cell RNA-seq\n19 pretreatment biopsies\ncell states vs response", "#dbe7fb"),
        ("Align", "Estimate the same\nCD8 states in bulk\n(markers, deconvolution)", "#e3f1e0"),
        ("Validate", "4 bulk RNA-seq cohorts\n236 patients\nresponders vs non-responders", "#e3f1e0"),
        ("Model", "L1 logistic regression\n5-gene signature\nfrozen, then tested", "#dbe7fb"),
        ("Interpret", "T-cell state vs\nT-cell abundance;\ncohort differences", "#efe3f6"),
    ]
    w, h, gap = 0.15, 0.74, 0.05
    for i, (t, body, col) in enumerate(boxes):
        x = 0.01 + i * (w + gap)
        ax.add_patch(FancyBboxPatch((x, 0.08), w, h, boxstyle="round,pad=0.01,rounding_size=0.02",
                                    fc=col, ec="#555", lw=1, transform=ax.transAxes))
        ax.text(x + w / 2, 0.68, t, ha="center", va="center", fontsize=13, weight="bold", transform=ax.transAxes)
        ax.text(x + w / 2, 0.36, body, ha="center", va="center", fontsize=9.5, transform=ax.transAxes)
        if i < len(boxes) - 1:
            ax.annotate("", (x + w + gap - 0.012, 0.45), (x + w + 0.012, 0.45), xycoords="axes fraction",
                        arrowprops=dict(arrowstyle="-|>", lw=1.5, color="#444"))
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.set_title("Study design: discover in single cells, test once in bulk tumours", loc="left")
    fig.savefig(out / "P1_study_design.png")


def p2_umap(cfg, out):
    import anndata as ad
    a = ad.read_h5ad(cfg["paths"]["processed"] / "sc_annotated.h5ad", backed="r")
    xy, st = a.obsm["X_umap"], a.obs["cell_state"].astype(str).to_numpy()
    fig, ax = plt.subplots(figsize=(7.5, 6))
    cmap = plt.get_cmap("tab20")
    for i, s in enumerate(sorted(set(st))):
        m = st == s
        ax.scatter(xy[m, 0], xy[m, 1], s=1.2, color=cmap(i % 20), rasterized=True,
                   label=f"{NICE.get(s, s)} ({m.sum():,})")
        if s in {"CD8_exhausted", "CD8_memory_like", "B", "Myeloid", "Treg"}:
            ax.text(np.median(xy[m, 0]), np.median(xy[m, 1]), NICE.get(s, s), fontsize=9, ha="center",
                    va="center", weight="bold", bbox=dict(fc="white", ec="none", alpha=0.8, pad=1.2))
    ax.set(xticks=[], yticks=[], xlabel="UMAP 1", ylabel="UMAP 2")
    ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5), markerscale=8, frameon=False, fontsize=9,
              title="Cell state (cells)", title_fontsize=9)
    ax.set_title(f"{len(st):,} immune cells, labelled from marker genes (response not used)", loc="left")
    fig.savefig(out / "P2_cell_states_umap.png")


def p3_cells(cfg, out):
    t = cfg["paths"]["tables"]
    prop = pd.read_csv(t / "state_proportions_pre.tsv", sep="\t")
    q = pd.read_csv(t / "state_association_pre.tsv", sep="\t").set_index("cell_state")["q_BH"]
    panels = [("memory_like_share_of_CD8", "Memory-like share\nof CD8 T cells"),
              ("CD8_exhausted", "Exhausted CD8 T cells\n(% of immune cells)"),
              ("B", "B cells\n(% of immune cells)")]
    fig, axes = plt.subplots(1, 3, figsize=(11, 4.2))
    rng = np.random.default_rng(0)
    for ax, (col, lab) in zip(axes, panels):
        for i, (r, c) in enumerate([("R", R_COL), ("NR", NR_COL)]):
            v = prop.loc[prop.response == r, col] * 100
            ax.boxplot(v, positions=[i], widths=0.5, showfliers=False,
                       medianprops=dict(color="black", lw=2))
            ax.scatter(i + rng.uniform(-0.12, 0.12, len(v)), v, color=c, s=30, zorder=3)
        ax.set_xticks([0, 1], ["Responders\n(n=9)", "Non-responders\n(n=10)"])
        ax.set_ylabel("%")
        ax.set_title(f"{lab}\nFDR q = {q[col]:.3f}", fontsize=11)
    fig.suptitle("Responders start treatment with more memory-like and fewer exhausted CD8 T cells "
                 "(reproduces Sade-Feldman 2018)", fontsize=12, weight="bold", x=0.02, ha="left")
    fig.tight_layout()
    fig.savefig(out / "P3_key_cell_differences.png")


def p4_internal(cfg, out):
    t = cfg["paths"]["tables"]
    p = pd.read_csv(t / "loocv_predictions.tsv", sep="\t")
    met = pd.read_csv(t / "loocv_metrics.tsv", sep="\t").set_index("method")
    y = (p.response == "R").astype(int)
    fig, ax = plt.subplots(figsize=(6, 5.2))
    for col, name, c, lw in [("Signature (rank score)", "5-gene signature", METHOD_COL["Single-cell signature"], 3),
                             ("TCF7", "TCF7 alone", "#e8a33d", 1.5),
                             ("Ayers T-cell-inflamed", "Ayers T-cell score", METHOD_COL["Ayers T-cell score"], 1.5)]:
        f, tp, _ = roc_curve(y, p[col])
        r = met.loc[col]
        ax.step(f, tp, where="post", color=c, lw=lw, label=f"{name}: {r.AUROC:.2f} [{r.CI_low:.2f}–{r.CI_high:.2f}]")
    ax.plot([0, 1], [0, 1], "--", c="grey", lw=0.8)
    ax.set(xlabel="False positive rate", ylabel="True positive rate")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), fontsize=9, title="AUROC [95% CI]",
              title_fontsize=9, frameon=False)
    perm = met.loc["Signature (rank score)", "permutation_p"]
    ax.set_title(f"Internal test: patients the model never saw\n(19 patients, permutation p = {perm:.3f})", loc="left")
    fig.savefig(out / "P4_internal_validation.png")


def p5_external(cfg, out):
    m = pd.read_csv(cfg["paths"]["tables"] / "external_metrics.tsv", sep="\t")
    m = m[m.analysis.str.startswith(("primary", "cohort-stratified"))]
    names = {"Signature (rank score)": "Single-cell signature", "Ayers T-cell-inflamed": "Ayers T-cell score",
             "CD8A": "CD8A"}
    cohorts = ["hugo", "riaz", "gide", "liu", "combined"]
    fig, ax = plt.subplots(figsize=(10, 4.8))
    for i, (meth, lab) in enumerate(names.items()):
        d = m[m.method == meth].set_index("cohort").loc[cohorts]
        x = np.arange(len(cohorts)) + (i - 1) * 0.22
        ax.errorbar(x, d.AUROC, yerr=[d.AUROC - d.CI_low, d.CI_high - d.AUROC], fmt="o", ms=8 if i == 0 else 6,
                    capsize=3, color=METHOD_COL[lab], label=lab, lw=2 if i == 0 else 1.2)
    ax.axhline(0.5, ls="--", c="grey", lw=1)
    ax.text(4.45, 0.505, "chance", fontsize=8, color="grey", va="bottom")
    ns = m[m.method == "CD8A"].set_index("cohort").loc[cohorts, "n"]
    ax.set_xticks(range(len(cohorts)), [f"{COHORT[c]}\nn={int(n)}" for c, n in zip(cohorts, ns)])
    ax.axvspan(3.55, 4.45, color="#f2f2f2", zorder=0)
    ax.set(ylim=(0.1, 1.0), ylabel="AUROC (95% CI)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), fontsize=9, ncol=3, frameon=False)
    ax.set_title("External test: the frozen signature does not transfer to bulk tumours "
                 "(combined AUROC 0.50)", loc="left")
    fig.savefig(out / "P5_external_validation.png")


def p6_genes(cfg, out):
    d = pd.read_csv(cfg["paths"]["tables"] / "external_gene_diagnostics.tsv", sep="\t")
    genes = ["LTB", "CCR7", "FAM102A", "TNRC6B", "GZMH"]
    cohorts = ["hugo", "riaz", "gide", "liu"]
    A = d.pivot(index="gene", columns="cohort", values="AUROC_single_gene").loc[genes, cohorts]
    S = d.pivot(index="gene", columns="cohort", values="CI_excludes_0.5").loc[genes, cohorts]
    dirn = d.drop_duplicates("gene").set_index("gene").loc[genes, "discovery_direction"]
    # agreement with discovery: AUROC above 0.5 is good for up-genes, below 0.5 is good for down-genes
    agree = A.copy()
    for g in genes:
        agree.loc[g] = A.loc[g] - 0.5 if dirn[g] == "up_in_R" else 0.5 - A.loc[g]
    fig, ax = plt.subplots(figsize=(7.5, 4.3))
    im = ax.imshow(agree.to_numpy(float), cmap="RdBu", vmin=-0.3, vmax=0.3, aspect="auto")
    for i, g in enumerate(genes):
        for j, c in enumerate(cohorts):
            ax.text(j, i, f"{A.loc[g, c]:.2f}{'*' if S.loc[g, c] else ''}", ha="center", va="center", fontsize=10)
    ax.set_xticks(range(4), [COHORT[c] for c in cohorts])
    ax.set_yticks(range(5), [f"{g}  ({'↑' if dirn[g] == 'up_in_R' else '↓'} in responders)" for g in genes])
    cb = fig.colorbar(im, ax=ax, fraction=0.04)
    cb.set_ticks([-0.3, 0, 0.3], labels=["opposite to\ndiscovery", "no signal", "same as\ndiscovery"])
    cb.ax.tick_params(labelsize=8)
    ax.set_title("Exploratory: only LTB and CCR7 point the right way in every cohort\n"
                 "(single-gene AUROC; * = 95% CI excludes 0.5; blue = same direction as discovery)",
                 loc="left", fontsize=11)
    fig.savefig(out / "P6_gene_consistency.png")


def p8_loco(cfg, out):
    m = pd.read_csv(cfg["paths"]["tables"] / "loco_metrics.tsv", sep="\t")
    names = {"sc_signature": "Single-cell signature", "Ayers": "Ayers T-cell score",
             "LOCO_L1": "Bulk model, LASSO", "LOCO_L2": "Bulk model, ridge"}
    cohorts = ["hugo", "riaz", "gide", "liu", "combined"]
    fig, ax = plt.subplots(figsize=(10, 4.8))
    for i, (k, lab) in enumerate(names.items()):
        d = m[m.method == k].set_index("held_out").loc[cohorts]
        x = np.arange(len(cohorts)) + (i - 1.5) * 0.18
        ax.errorbar(x, d.AUROC, yerr=[d.AUROC - d.CI_low, d.CI_high - d.AUROC], fmt="o", ms=6, capsize=3,
                    color=METHOD_COL[lab], label=lab)
    ax.axhline(0.5, ls="--", c="grey", lw=1)
    ax.axvspan(3.55, 4.45, color="#f2f2f2", zorder=0)
    ax.set_xticks(range(len(cohorts)), [f"{COHORT[c]}\nheld out" if c != "combined" else COHORT[c] for c in cohorts])
    ax.set(ylim=(0.1, 1.0), ylabel="AUROC on the held-out cohort (95% CI)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), fontsize=9, ncol=4, frameon=False)
    ax.annotate("LASSO kept 0 genes\n(constant prediction)", (3 + 0.09, 0.5), xytext=(3.3, 0.22), fontsize=8,
                ha="center", arrowprops=dict(arrowstyle="->", lw=0.7))
    ax.set_title("Even a model trained on bulk tumours does not transfer between cohorts\n"
                 "Train on 3 cohorts, test on the 4th: the hard part is cohort-to-cohort, "
                 "not only single-cell-to-bulk", loc="left", fontsize=11)
    fig.savefig(out / "P8_leave_one_cohort_out.png")


def main() -> None:
    cfg = load_config()
    out = cfg["paths"]["figures"] / "presentation"
    out.mkdir(parents=True, exist_ok=True)
    p1_design(out)
    p2_umap(cfg, out)
    p3_cells(cfg, out)
    p4_internal(cfg, out)
    p5_external(cfg, out)
    p6_genes(cfg, out)
    shutil.copy(cfg["paths"]["figures"] / "fig10_riaz_prereg.png", out / "P7_riaz_preregistered_test.png")
    p8_loco(cfg, out)
    log.info("wrote %s", sorted(p.name for p in out.glob("*.png")))


if __name__ == "__main__":
    main()
