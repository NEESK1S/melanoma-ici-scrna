"""Early diagnostic plots for Step 12. Use 19_report_figures.py for the fourth draft."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle, FancyArrowPatch
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
METHODS = {
    "Filter: ANOVA F (t-test)": "ANOVA F (t-test)",
    "Filter: mutual information": "Mutual information",
    "Filter: Spearman correlation": "Spearman correlation",
    "Wrapper: recursive feature elimination": "Recursive elimination",
    "Embedded: L1 logistic regression": "L1 logistic regression",
    "Embedded: elastic net": "Elastic net",
    "Embedded: random forest": "Random forest",
    "Embedded: gradient boosted trees": "Gradient boosting",
}
METRICS = {"accuracy": "#0072B2", "sensitivity": "#D07800", "specificity": "#575A61"}
COHORTS = ["hugo", "riaz", "gide"]
W = 6.9 * 72  # dimensions in typographic points at the report's display width


def save(fig, path):
    fig.savefig(path, dpi=400, facecolor="white")
    plt.close(fig)


def design(out):
    """Five stages in the report, with selection and freezing distinguished."""
    h = 88
    fig = plt.figure(figsize=(W / 72, h / 72))
    ax = fig.add_axes((0, 0, 1, 1), xlim=(0, W), ylim=(0, h))
    ax.axis("off")
    stages = [
        ("1. Discovery", "Liu bulk RNA-seq\n118 patients", "#E3EFFB"),
        ("2. Compare", "8 selectors\n20 panel sizes\n5-fold CV × 10", "#E3EFFB"),
        ("3. Freeze", "Fit on all of Liu\nFix scaling, genes,\nweights and cutoff", "#E3EFFB"),
        ("4. Evaluate", "Hugo, Riaz, Gide\n118 patients", "#E6F2E3"),
        ("5. Explore", "Single-cell RNA-seq\nExpression across\nimmune states", "#F1E8F7"),
    ]
    gap = 12
    width = (W - 4 - 4 * gap) / 5
    for i, (label, body, fill) in enumerate(stages):
        x = 2 + i * (width + gap)
        ax.add_patch(FancyBboxPatch((x, 3), width, h - 6, boxstyle="round,pad=0,rounding_size=4",
                                    fc=fill, ec="#566171", lw=.75))
        ax.text(x + width / 2, 68, label, weight="bold", fontsize=9.3, ha="center", va="center")
        ax.text(x + width / 2, 32.5, body, fontsize=8.1, linespacing=1.39, ha="center", va="center")
        if i:
            ax.add_patch(FancyArrowPatch((x - gap + 1, h / 2), (x - 1, h / 2), arrowstyle="-|>",
                                         color="#536170", mutation_scale=7, linewidth=.95,
                                         shrinkA=0, shrinkB=0))
    save(fig, out / "fig15_design_bulk_discovery.png")


def performance(cv, val, liu_baseline, out):
    sizes = list(range(5, 101, 5))
    grid = cv.pivot(index="method", columns="n_genes", values="balanced_accuracy")
    if set(grid.index) != set(METHODS) or sorted(grid.columns) != sizes or grid.isna().any().any():
        raise ValueError("Expected 8 selectors × 20 panel sizes")
    grid = grid.loc[list(METHODS), sizes]
    selected = cv.loc[cv.chosen]
    if len(selected) != 1:
        raise ValueError("Expected one selected combination")
    choice = selected.iloc[0]
    peak = cv.loc[cv.balanced_accuracy.idxmax()]
    h = 196
    fig = plt.figure(figsize=(W / 72, h / 72))
    def axis(x, y, w, height):
        return fig.add_axes([x / W, y / h, w / W, height / h])
    def text(x, y, s, **kwargs):
        return fig.text(x / W, y / h, s, va="center", **kwargs)

    # (a) Colour denotes balanced accuracy, not the accuracy shown in panel b.
    text(2, 187, "a", fontsize=11, weight="bold")
    text(18, 187, "Liu cross-validation", fontsize=9.2, weight="bold")
    text(2, 170, "Balanced accuracy", fontsize=7.8)
    ax = axis(88, 32, 169, 125)
    values = grid.to_numpy()
    lower = np.floor(min(.50, values.min()) * 50) / 50
    upper = np.ceil(max(.62, values.max()) * 50) / 50
    img = ax.imshow(values, cmap="Blues", interpolation="nearest", aspect="auto", vmin=lower, vmax=upper)
    ax.set_xticks(range(0, 20, 2), range(5, 101, 10))
    ax.set_yticks(range(8), list(METHODS.values()))
    ax.tick_params(axis="both", length=0, pad=3.5, labelsize=7.1)
    ax.set_xlabel("Genes selected (5–100 in steps of 5)", fontsize=8, labelpad=4)
    for spine in ax.spines.values():
        spine.set_visible(False)
    for y in [2.5, 3.5]:
        ax.axhline(y, color="white", lw=1.2)
    for item, color, label, x, inset in [
        (choice, "#EA7300", "Selected", 123, .5),
        (peak, "#121212", "Highest mean", 188, 1.8 if peak.name == choice.name else .5),
    ]:
        r, c = grid.index.get_loc(item.method), grid.columns.get_loc(item.n_genes)
        dx, dy = inset * 20 / 169, inset * 8 / 125
        for edge, weight in [("white", 2.15), (color, 1.24)]:
            ax.add_patch(Rectangle((c - .5 + dx, r - .5 + dy), 1 - 2*dx, 1 - 2*dy, fill=False,
                                   ec=edge, lw=weight, clip_on=False))
        fig.add_artist(Rectangle((x / W, 166.8 / h), 6.6 / W, 6.6 / h, transform=fig.transFigure,
                                 fill=False, ec=color, lw=1.1))
        text(x + 10, 170, label, fontsize=7.3)
    cax = axis(263, 32, 6, 125)
    bar = fig.colorbar(img, cax=cax, ticks=np.linspace(lower, upper, 4), format="%.2f")
    bar.outline.set_visible(False)
    bar.ax.tick_params(labelsize=6.8, length=1.8, pad=2, width=.55)

    # (b) Open points are CV estimates with selection repeated in each fold.
    text(302, 187, "b", fontsize=11, weight="bold")
    text(317, 187, f"{int(choice.n_genes)}-gene panel performance", fontsize=9.2, weight="bold")
    ax = axis(325, 32, 168, 125)
    keys = []
    for offset, (metric, colour) in zip([-.18, .045, .27], METRICS.items()):
        keys.append(Line2D([], [], lw=0, marker="o", ms=4.5, color=colour, label=metric.title()))
        ax.scatter(offset, choice[metric], facecolors="white", edgecolors=colour, s=20, lw=1, zorder=4)
        for i, c in enumerate(COHORTS, 1):
            item = val.loc[c]
            mean = item[metric]
            lo, hi = item[metric + "_lo"], item[metric + "_hi"]
            if not 0 <= lo <= mean <= hi <= 1:
                raise ValueError(f"{c} {metric}: check confidence limits")
            ax.errorbar(i+offset, mean, yerr=[[mean-lo], [hi-mean]], fmt="o", color=colour,
                        ms=3.8, mew=.8, lw=.9, capsize=2.0, zorder=3)
    fig.legend(handles=keys, loc="center", bbox_to_anchor=(399 / W, 170 / h), ncol=3, frameon=False,
               fontsize=7.05, handlelength=.95, handletextpad=.27, columnspacing=.79, borderaxespad=0)
    # Cohort prevalence determines all-NR accuracy. It is not a universal 50%.
    baselines = [liu_baseline] + [val.loc[c, "always_NR_accuracy"] for c in COHORTS]
    ax.scatter(np.arange(4)-.375, baselines, marker="_", s=33, color="black", lw=1.6, zorder=4)
    ax.set_xlim(-.56, 3.52)
    ax.set_ylim(-.025, 1.025)
    ax.set_xticks(range(4), ["Liu (CV)", "Hugo", "Riaz", "Gide"])
    ax.set_yticks(np.linspace(0, 1, 6))
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#DFE3E8", lw=.55)
    ax.tick_params(labelsize=7.1, length=2, pad=2.5, width=.55)
    ax.spines[["right", "top"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_linewidth(.55)
    fig.add_artist(Line2D([336/W, 343/W], [7/h, 7/h], transform=fig.transFigure, color="black", lw=1.6))
    text(347, 7, "Accuracy if all are predicted NR", fontsize=7.35)
    save(fig, out / "fig14_bulk_discovery_validation.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path, default=ROOT / "results/tables/revision4")
    parser.add_argument("--out", type=Path, default=ROOT / "results/figures/revision4")
    args = parser.parse_args()
    cv = pd.read_csv(args.tables / "cv_summary.tsv", sep="\t")
    val = pd.read_csv(args.tables / "external" / "validation.tsv", sep="\t", index_col="cohort")
    model = json.loads((args.tables / "locked_model.json").read_text(encoding="utf-8"))
    if model["n"] != 118 or val.loc[COHORTS, "n"].sum() != 118:
        raise ValueError("Check sample sizes before using the design diagram")
    args.out.mkdir(exist_ok=True, parents=True)
    with plt.rc_context({"font.family": "DejaVu Sans", "text.color": "#121921",
                         "axes.labelcolor": "#121921", "xtick.color": "#121921", "ytick.color": "#121921"}):
        design(args.out)
        performance(cv, val, model["always_NR"]["accuracy"], args.out)


if __name__ == "__main__":
    main()
