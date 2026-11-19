"""Render the two published figures from regenerated summary tables."""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np

from inputs import COHORTS


def intervals(axis, rows, values, lower, upper, y, **style):
    point = rows[values].to_numpy()
    errors = [point - rows[lower].to_numpy(), rows[upper].to_numpy() - point]
    axis.errorbar(point, y, xerr=errors, fmt="o", capsize=3, lw=1.5, **style)


def style_axis(axis, cohorts):
    axis.set_yticks(np.arange(len(cohorts)), cohorts)
    axis.tick_params(axis="y", length=0)
    axis.grid(axis="x", alpha=0.12)


def render(tables, output):
    cohorts = list(COHORTS)
    names = [name.capitalize() for name in cohorts]
    y = np.arange(len(cohorts))
    blue, orange = "#236B8E", "#C36A32"
    with plt.rc_context({
        "font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False,
        "axes.spines.right": False, "axes.spines.left": False,
    }):
        corr = tables["state_abundance_correlations"].set_index("cohort").loc[cohorts]
        prediction = tables["state_abundance_prediction"]
        plus_state = prediction.loc[prediction.model == "abundance_plus_state"].set_index("cohort").loc[cohorts]

        fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), sharey=True)
        intervals(axes[0], corr, "spearman_rho", "CI_low", "CI_high", y, color=blue)
        axes[0].set(xlim=(0, 1), xlabel="Spearman correlation", title="State score and T-cell abundance proxy")
        intervals(axes[1], plus_state, "delta_AUC_plus_state_minus_abundance", "delta_CI_low", "delta_CI_high", y, color=blue)
        axes[1].axvline(0, c="#92979B", ls="--", lw=1)
        axes[1].set(xlim=(-0.35, 0.3), xlabel="ΔAUROC: adding the state score", title="Incremental cross-cohort prediction")
        for axis in axes:
            style_axis(axis, names)
        axes[0].invert_yaxis()
        fig.tight_layout()
        fig.savefig(output / "state_abundance.png", dpi=200, bbox_inches="tight")
        plt.close(fig)

        metrics = tables["within_cross_metrics"]
        fig, axes = plt.subplots(1, 2, figsize=(10.6, 4.4), sharey=True)
        for axis, kind, title in zip(axes, ("L1", "L2"), ("LASSO", "Ridge")):
            rows = metrics.loc[metrics.kind == kind].set_index("cohort").loc[cohorts]
            for prefix, offset, color, label in (
                ("within", -0.11, blue, "Within cohort"), ("cross", 0.11, orange, "Cross cohort"),
            ):
                intervals(
                    axis, rows, f"{prefix}_AUROC", f"{prefix}_CI_low", f"{prefix}_CI_high",
                    y + offset, color=color, label=label, ms=6,
                )
            axis.axvline(0.5, color="#92979B", ls="--", lw=1)
            axis.set(xlim=(0.05, 1), xticks=[0.2, 0.4, 0.5, 0.6, 0.8, 1], xlabel="AUROC", title=title)
            style_axis(axis, [f"{name} (n={n})" for name, n in zip(names, rows.n)])
        axes[0].invert_yaxis()
        handles, labels = axes[0].get_legend_handles_labels()
        fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, 0.015), ncol=2, frameon=False)
        fig.tight_layout(rect=(0, 0.1, 1, 1))
        fig.savefig(output / "within_cross.png", dpi=200, bbox_inches="tight")
        plt.close(fig)
