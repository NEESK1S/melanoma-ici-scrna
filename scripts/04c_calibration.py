"""Step 4c - calibration of the step-4 model's out-of-fold probabilities (discovery set).

Uses only the held-out predictions from nested leave-one-patient-out CV (loocv_predictions.tsv),
so no patient is scored by a model that saw it. With 19 patients the curve is coarse, so the
Brier score is compared with the "always predict the prevalence" reference.
External cohorts are scored with a rank score (no probabilities), so calibration does not apply there.

Output: results/tables/calibration.tsv, results/figures/fig4c_calibration.png
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.calibration import calibration_curve
from sklearn.metrics import brier_score_loss

from common import get_logger, load_config

log = get_logger("04c_calibration")
cfg = load_config()
tabs, figs = cfg["paths"]["tables"], cfg["paths"]["figures"]
p = pd.read_csv(tabs / "loocv_predictions.tsv", sep="\t")
y = (p["response"] == "R").astype(int).to_numpy()
prob = p["Signature (model probability)"].to_numpy()
brier = brier_score_loss(y, prob)
ref = brier_score_loss(y, np.full_like(prob, y.mean(), dtype=float))
frac, mean_pred = calibration_curve(y, prob, n_bins=4, strategy="quantile")
out = pd.DataFrame([{"n": len(y), "prevalence": y.mean(), "brier": brier, "brier_reference_prevalence": ref,
                     "brier_skill_score": 1 - brier / ref, "mean_predicted": prob.mean(),
                     "share_pred_below_0.1_or_above_0.9": float(np.mean((prob < 0.1) | (prob > 0.9)))}])
out.to_csv(tabs / "calibration.tsv", sep="\t", index=False)
log.info("\n%s", out.round(3).to_string(index=False))

fig, ax = plt.subplots(1, 2, figsize=(9, 4))
ax[0].plot([0, 1], [0, 1], "k--", lw=0.8)
ax[0].plot(mean_pred, frac, "o-")
ax[0].set(xlabel="mean predicted probability (quartile bins)", ylabel="observed responder fraction",
          title=f"Calibration (out-of-fold, n={len(y)})\nBrier {brier:.3f} vs {ref:.3f} reference")
for lab, col in [(0, "#d62728"), (1, "#1f77b4")]:
    ax[1].hist(prob[y == lab], bins=np.linspace(0, 1, 11), alpha=0.6, color=col,
               label="responder" if lab else "non-responder")
ax[1].set(xlabel="predicted probability of response", ylabel="patients", title="Distribution of predictions")
ax[1].legend()
fig.tight_layout()
fig.savefig(figs / "fig4c_calibration.png", dpi=200)
