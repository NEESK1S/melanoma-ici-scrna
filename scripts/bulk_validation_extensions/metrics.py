"""Patient-level discrimination and paired bootstrap intervals."""

import numpy as np
from scipy.stats import rankdata

SEED = 718
N_BOOTSTRAP = 2000


def auc(y, scores):
    y = np.asarray(y)
    n_positive = int(y.sum())
    n_negative = len(y) - n_positive
    ranks = rankdata(scores)
    return float(
        (ranks[y == 1].sum() - n_positive * (n_positive + 1) / 2)
        / (n_positive * n_negative)
    )


def bootstrap_scores(y, scores, seed):
    """Resample within response classes, keeping each patient's scores paired."""
    positive = np.flatnonzero(y == 1)
    negative = np.flatnonzero(y == 0)
    rng = np.random.default_rng(seed)
    estimates = np.empty((N_BOOTSTRAP, scores.shape[1]))
    for i in range(N_BOOTSTRAP):
        sample = np.r_[rng.choice(positive, len(positive)), rng.choice(negative, len(negative))]
        estimates[i] = [auc(y[sample], column[sample]) for column in scores.T]
    return estimates
