"""Patient-level paired discrimination statistics for frozen prediction scores."""
import numpy as np
from scipy.stats import norm, rankdata
from sklearn.metrics import average_precision_score


def auc(y, scores):
    y = np.asarray(y, dtype=int)
    m, n = int(y.sum()), int((y == 0).sum())
    if m == 0 or n == 0:
        raise ValueError('AUROC requires both classes')
    r = rankdata(scores, method='average')
    return float((r[y == 1].sum() - m * (m + 1) / 2) / (m * n))


def paired_delong(y, a, b):
    """DeLong U-statistic covariance, including half-credit for tied scores."""
    y = np.asarray(y)
    scores = np.asarray([a, b], dtype=float)
    pos, neg = scores[:, y == 1], scores[:, y == 0]
    m, n = pos.shape[1], neg.shape[1]
    if min(m, n) < 2:
        return dict(delta=float('nan'), variance=float('nan'), p=float('nan'), test_status='undefined: fewer than two patients in a class')
    kernel = (pos[:, :, None] > neg[:, None, :]).astype(float)
    kernel += .5 * (pos[:, :, None] == neg[:, None, :])
    estimates = kernel.mean(axis=(1, 2))
    covariance = np.cov(kernel.mean(axis=2), ddof=1) / m + np.cov(kernel.mean(axis=1), ddof=1) / n
    contrast = np.array([1., -1.])
    delta = float(estimates[0] - estimates[1])
    variance = max(0., float(contrast @ covariance @ contrast))
    if variance > 1e-15:
        p = float(2 * norm.sf(abs(delta) / np.sqrt(variance)))
        status = 'ok'
    elif abs(delta) < 1e-12:
        p, status = 1., 'zero difference with degenerate empirical variance'
    else:
        p, status = float('nan'), 'undefined: nonzero difference with zero empirical variance'
    return dict(delta=delta, variance=variance, p=p, test_status=status)


def bh_adjust(p):
    p = np.asarray(p, dtype=float)
    valid = np.isfinite(p)
    # Keep the prespecified family size. Undefined tests are never discoveries.
    working = np.where(valid, p, 1.)
    order = np.argsort(working)
    adjusted = np.minimum.accumulate((working[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    out = np.empty(len(p)); out[order] = np.minimum(adjusted, 1.)
    out[~valid] = np.nan
    return out


def paired_bootstrap(y, score_matrix, replicates, seed):
    """Stratified resampling keeps cohort class counts; all methods share draws."""
    y = np.asarray(y, dtype=int)
    scores = np.asarray(score_matrix, dtype=float)
    pos, neg = np.flatnonzero(y == 1), np.flatnonzero(y == 0)
    rng = np.random.default_rng(seed)
    out_auc = np.empty((replicates, scores.shape[1])); out_ap = out_auc.copy()
    for r in range(replicates):
        idx = np.r_[rng.choice(pos, len(pos), replace=True), rng.choice(neg, len(neg), replace=True)]
        for j in range(scores.shape[1]):
            out_auc[r, j] = auc(y[idx], scores[idx, j])
            out_ap[r, j] = average_precision_score(y[idx], scores[idx, j])
    return out_auc, out_ap
