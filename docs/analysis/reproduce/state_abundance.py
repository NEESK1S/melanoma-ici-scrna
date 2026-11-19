"""Correlation, conditional association and held-out prediction for two proxies."""

import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import norm, spearmanr
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from statsmodels.stats.multitest import multipletests

from inputs import COHORTS
from metrics import N_BOOTSTRAP, SEED, auc, bootstrap_scores


def adjust_families(rows):
    frame = pd.DataFrame(rows)
    frame["q_BH"] = np.nan
    for _, group in frame.groupby("family"):
        frame.loc[group.index, "q_BH"] = multipletests(group.p, method="fdr_bh")[1]
    return frame


def correlate(data, seed):
    abundance = data.abundance_proxy.to_numpy()
    state = data.state_proxy.to_numpy()
    rho, p_value = spearmanr(abundance, state)
    rng = np.random.default_rng(seed)
    draws = []
    for _ in range(N_BOOTSTRAP):
        sample = rng.integers(0, len(data), len(data))
        draws.append(spearmanr(abundance[sample], state[sample]).statistic)
    low, high = np.nanpercentile(draws, [2.5, 97.5])
    pearson = np.corrcoef(abundance, state)[0, 1]
    return {
        "n": len(data), "spearman_rho": rho, "CI_low": low, "CI_high": high,
        "p": p_value, "family": "state_abundance_4_tests", "pearson_r": pearson,
        "two_predictor_VIF": 1 / (1 - pearson**2),
    }


def association(data, features):
    predictors = data[features].astype(float)
    scale = predictors.std(ddof=0)
    if (scale < 1e-12).any():
        raise ValueError("Constant association predictor")
    design = sm.add_constant((predictors - predictors.mean()) / scale, has_constant="add")
    matrix = design.to_numpy()
    y = (data.response == "R").astype(int)
    if np.linalg.matrix_rank(matrix) != matrix.shape[1]:
        raise ValueError("Rank-deficient association model")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        fit = sm.GLM(y, design, family=sm.families.Binomial()).fit(maxiter=200)
    if caught or not fit.converged or not np.isfinite(fit.params).all() or fit.params.abs().max() > 20:
        raise ValueError(f"Unstable association fit: {[str(w.message) for w in caught]}")
    probability = np.asarray(fit.fittedvalues)
    weights = probability * (1 - probability)
    # Bernoulli score sandwich with an explicit HC3 leverage correction.
    bread = np.linalg.inv(matrix.T @ (weights[:, None] * matrix))
    leverage = weights * np.einsum("ij,jk,ik->i", matrix, bread, matrix)
    if np.any(leverage >= 1 - 1e-10):
        raise ValueError("HC3 leverage too close to one")
    scores = matrix * ((y.to_numpy() - probability) / (1 - leverage))[:, None]
    covariance = bread @ (scores.T @ scores) @ bread
    errors = pd.Series(np.sqrt(np.diag(covariance)), index=design.columns)
    for term in features:
        beta = fit.params[term]
        error = errors[term]
        quantile = norm.ppf(0.975)
        yield {
            "term": term, "log_OR": beta, "log_OR_SE_HC3": error,
            "OR_per_SD": np.exp(beta), "CI_low": np.exp(beta - quantile * error),
            "CI_high": np.exp(beta + quantile * error), "p": 2 * norm.sf(abs(beta / error)),
        }


def held_out_prediction(train, test, seed):
    feature_sets = {
        "abundance_only": ["abundance_proxy"], "abundance_plus_state": ["abundance_proxy", "state_proxy"],
    }
    y_train = (train.response == "R").astype(int)
    y_test = (test.response == "R").astype(int).to_numpy()
    scores = []
    for features in feature_sets.values():
        model = make_pipeline(
            StandardScaler(),
            LogisticRegression(C=1.0, penalty="l2", solver="lbfgs", max_iter=2000, random_state=SEED),
        )
        with warnings.catch_warnings():
            warnings.simplefilter("error", ConvergenceWarning)
            model.fit(train[features], y_train)
        scores.append(model.predict_proba(test[features])[:, 1])
    boots = bootstrap_scores(y_test, np.column_stack(scores), seed)
    delta_low, delta_high = np.percentile(boots[:, 1] - boots[:, 0], [2.5, 97.5])
    delta = auc(y_test, scores[1]) - auc(y_test, scores[0])
    for j, (name, prediction) in enumerate(zip(feature_sets, scores)):
        low, high = np.percentile(boots[:, j], [2.5, 97.5])
        yield {
            "model": name, "n": len(test), "R": int(y_test.sum()), "AUROC": auc(y_test, prediction),
            "CI_low": low, "CI_high": high, "average_precision": average_precision_score(y_test, prediction),
            "prevalence": y_test.mean(), "delta_AUC_plus_state_minus_abundance": delta,
            "delta_CI_low": delta_low, "delta_CI_high": delta_high,
        }


def analyze(data):
    correlations, associations, prediction = [], [], []
    models = {
        "unadjusted": ["state_proxy"],
        "adjusted": ["state_proxy", "abundance_proxy"],
        "CD8A_sensitivity": ["state_proxy", "CD8A_proxy"],
    }
    for i, cohort in enumerate(COHORTS):
        test = data.loc[data.cohort == cohort].reset_index(drop=True)
        train = data.loc[data.cohort != cohort]
        correlations.append({"cohort": cohort, **correlate(test, SEED + 100 + i)})
        for model, features in models.items():
            for result in association(test, features):
                associations.append({
                    "cohort": cohort, "model": model, "n": len(test),
                    "R": int((test.response == "R").sum()),
                    "family": f'{model}/{result["term"]}', **result,
                })
        prediction.extend(
            {"cohort": cohort, **row}
            for row in held_out_prediction(train, test, SEED + 300 + i)
        )
    return {
        "state_abundance_correlations": adjust_families(correlations),
        "conditional_associations": adjust_families(associations),
        "state_abundance_prediction": pd.DataFrame(prediction),
    }
