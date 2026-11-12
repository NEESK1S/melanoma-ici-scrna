"""Training functions: every fitted transform stays inside its training fold."""
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GridSearchCV, RepeatedStratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler


def tune_model(x, y, plan, seed):
    spec = plan['model']
    estimator = Pipeline([
        ('scale', StandardScaler()),
        ('logit', LogisticRegression(
            penalty=spec['penalty'], solver=spec['solver'],
            class_weight=spec['class_weight'],
            intercept_scaling=spec['intercept_scaling'],
            max_iter=spec['max_iter'], random_state=seed)),
    ])
    inner = RepeatedStratifiedKFold(
        n_splits=spec['inner_folds'], n_repeats=spec['inner_repeats'],
        random_state=seed)
    search = GridSearchCV(estimator, {'logit__C': spec['C_grid']}, cv=inner,
                          scoring=spec['selection_metric'], refit=True,
                          n_jobs=1, error_score='raise')
    search.fit(x, y)
    return search


def portable_model(search, columns):
    model = search.best_estimator_
    scale, logit = model['scale'], model['logit']
    if list(logit.classes_) != [0, 1]:
        raise ValueError('Unexpected positive-class convention')
    return dict(features=list(columns), scaler_mean=scale.mean_.tolist(),
                scaler_scale=scale.scale_.tolist(),
                coefficients=logit.coef_[0].tolist(),
                intercept=float(logit.intercept_[0]),
                selected_C=float(search.best_params_['logit__C']),
                inner_cv_neg_log_loss=float(search.best_score_),
                positive_class=1)
