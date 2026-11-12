"""Nested patient CV and final discovery-only fits, frozen before external scoring."""
import json
import platform
from datetime import datetime, timezone
import numpy as np
import pandas as pd
import scipy
import sklearn
from sklearn.metrics import roc_auc_score, average_precision_score
from sklearn.model_selection import LeaveOneOut
from common import ROOT, load_config, get_logger
from transfer_common import load_plan, file_hash, feature_columns, portable_predict
from transfer_model import tune_model, portable_model

log = get_logger('signature')


def main():
    cfg, plan = load_config(), load_plan()
    folder = cfg['paths']['processed'] / 'transfer'
    output = ROOT / 'models'; output.mkdir(exist_ok=True)
    model_path = output / 'immune_state_v1.json'
    if (cfg['paths']['tables'] / 'external_metrics_v1.tsv').exists():
        raise RuntimeError('External results already exist. Do not silently retrain this analysis version.')
    if model_path.exists():
        raise RuntimeError('Frozen model already exists; inspect it rather than overwrite.')
    x = pd.read_csv(folder / 'sade_feldman_features.tsv', sep='\t', index_col=0)
    meta = pd.read_csv(folder / 'sade_feldman_patients.tsv', sep='\t', index_col=0).loc[x.index]
    y = meta.y.astype(int)
    if len(y) != 19 or meta.patient_id.duplicated().any():
        raise ValueError('Expected 19 distinct discovery patients')
    predictions = meta[['patient_id', 'response', 'therapy', 'y']].copy()
    folds, coefficients, models = [], [], {}
    for name in [plan['primary_model'], plan['secondary_model']]:
        columns = feature_columns(name, plan)
        z = x[columns]
        oof = np.zeros(len(y))
        for k, (train, test) in enumerate(LeaveOneOut().split(z, y)):
            fit = tune_model(z.iloc[train], y.iloc[train], plan, plan['seed'] + k)
            portable = portable_model(fit, columns)
            oof[test] = fit.predict_proba(z.iloc[test])[:, 1]
            np.testing.assert_allclose(oof[test], portable_predict(z.iloc[test], portable), atol=1e-12)
            # The outer patient's expression must not enter the fitted scaler.
            np.testing.assert_allclose(fit.best_estimator_['scale'].mean_, z.iloc[train].mean(), atol=1e-12)
            folds.append(dict(model=name, held_out_patient=y.index[test[0]],
                              selected_C=portable['selected_C'],
                              inner_neg_log_loss=portable['inner_cv_neg_log_loss']))
            for gene, coef in zip(columns, portable['coefficients']):
                coefficients.append(dict(model=name, held_out_patient=y.index[test[0]], feature=gene, coefficient=coef))
        predictions[name] = oof
        final = tune_model(z, y, plan, plan['seed'])
        models[name] = portable_model(final, columns)
        np.testing.assert_allclose(final.predict_proba(z)[:, 1], portable_predict(x, models[name]), atol=1e-12)
        log.info('%s nested OOF AUROC=%.3f; AP=%.3f; final C=%g; nonzero=%d',
                 name, roc_auc_score(y, oof), average_precision_score(y, oof),
                 models[name]['selected_C'], np.count_nonzero(models[name]['coefficients']))
    for name in plan['baselines']:
        predictions[name] = x[name]
    metrics = [dict(method=m, n=len(y), responders=int(y.sum()),
                    AUROC=roc_auc_score(y, predictions[m]),
                    average_precision=average_precision_score(y, predictions[m]),
                    evaluation='nested patient LOOCV' if m in models else 'fixed score, discovery patients')
               for m in list(models) + plan['baselines']]
    tables = cfg['paths']['tables']
    predictions.to_csv(tables / 'discovery_oof_v1.tsv', sep='\t')
    pd.DataFrame(folds).to_csv(tables / 'nested_cv_folds_v1.tsv', sep='\t', index=False)
    coef = pd.DataFrame(coefficients)
    coef.to_csv(tables / 'nested_cv_coefficients_v1.tsv', sep='\t', index=False)
    stability = coef.assign(selected=coef.coefficient.abs().gt(1e-10)).groupby(['model', 'feature']).agg(
        selection_frequency=('selected', 'mean'), median_coefficient=('coefficient', 'median'),
        min_coefficient=('coefficient', 'min'), max_coefficient=('coefficient', 'max'))
    stability.to_csv(tables / 'coefficient_stability_v1.tsv', sep='\t')
    pd.DataFrame(metrics).to_csv(tables / 'discovery_metrics_v1.tsv', sep='\t', index=False)
    manifest = dict(analysis_id=plan['analysis_id'], frozen_utc=datetime.now(timezone.utc).isoformat(),
        external_performance_inspected=False, training_patient_ids=list(y.index),
        plan_sha256=file_hash(ROOT / 'config/analysis_v1.json'),
        source_manifest_sha256=file_hash(ROOT / 'config/source_manifest_v1.json'),
        universe_sha256=file_hash(folder / 'gene_universe.txt'),
        discovery_features_sha256=file_hash(folder / 'sade_feldman_features.tsv'),
        discovery_metadata_sha256=file_hash(folder / 'sade_feldman_patients.tsv'),
        preprocessing_audit_sha256=file_hash(folder / 'preparation_audit.json'),
        implementation_sha256={name:file_hash(ROOT / 'scripts' / name) for name in
            ['04_signature.py','06b_prepare_transfer.py','transfer_common.py','transfer_model.py']},
        external_features_sha256={name:file_hash(folder / f'{name}_features.tsv') for name in plan['external_cohorts']},
        external_metadata_sha256={name:file_hash(folder / f'{name}_patients.tsv') for name in plan['external_cohorts']},
        software=dict(python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__,
                      scipy=scipy.__version__, sklearn=sklearn.__version__),
        interpretation='Uncalibrated ranking scores; all fitting used discovery patients only', models=models)
    model_path.write_text(json.dumps(manifest, indent=2) + '\n')
    lock = dict(model_file=str(model_path.relative_to(ROOT)), model_sha256=file_hash(model_path),
                frozen_utc=manifest['frozen_utc'], external_scoring_completed=False)
    (output / 'immune_state_v1_lock.json').write_text(json.dumps(lock, indent=2) + '\n')
    print(pd.DataFrame(metrics).to_string(index=False))
    print('Frozen model SHA256:', lock['model_sha256'])


if __name__ == '__main__':
    main()
