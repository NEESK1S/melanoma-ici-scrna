"""Score all four cohorts with frozen models; no fitting or parameter selection."""
import json
from datetime import datetime, timezone
import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score
from common import ROOT, load_config, get_logger
from transfer_common import load_plan, file_hash, portable_predict
from transfer_statistics import auc, paired_delong, paired_bootstrap, bh_adjust

log = get_logger('external_evaluation')


def main():
    cfg, plan = load_config(), load_plan()
    folder = cfg['paths']['processed'] / 'transfer'
    model_file = ROOT / 'models/immune_state_v1.json'
    model = json.loads(model_file.read_text())
    lock = json.loads((ROOT / 'models/immune_state_v1_lock.json').read_text())
    if file_hash(model_file) != lock['model_sha256']:
        raise ValueError('Frozen model hash mismatch')
    if file_hash(ROOT / 'config/analysis_v1.json') != model['plan_sha256']:
        raise ValueError('Analysis plan mismatch')
    if file_hash(folder / 'gene_universe.txt') != model['universe_sha256']:
        raise ValueError('Gene universe mismatch')
    methods = list(model['models']) + plan['baselines']
    base_index = methods.index('ayers17_signed_rank_proxy')
    rows, comparisons, inputs, predictions = [], [], {}, []
    views = []
    # Predictions are computed without passing outcome labels to any predictor.
    for cohort in plan['external_cohorts']:
        if file_hash(folder / f'{cohort}_features.tsv') != model['external_features_sha256'][cohort]:
            raise ValueError(f'{cohort}: features changed after model freezing')
        if file_hash(folder / f'{cohort}_patients.tsv') != model['external_metadata_sha256'][cohort]:
            raise ValueError(f'{cohort}: labels/eligibility changed after model freezing')
        x = pd.read_csv(folder / f'{cohort}_features.tsv', sep='\t', index_col=0)
        meta = pd.read_csv(folder / f'{cohort}_patients.tsv', sep='\t', index_col=0).loc[x.index]
        scores = pd.DataFrame(index=x.index)
        for name, fitted in model['models'].items():
            scores[name] = portable_predict(x, fitted)
        for name in plan['baselines']:
            scores[name] = x[name]
        if not np.isfinite(scores.to_numpy()).all():
            raise ValueError('Invalid prediction')
        pred = meta.copy(); pred['cohort'] = cohort
        pred = pred.join(scores)
        predictions.append(pred)
        inputs[cohort] = dict(features_sha256=file_hash(folder / f'{cohort}_features.tsv'),
                              metadata_sha256=file_hash(folder / f'{cohort}_patients.tsv'))
        primary = meta.primary.astype(bool)
        views.append((cohort, 'primary', meta.loc[primary, 'y'], scores.loc[primary]))
        if cohort == 'gide':
            views.append((cohort, 'objective_response_sensitivity', meta.y_objective, scores))
            for treatment in ['PD1', 'ipiPD1']:
                keep = meta.patient_id.str.startswith(treatment + '_')
                views.append((cohort, treatment + '_benefit_sensitivity', meta.loc[keep, 'y'], scores.loc[keep]))
        if cohort == 'liu':
            views.append((cohort, 'broader_timing_sensitivity', meta.y, scores))
    pd.concat(predictions).to_csv(cfg['paths']['tables'] / 'external_predictions_v1.tsv', sep='\t')
    for k, (cohort, view, truth, scores) in enumerate(views):
        if truth.isna().any() or not truth.index.equals(scores.index):
            raise ValueError('Invalid outcome alignment')
        y = truth.to_numpy(dtype=int)
        boot_auc, boot_ap = paired_bootstrap(y, scores[methods].to_numpy(),
            plan['evaluation']['bootstrap_replicates'], plan['seed'] + k)
        for j, method in enumerate(methods):
            a = auc(y, scores[method]); ap = average_precision_score(y, scores[method])
            aci = np.quantile(boot_auc[:, j], [.025, .975])
            pci = np.quantile(boot_ap[:, j], [.025, .975])
            dci = np.quantile(boot_auc[:, j] - boot_auc[:, base_index], [.025, .975])
            rows.append(dict(cohort=cohort, analysis=view, method=method, n=len(y),
                responders=int(y.sum()), nonresponders=int((1-y).sum()), prevalence=float(y.mean()),
                AUROC=a, AUROC_low=aci[0], AUROC_high=aci[1],
                average_precision=float(ap), AP_low=pci[0], AP_high=pci[1],
                delta_AUROC_vs_ayers_proxy=a-auc(y, scores[methods[base_index]]),
                delta_low=dci[0], delta_high=dci[1]))
        if view == 'primary':
            comparison = paired_delong(y, scores[plan['primary_model']], scores['ayers17_signed_rank_proxy'])
            comparisons.append(dict(cohort=cohort, n=len(y), comparison='state9_l1 - ayers17_signed_rank_proxy', **comparison))
        log.info('%s / %s: n=%d (%d R); state9 AUROC=%.3f, Ayers proxy=%.3f',
                 cohort, view, len(y), y.sum(), auc(y, scores[plan['primary_model']]),
                 auc(y, scores['ayers17_signed_rank_proxy']))
    metrics = pd.DataFrame(rows)
    primary_tests = pd.DataFrame(comparisons)
    primary_tests['BH_q'] = bh_adjust(primary_tests.p)
    metrics.to_csv(cfg['paths']['tables'] / 'external_metrics_v1.tsv', sep='\t', index=False)
    primary_tests.to_csv(cfg['paths']['tables'] / 'external_primary_comparisons_v1.tsv', sep='\t', index=False)
    audit = dict(completed_utc=datetime.now(timezone.utc).isoformat(),
        frozen_model_sha256=lock['model_sha256'], inputs=inputs,
        fitting_on_external_cohorts=False, external_threshold_tuning=False,
        bootstrap_replicates=plan['evaluation']['bootstrap_replicates'],
        uncertainty='Stratified patient percentile bootstrap, conditional on frozen model and class counts; not training uncertainty',
        all_predefined_views=[f'{c}/{v}' for c,v,_,_ in views])
    (cfg['paths']['tables'] / 'external_evaluation_audit_v1.json').write_text(json.dumps(audit, indent=2) + '\n')
    lock['external_scoring_completed'] = True
    lock['external_evaluation_completed_utc'] = audit['completed_utc']
    (ROOT / 'models/immune_state_v1_lock.json').write_text(json.dumps(lock, indent=2) + '\n')
    print(primary_tests.to_string(index=False))


if __name__ == '__main__':
    main()
