"""Reproducible figures and compact tables from the frozen external evaluation."""
import os
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
cache = ROOT / 'work/runtime_cache'
os.environ.setdefault('MPLCONFIGDIR', str(cache / 'matplotlib'))
os.environ.setdefault('XDG_CACHE_HOME', str(cache))
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from sklearn.metrics import roc_curve
from common import load_config
from transfer_common import load_plan

LABELS = {'state9_l1':'5-gene L1 signature', 'ayers_plus_states_l1':'Ayers proxy + state modules',
          'ayers17_signed_rank_proxy':'Ayers17 available-gene proxy', 'TCF7_rank':'TCF7 rank',
          'CD8A_rank':'CD8A rank', 'memory_minus_exhausted':'Memory minus exhaustion'}
COLORS = {'state9_l1':'#006B8F', 'ayers_plus_states_l1':'#A65E00',
          'ayers17_signed_rank_proxy':'#595959', 'TCF7_rank':'#64802B',
          'CD8A_rank':'#9271A6', 'memory_minus_exhausted':'#BE5E70'}


def markdown_table(frame):
    header = '| ' + ' | '.join(map(str, frame.columns)) + ' |'
    line = '| ' + ' | '.join(['---'] * len(frame.columns)) + ' |'
    rows = ['| ' + ' | '.join(str(v).replace('|', '/') for v in r) + ' |' for r in frame.itertuples(index=False, name=None)]
    return '\n'.join([header, line] + rows)


def main():
    cfg, plan = load_config(), load_plan()
    tables, figures = cfg['paths']['tables'], cfg['paths']['figures']
    metrics = pd.read_csv(tables / 'external_metrics_v1.tsv', sep='\t')
    tests = pd.read_csv(tables / 'external_primary_comparisons_v1.tsv', sep='\t')
    predictions = pd.read_csv(tables / 'external_predictions_v1.tsv', sep='\t', index_col=0)
    discovery = pd.read_csv(tables / 'discovery_metrics_v1.tsv', sep='\t')
    flow = pd.read_csv(tables / 'transfer_cohort_flow.tsv', sep='\t')
    primary = metrics.loc[metrics.analysis.eq('primary')]
    plt.rcParams.update({'font.family':'DejaVu Sans', 'font.size':10, 'axes.spines.top':False,
                         'axes.spines.right':False, 'savefig.dpi':180})
    fig, axes = plt.subplots(2, 2, figsize=(11, 9), constrained_layout=True)
    shown = ['state9_l1', 'ayers_plus_states_l1', 'ayers17_signed_rank_proxy', 'TCF7_rank']
    for ax, cohort in zip(axes.ravel(), plan['external_cohorts']):
        p = predictions.loc[predictions.cohort.eq(cohort) & predictions.primary.eq(True)]
        for m in shown:
            fpr,tpr,_=roc_curve(p.y.astype(int),p[m])
            row=primary.loc[primary.cohort.eq(cohort)&primary.method.eq(m)].iloc[0]
            ax.plot(fpr,tpr,label=f'{LABELS[m]}: {row.AUROC:.2f}',color=COLORS[m],lw=1.8)
        ax.plot([0,1],[0,1],ls='--',color='.75',lw=1)
        outcome='clinical benefit' if cohort=='gide' else ('deposited response' if cohort=='hugo' else 'objective response')
        ax.set(title=f'{cohort.title()} | {outcome}\nn={len(p)}, R={int(p.y.sum())}',
               xlabel='False positive rate',ylabel='True positive rate',xlim=(-.02,1.02),ylim=(-.02,1.02))
        ax.legend(loc='lower right',fontsize=7.5,frameon=False)
    fig.suptitle('External validation: fixed discovery-trained models',fontsize=15)
    fig.savefig(figures/'external_roc_v1.png');plt.close(fig)

    methods=list(LABELS)
    fig,axes=plt.subplots(1,4,figsize=(14,4.8),sharey=True,constrained_layout=True)
    for ax,cohort in zip(axes,plan['external_cohorts']):
        for i,m in enumerate(methods):
            r=primary.loc[primary.cohort.eq(cohort)&primary.method.eq(m)].iloc[0]
            # A percentile CI need not contain the original estimate; draw endpoints directly.
            ax.plot([r.AUROC_low,r.AUROC_high],[i,i],color=COLORS[m],lw=2)
            ax.scatter(r.AUROC,i,color=COLORS[m],s=32,zorder=3)
            ax.text(.03,i+.25,f'{r.AUROC:.2f} [{r.AUROC_low:.2f}, {r.AUROC_high:.2f}]',fontsize=7.7)
        ax.axvline(.5,color='.7',ls='--',lw=1)
        ax.set(xlim=(0,1),xlabel='AUROC (95% interval)',title=cohort.title(),yticks=range(len(methods)))
        ax.grid(axis='x',alpha=.15)
    axes[0].set_yticklabels([LABELS[m] for m in methods]);axes[0].invert_yaxis()
    axes[0].set_ylim(len(methods)-.35,-.65)
    fig.suptitle('Patient-stratified bootstrap; uncertainty conditional on the frozen model',fontsize=12)
    fig.savefig(figures/'external_auc_intervals_v1.png');plt.close(fig)

    stability=pd.read_csv(tables/'coefficient_stability_v1.tsv',sep='\t')
    s=stability.loc[stability.model.eq('state9_l1')].sort_values('selection_frequency')
    fig,ax=plt.subplots(figsize=(7,4.8),constrained_layout=True)
    ax.barh(s.feature.str.replace('gene::','',regex=False),s.selection_frequency,color='#006B8F')
    ax.set(xlim=(0,1.05),xlabel='Fraction of 19 outer training fits with nonzero coefficient',
           title='Selection stability of the nine candidate genes')
    fig.savefig(figures/'signature_stability_v1.png');plt.close(fig)

    summary=primary[['cohort','method','n','responders','AUROC','AUROC_low','AUROC_high','average_precision']].copy()
    summary['AUROC (95% CI)']=summary.apply(lambda r:f'{r.AUROC:.3f} ({r.AUROC_low:.3f}–{r.AUROC_high:.3f})',axis=1)
    summary['AP']=summary.average_precision.map(lambda x:f'{x:.3f}')
    summary['method']=summary.method.map(LABELS)
    summary=summary[['cohort','method','n','responders','AUROC (95% CI)','AP']]
    model=json.loads((ROOT/'models/immune_state_v1.json').read_text())
    # Post-evaluation input/score diagnostic only; no refitting or altered scores.
    domain_rows=[]
    from scipy.special import expit
    for cohort in ['sade_feldman']+plan['external_cohorts']:
        folder=cfg['paths']['processed']/'transfer'
        x=pd.read_csv(folder/f'{cohort}_features.tsv',sep='\t',index_col=0)
        meta=pd.read_csv(folder/f'{cohort}_patients.tsv',sep='\t',index_col=0)
        x=x.loc[meta.index[meta.primary]]
        for name,spec in model['models'].items():
            z=(x[spec['features']].to_numpy()-np.asarray(spec['scaler_mean']))/np.asarray(spec['scaler_scale'])
            eta=z@np.asarray(spec['coefficients'])+spec['intercept'];score=expit(eta)
            domain_rows.append(dict(cohort=cohort,model=name,n=len(x),score_min=float(score.min()),
                score_max=float(score.max()),linear_score_median=float(np.median(eta)),
                max_absolute_standardized_feature=float(np.max(np.abs(z))),
                interpretation='Post-evaluation descriptive diagnostic; no refit or probability-calibration claim'))
    pd.DataFrame(domain_rows).to_csv(tables/'domain_shift_diagnostic_v1.tsv',sep='\t',index=False)
    coefrows=[]
    for m,spec in model['models'].items():
        for name,coefficient in zip(spec['features'],spec['coefficients']):
            coefrows.append(dict(model=m,feature=name,coefficient=coefficient,selected=abs(coefficient)>1e-10))
    coefs=pd.DataFrame(coefrows);coefs.to_csv(tables/'final_coefficients_v1.tsv',sep='\t',index=False)
    text='''# External validation v1 — reproducible results

**Scope.** All four bulk cohorts are external evaluation sets. Only the 19
Sade-Feldman pretreatment patients trained the two models. The analysis plan and
model hashes were saved before external AUROC computation. This is an exploratory
course analysis, not prospective clinical validation or proof of new biomarkers.

## Included patients

'''+markdown_table(flow)+'''

Hugo: 28 profiles → exclude one on-treatment profile → 27 pretreatment biopsies
→ average Pt27A/B → 26 patients. Riaz: 51 pretreatment profiles → exclude 2 unknown
outcomes → 49 patients. Gide: 91 runs → 73 pretreatment → one missing linked
clinical record → 72 patients. Liu: 121 expression profiles → 104 Pre-PD1 → exclude
2 Mixed Response records → 102 primary patients; 118 in the prespecified broader
timing analysis. Exclusion reasons and original labels are saved in the eligibility tables.

## Discovery evaluation

'''+markdown_table(discovery.round(4))+'''

The fitted models use nested leave-one-patient-out predictions here. Fixed gene
scores are not fitted classifiers. These measurements differ from the earlier
0.92 AUROC for a directly observed single-cell proportion: the new inputs are
gene-expression ranks intended for transfer to bulk tissue. No patient-overlapping
CV bootstrap interval is presented as full training uncertainty.

## External results

'''+markdown_table(summary)+'''

AP is average precision; its no-skill reference depends on responder prevalence.
Intervals use 2,000 stratified patient bootstrap draws, paired across methods.
They condition on the fitted model and observed class counts and do not quantify
all uncertainty from training on only 19 patients.

## Prespecified primary comparison

'''+markdown_table(tests.round(5))+'''

Two-sided paired DeLong tests compare the nine-gene model with the Ayers17
available-gene signed-rank proxy. BH correction covers the four primary cohort comparisons.
The direction of the difference must be read alongside the p/q value; a small
p value alone does not establish improvement. The comparator is an equal-weight
signed-rank adaptation excluding CCL5, **not** the full 18-gene profile or original
weighted clinical assay. CCL5 is absent from the original Liu supplementary matrix
and its mirror; this amendment was recorded before model fitting or external scoring.

## What was fixed and what remains limited

- Nine inherited annotation markers were candidates; this analysis does not discover novel genes.
- Discovery inputs use per-patient mean linear TPM. Bulk inputs use mapped linear
  TPM or FPKM, normalized per biopsy before any within-patient averaging. One shared
  gene universe defines the ranks, computed independently for each profile. Scaling and C selection
  occur inside training folds; neither model is refitted on external patients.
- Only response labels from discovery were used for fitting. External labels were
  inspected for eligibility/endpoint mapping, then used for evaluation.
- Gide's primary outcome includes durable stable disease. Its objective-response
  and treatment-stratum analyses are separate prespecified sensitivities. Liu's
  broader biopsy-timing analysis is also reported separately. See the full metrics TSV.
- Sorted CD45+ cells and whole-tumor bulk tissue differ biologically; ranks cannot
  eliminate that difference. Small discovery size and mixed treatments limit inference.
- Cohort-specific IDs and a label-free expression similarity screen cannot prove
  all patients are independent across publications; no genotype-based deduplication was possible.
- The public Gide Kallisto quantifications support this validation. They do not
  complete the separately proposed FASTQ → Salmon NGS exercise.
- No score threshold was optimized on external cohorts. Logistic outputs are
  ranking scores, not calibrated clinical probabilities.

**Post-evaluation distribution diagnostic.** Some external features are about
30 discovery-training standard deviations from the training mean. Liu's primary
model scores are extremely small (maximum approximately 2.51e-12), despite AUROC
0.608. This is evidence against treating these scores as calibrated response
probabilities. Very small scores can still preserve patient ordering. A global
score shift alone does not explain an AUROC decrease; determining the biological
and technical causes requires further study. Diagnostic values are retained in
`domain_shift_diagnostic_v1.tsv`; no model was refitted for this inspection.

## Figures and reproducibility

![External ROC curves](../results/figures/external_roc_v1.png)

![External AUROC intervals](../results/figures/external_auc_intervals_v1.png)

![Candidate stability](../results/figures/signature_stability_v1.png)

Run instructions are in `REPRODUCE_TRANSFER.md`; the full prescoring specification
and references are in `ANALYSIS_PLAN_V1.md`. Predictions, exclusions, frozen model,
selection frequencies and audit hashes are retained. Positive, null and negative
results are all reported. Team review is still required before submission.
'''
    (ROOT/'docs/EXTERNAL_RESULTS_V1.md').write_text(text)
    print('Wrote results report and three figures.')


if __name__=='__main__':main()
