"""Label-free rank-profile similarity screen; not proof of patient independence."""
import json
import numpy as np
import pandas as pd
from common import load_config
from transfer_common import load_plan


def main():
    cfg, plan = load_config(), load_plan()
    data = cfg['paths']['processed'] / 'transfer'
    names = [plan['discovery_cohort']] + plan['external_cohorts']
    matrices = {n: pd.read_csv(data / f'{n}_rank_profiles.tsv.gz', sep='\t', index_col=0) for n in names}
    normalized = {}
    for n, frame in matrices.items():
        a = frame.to_numpy(); a -= a.mean(axis=1, keepdims=True)
        normalized[n] = a / np.linalg.norm(a, axis=1, keepdims=True)
    rows = []
    for i, left in enumerate(names):
        for right in names[i + 1:]:
            similarity = normalized[left] @ normalized[right].T
            indices = np.unravel_index(np.argsort(similarity.ravel())[-5:][::-1], similarity.shape)
            for a, b in zip(*indices):
                rows.append(dict(cohort_a=left, patient_a=matrices[left].index[a],
                                 cohort_b=right, patient_b=matrices[right].index[b],
                                 spearman_rank_correlation=float(similarity[a, b]),
                                 near_identical_screen_flag=bool(similarity[a, b] > .995)))
    frame = pd.DataFrame(rows)
    frame.to_csv(cfg['paths']['tables'] / 'cross_cohort_similarity_screen.tsv', sep='\t', index=False)
    audit = dict(method='Cross-cohort Pearson correlation of fixed within-sample gene ranks (Spearman); top 5 pairs per cohort pair',
                 flag_threshold=.995, flagged_pairs=int(frame.near_identical_screen_flag.sum()),
                 outcome_labels_used=False, exclusions_made=0,
                 limitation='An expression screen cannot establish genetic identity or exclude repeat biopsies/patients; public cohort IDs are not globally unique.')
    (data / 'overlap_screen_audit.json').write_text(json.dumps(audit, indent=2) + '\n')
    print(frame.groupby(['cohort_a', 'cohort_b']).spearman_rank_correlation.max().to_string())
    print('Near-identical flags:', audit['flagged_pairs'])


if __name__ == '__main__':
    main()
