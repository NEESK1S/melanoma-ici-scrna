"""Focused tests for leakage prevention, score portability, and paired inference."""
import sys
import unittest
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from transfer_common import load_plan, rank_features, portable_predict
from transfer_model import tune_model, portable_model
from transfer_statistics import auc, paired_delong, bh_adjust, paired_bootstrap


class TransferTests(unittest.TestCase):
    def test_ranks_are_sample_local_and_scale_invariant(self):
        plan = load_plan()
        genes = sorted(set(plan['memory_genes'] + plan['exhausted_genes'] + plan['ayers_genes']))
        genes += [f'OTHER_{i}' for i in range(1100)]
        x = pd.DataFrame(np.random.default_rng(2).uniform(size=(3, len(genes))), columns=genes)
        full = rank_features(x, genes, plan)
        pd.testing.assert_frame_equal(full.iloc[[0]], rank_features(x.iloc[[0]], genes, plan))
        pd.testing.assert_frame_equal(full, rank_features(x * 100, genes, plan))
        with self.assertRaises(ValueError):
            rank_features(x.drop(columns='TCF7'), genes, plan)

    def test_outer_label_not_used_and_portable_prediction(self):
        plan = load_plan(); plan['model']['inner_repeats'] = 1
        rng = np.random.default_rng(6)
        x = pd.DataFrame(rng.normal(size=(19, 3)), columns=['a','b','c'])
        y = pd.Series([0]*10 + [1]*9)
        # Both calls use exactly the 18 training labels; altering held-out label has no effect.
        fit1 = tune_model(x.iloc[1:], y.iloc[1:], plan, 718)
        altered = y.copy(); altered.iloc[0] = 1 - altered.iloc[0]
        fit2 = tune_model(x.iloc[1:], altered.iloc[1:], plan, 718)
        np.testing.assert_allclose(fit1.predict_proba(x.iloc[[0]]), fit2.predict_proba(x.iloc[[0]]))
        np.testing.assert_allclose(fit1.best_estimator_['scale'].mean_, x.iloc[1:].mean())
        spec = portable_model(fit1, x.columns)
        np.testing.assert_allclose(portable_predict(x, spec), fit1.predict_proba(x)[:,1], atol=1e-12)

    def test_auc_and_delong_ties(self):
        y = np.array([0,1,0,1,0,1,0,1])
        a = np.array([0,.5,.5,.8,.1,.8,.2,1])
        self.assertAlmostEqual(auc(y,a), roc_auc_score(y,a))
        identical = paired_delong(y,a,a)
        self.assertEqual(identical['p'],1.)
        result = paired_delong(y,a,1-a)
        self.assertAlmostEqual(result['delta'], roc_auc_score(y,a)-roc_auc_score(y,1-a))
        self.assertGreaterEqual(result['variance'],0.)
        np.testing.assert_allclose(bh_adjust([.01,.04,.03,.8]), [.04,.053333333333,.053333333333,.8])

    def test_bootstrap_pairing_and_reproducibility(self):
        y=np.array([0,0,0,1,1,1]); s=np.array([.1,.5,.3,.2,.7,.9])
        a,p=paired_bootstrap(y,np.c_[s,s],20,718)
        b,q=paired_bootstrap(y,np.c_[s,s],20,718)
        np.testing.assert_array_equal(a[:,0],a[:,1])
        np.testing.assert_array_equal(a,b);np.testing.assert_array_equal(p,q)


if __name__ == '__main__':
    unittest.main()
