"""Independent synthetic checks; no cohort inputs, fitting, or performance runs.

Run with `python -m unittest discover -s tests -p 'test_transfer*.py'`.
The DeLong reference uses delete-one jackknife pseudovalues evaluated by sklearn,
not a second implementation of the pairwise covariance kernel. The bootstrap
reference enumerates every stratified resample of a tiny synthetic population.
"""
import importlib.util
import itertools
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd
from scipy.stats import norm
from sklearn.metrics import average_precision_score, roc_auc_score

SCRIPTS = Path(__file__).resolve().parents[1] / 'scripts'
sys.path.insert(0, str(SCRIPTS))
from transfer_common import portable_predict
from transfer_statistics import bh_adjust, paired_bootstrap, paired_delong

spec = importlib.util.spec_from_file_location('prepare_transfer_independent', SCRIPTS / '06b_prepare_transfer.py')
prepare = importlib.util.module_from_spec(spec)
spec.loader.exec_module(prepare)


class IndependentTransferTests(unittest.TestCase):
    def test_delong_against_delete_one_patient_pseudovalues(self):
        # Unequal class sizes, tied scores and correlated but nonidentical methods.
        y = np.array([1, 0, 0, 1, 0, 1, 0, 0, 1])
        a = np.array([.8, .2, .4, .4, .6, .9, .1, .8, .7])
        b = np.array([.6, .3, .3, .7, .9, .4, .2, .7, .8])

        def difference(keep):
            return roc_auc_score(y[keep], a[keep]) - roc_auc_score(y[keep], b[keep])

        theta = difference(np.arange(len(y)))
        reference_variance = 0.
        for label in (0, 1):
            patients = np.flatnonzero(y == label)
            size = len(patients)
            pseudovalues = []
            for patient in patients:
                keep = np.arange(len(y)) != patient
                pseudovalues.append(size * theta - (size - 1) * difference(keep))
            reference_variance += np.var(pseudovalues, ddof=1) / size
        expected_p = 2 * norm.sf(abs(theta) / np.sqrt(reference_variance))
        result = paired_delong(y, a, b)
        self.assertAlmostEqual(result['delta'], theta, places=13)
        self.assertAlmostEqual(result['variance'], reference_variance, places=13)
        self.assertAlmostEqual(result['p'], expected_p, places=13)
        order = np.array([8, 0, 3, 7, 2, 5, 4, 1, 6])
        permuted = paired_delong(y[order], a[order], b[order])
        swapped = paired_delong(y, b, a)
        for key in ('delta', 'variance', 'p'):
            self.assertAlmostEqual(result[key], permuted[key], places=13)
        self.assertAlmostEqual(result['delta'], -swapped['delta'])
        self.assertAlmostEqual(result['variance'], swapped['variance'])
        self.assertAlmostEqual(result['p'], swapped['p'])

    def test_degenerate_delong_does_not_claim_significance_and_bh_keeps_family_size(self):
        y = np.array([0, 0, 0, 1, 1, 1])
        perfect = np.array([.1, .2, .3, .7, .8, .9])
        constant = np.full(len(y), .5)
        result = paired_delong(y, perfect, constant)
        self.assertAlmostEqual(result['delta'], .5)
        self.assertEqual(result['variance'], 0.)
        self.assertTrue(np.isnan(result['p']))
        self.assertIn('undefined', result['test_status'])
        self.assertEqual(paired_delong(y, constant, constant)['p'], 1.)
        # Three finite p-values still belong to a four-hypothesis family.
        adjusted = bh_adjust([.01, np.nan, .03, .2])
        np.testing.assert_allclose(adjusted[[0, 2, 3]], [.04, .06, .2 * 4 / 3])
        self.assertTrue(np.isnan(adjusted[1]))

    def test_bootstrap_against_exhaustive_stratified_resamples(self):
        y = np.array([0, 1, 0, 1])
        scores = np.array([[.2, .8], [.5, .5], [.5, .3], [.9, .1]])
        positive = list(itertools.product([1, 3], repeat=2))
        negative = list(itertools.product([0, 2], repeat=2))
        draws = list(itertools.product(positive, negative))
        queued = iter([np.array(sample) for pair in draws for sample in pair])

        class ExhaustiveSampler:
            def choice(self, population, size, replace):
                sample = next(queued)
                if not replace or size != 2 or not set(sample) <= set(population):
                    raise AssertionError('Resampling must preserve patient classes')
                return sample

        with patch('transfer_statistics.np.random.default_rng', return_value=ExhaustiveSampler()):
            actual_auc, actual_ap = paired_bootstrap(y, scores, len(draws), seed=321)
        expected_auc, expected_ap = [], []
        for positives, negatives in draws:
            patients = np.array(positives + negatives)
            expected_auc.append([roc_auc_score(y[patients], scores[patients, j]) for j in range(2)])
            expected_ap.append([average_precision_score(y[patients], scores[patients, j]) for j in range(2)])
        np.testing.assert_allclose(actual_auc, expected_auc, atol=1e-14)
        np.testing.assert_allclose(actual_ap, expected_ap, atol=1e-14)
        np.testing.assert_allclose(actual_auc[:, 0] - actual_auc[:, 1],
                                   np.array(expected_auc)[:, 0] - np.array(expected_auc)[:, 1])
        with self.assertRaises(StopIteration):
            next(queued)

    @staticmethod
    def biopsies():
        # Unequal library totals expose accidentally pooled rather than equally
        # weighted biopsy profiles. Excluded sample must not enter normalization.
        expression = pd.DataFrame({'a1': [9., 1.], 'a2': [10., 90.],
                                   'b1': [8., 2.], 'excluded': [1e9, 0.]}, index=['G1', 'G2'])
        metadata = pd.DataFrame({'patient_id': ['B', 'A', 'A'], 'y': [0, 1, 1],
                                 'primary': [True] * 3, 'endpoint': ['response'] * 3},
                                index=['b1', 'a2', 'a1'])
        return expression, metadata

    def test_patient_aggregation_normalizes_before_equal_biopsy_weighting(self):
        expression, metadata = self.biopsies()
        result, patients = prepare.aggregate_patients(expression, metadata, 'synthetic')
        expected = pd.DataFrame([[500000., 500000.], [800000., 200000.]],
                                index=pd.Index(['synthetic::A', 'synthetic::B'], name='patient_key'),
                                columns=['G1', 'G2'])
        pd.testing.assert_frame_equal(result, expected)
        self.assertEqual(patients.loc['synthetic::A', 'n_biopsies'], 2)
        self.assertEqual(set(patients.loc['synthetic::A', 'sample_ids'].split(';')), {'a1', 'a2'})
        reordered, _ = prepare.aggregate_patients(expression.iloc[:, ::-1], metadata.iloc[::-1], 'synthetic')
        pd.testing.assert_frame_equal(result, reordered)
        changed_labels = metadata.copy()
        changed_labels['y'] = 1 - changed_labels.y
        unchanged, _ = prepare.aggregate_patients(expression, changed_labels, 'synthetic')
        pd.testing.assert_frame_equal(result, unchanged)

    def test_patient_aggregation_rejects_conflicting_biopsies_and_missing_expression(self):
        expression, metadata = self.biopsies()
        for column, value in [('y', 0), ('primary', False), ('endpoint', 'different endpoint')]:
            bad = metadata.copy()
            bad.loc['a1', column] = value
            with self.subTest(column=column), self.assertRaisesRegex(ValueError, 'inconsistent patient-level'):
                prepare.aggregate_patients(expression, bad, 'synthetic')
        with self.assertRaisesRegex(ValueError, 'expression/metadata mismatch'):
            prepare.aggregate_patients(expression.drop(columns='a1'), metadata, 'synthetic')
        with self.assertRaisesRegex(ValueError, 'expression/metadata mismatch'):
            prepare.aggregate_patients(expression, pd.concat([metadata, metadata.iloc[[0]]]), 'synthetic')

    def test_symbol_mapping_does_not_invent_missing_genes_or_sum_aliases(self):
        expression = pd.DataFrame({'sample': [2., 6., 5., 99.]},
                                  index=['GENE1', 'old_name', 'GENE2', 'unmapped'])
        mapping = {'GENE1': 'GENE1', 'old_name': 'GENE1', 'GENE2': 'GENE2',
                   'ASSAY_MISSING': 'ASSAY_MISSING'}
        result, audit = prepare.canonicalize(expression, mapping)
        self.assertEqual(result['sample'].to_dict(), {'GENE1': 4., 'GENE2': 5.})
        self.assertEqual(audit['input_gene_rows'], 4)
        self.assertEqual(audit['mapped_rows'], 3)
        self.assertEqual(audit['unique_symbols'], 2)
        for invalid in (-1., np.inf):
            bad = expression.copy()
            bad.loc['GENE2', 'sample'] = invalid
            with self.subTest(invalid=invalid), self.assertRaisesRegex(ValueError, 'Invalid expression'):
                prepare.canonicalize(bad, mapping)

    def test_frozen_prediction_is_independent_of_batch_outcomes_and_column_order(self):
        model = {'features': ['A', 'B'], 'scaler_mean': [2., 5.],
                 'scaler_scale': [2., 4.], 'coefficients': [1., -2.], 'intercept': .5}
        one = pd.DataFrame({'A': [4.], 'B': [7.]}, index=['heldout'])
        # Standardized coordinates [1, 0.5] imply a fixed linear predictor 0.5.
        expected = 1 / (1 + np.exp(-.5))
        self.assertAlmostEqual(portable_predict(one, model)[0], expected, places=14)
        cohort = pd.concat([one, pd.DataFrame({'A': [1e8], 'B': [-1e7]}, index=['other'])])
        cohort['y'] = [0, 1]
        first = portable_predict(cohort[['y', 'B', 'A']], model)
        cohort['y'] = [1, 0]
        second = portable_predict(cohort, model)
        np.testing.assert_array_equal(first, second)
        self.assertAlmostEqual(first[0], expected, places=14)
        with self.assertRaises(KeyError):
            portable_predict(one.drop(columns='B'), model)


if __name__ == '__main__':
    unittest.main()
