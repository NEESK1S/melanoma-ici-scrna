"""Synthetic tests, run with python test_train_only_check.py --repo /path/to/melanoma-ici-scrna.

Only the original Step 12 source code is copied. No project data are opened.
The full workflow test uses all eight real selectors but reduces the grid for speed.
"""
import argparse
from contextlib import redirect_stderr
import importlib.util
import io
import json
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import pandas as pd
from scipy.special import expit
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
SPEC = importlib.util.spec_from_file_location("train_check", HERE / "../scripts/12_bulk_discovery_feature_selection.py")
step = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(step)
SOURCE = HERE.parent / "scripts" / step.SOURCE


class SyntheticTest(unittest.TestCase):
    def setUp(self):
        if not SOURCE.is_file():
            self.skipTest("Run this test file with --repo pointing to Step 12 v2.")
        temp = tempfile.TemporaryDirectory(dir=HERE)
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.repo = self.root / "synthetic"
        (self.repo / "scripts").mkdir(parents=True)
        shutil.copyfile(SOURCE, self.repo / "scripts" / step.SOURCE)
        self.s = step.original(self.repo)
        self.s.N_HVG = 24
        self.s.KS = [5, 10]
        self.bulk = self.repo / "data" / "processed" / "bulk"
        self.bulk.mkdir(parents=True)
        self.out = self.root / "run"
        self.rng = np.random.default_rng(718)
        self.genes = ["g%02d" % i for i in range(35)]
        labels = []
        for c in [self.s.DISC, *self.s.VAL]:
            n = 40 if c == "liu" else 12
            names = [f"Pt{i}" for i in range(n)]
            X = pd.DataFrame(self.rng.normal(size=(35, n)), index=self.genes, columns=names)
            X.iloc[:3, 1::2] += 1.8
            X.loc[c + "_only"] = 12.0
            if c == "hugo":
                X = X.iloc[::-1]
            X.to_csv(self.bulk / f"{c}_expr.tsv.gz", sep="\t")
            for i, name in enumerate(names):
                sample = name + "A" if c == "hugo" and i == 1 else name
                labels.append(dict(cohort=c, sample=sample, patient=name, response="R" if i % 2 else "NR"))
        pd.DataFrame(labels[::-1]).to_csv(self.bulk / "bulk_labels.tsv", sep="\t", index=False)

    def test_train_transform(self):
        X = pd.DataFrame({"A": [1., 2., 3., 4., 2.5], "B": [2., 2., 2., 2., 1e6]})
        tr, te = X.iloc[:4], X.iloc[4:]
        stats = step.fit_stats(tr, 1)
        self.assertEqual(list(stats.index), ["A"])
        self.assertEqual(step.fit_stats(X, 1).index[0], "B")
        np.testing.assert_allclose(step.transform(tr, stats).std(0), [1])
        self.assertEqual(step.transform(te, stats)[0, 0], 0.)
        self.assertEqual(step.fit_stats(tr, 2).at["B", "scale"], 1.)

    def test_fold_and_label_alignment(self):
        X, y = step.load_cohort(self.bulk, "liu", self.genes)
        h, labels = step.load_cohort(self.bulk, "hugo", self.genes)
        self.assertEqual(h.index[1], "Pt1A")
        self.assertEqual(labels[1], 1)
        self.assertEqual(list(h.columns), self.genes)
        self.s.METHODS = {"spearman": self.s.score_spearman}
        tr, te = np.arange(30), np.arange(30, 40)
        a = step.fit_fold(self.s, 0, X, y, tr, te)[1]
        X.iloc[te] *= 1e6
        y[te] = 1 - y[te]
        b = step.fit_fold(self.s, 0, X, y, tr, te)[1]
        self.assertEqual(a, b)

    def run_cli(self, *flags):
        with patch.object(sys, "argv", ["check", "--repo", str(self.repo), "--out", str(self.out), *flags]), \
             patch.object(step, "original", return_value=self.s), \
             patch.multiple(step, LARGER=(15, 20), REPEATS=1, BOOT=30):
            step.main()

    def test_two_stage_workflow(self):
        self.assertEqual(len(self.s.METHODS), 8)
        # External values cannot even be converted to floats, but training still works.
        path = self.bulk / "hugo_expr.tsv.gz"
        original = path.read_bytes()
        ext = pd.read_csv(path, sep="\t", index_col=0)
        pd.DataFrame("UNAVAILABLE", index=ext.index, columns=ext.columns).to_csv(path, sep="\t")
        self.run_cli()
        self.assertFalse((self.out / "external").exists())
        path.write_bytes(original)
        fitpath = self.out / "locked_model.json"
        locked = fitpath.read_bytes()
        model = json.loads(locked)
        self.assertEqual(model["n_genes_common"], 35)
        self.assertEqual(model["n_genes_analysed"], 24)
        self.assertEqual(model["n"], 40)
        summary = pd.read_csv(self.out / "cv_summary.tsv", sep="\t")
        self.assertEqual(len(summary), 16)
        self.assertEqual(summary.chosen.sum(), 1)
        self.assertEqual(summary[summary.within_one_se].n_genes.min(), model["n_genes"])
        self.assertEqual(len(pd.read_csv(self.out / "cv_folds.tsv", sep="\t")), 80)
        self.assertEqual(len(pd.read_csv(self.out / "cv_larger_gene_lists.tsv", sep="\t")), 2)
        self.assertEqual(model["always_NR"]["balanced_accuracy"], .5)
        with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            self.run_cli()
        fitpath.write_bytes(locked + b" ")
        with self.assertRaisesRegex(ValueError, "checksum"):
            self.run_cli("--evaluate-external")
        fitpath.write_bytes(locked)
        # Validation must not depend on Liu data or call the classifier again.
        (self.bulk / "liu_expr.tsv.gz").rename(self.bulk / "hidden_liu.tsv.gz")
        with patch.object(self.s, "classifier", side_effect=AssertionError("unexpected refit")):
            self.run_cli("--evaluate-external")
        self.assertEqual(fitpath.read_bytes(), locked)
        dest = self.out / "external"
        with self.assertRaises(FileExistsError):
            self.run_cli("--evaluate-external")
        val = pd.read_csv(dest / "validation.tsv", sep="\t")
        self.assertEqual(val.n.tolist(), [12, 12, 12, 36])
        self.assertTrue(val.balanced_accuracy_lo.le(val.balanced_accuracy_hi).all())
        self.assertTrue(val.always_NR_sensitivity.eq(0).all())
        pred = pd.read_csv(dest / "validation_predictions.tsv", sep="\t")
        self.assertEqual(len(pred), 36)
        # Independently reconstruct a score with the stored Liu parameters.
        linear = model["intercept"]
        for f in model["features"]:
            linear += (ext.at[f["gene"], "Pt1"] - f["mean"]) / f["scale"] * f["coefficient"]
        self.assertAlmostEqual(expit(linear), pred.iloc[1].prob_responder)
        single = ext[["Pt1"]].T
        self.assertAlmostEqual(step.score(single, model)[0], pred.iloc[1].prob_responder)


if __name__ == "__main__":
    args = argparse.ArgumentParser()
    args.add_argument("--repo", type=Path, required=True)
    SOURCE = args.parse_args().repo / "scripts" / step.SOURCE
    if not SOURCE.is_file():
        args.error(f"Cannot locate {SOURCE}")
    with threadpool_limits(limits=1):
        unittest.main(argv=[sys.argv[0]], verbosity=2)
