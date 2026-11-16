"""End-to-end smoke test on synthetic data (about 1 minute).

Builds the fixture in both GEO layouts, runs steps 1-3, and checks that the
pipeline recovers the signal planted in the fixture (responders richer in
memory-like CD8 T cells). Run before pushing changes:

    python tests/run_fixture_test.py
"""
import os
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
env = dict(os.environ, MELANOMA_CONFIG=str(ROOT / "tests/fixture/config.yaml"))

for variant in ([], ["--no-sample-line"]):
    print(f"\n### fixture {'without' if variant else 'with'} per-cell biopsy line", flush=True)
    subprocess.check_call([sys.executable, str(ROOT / "tests/make_fixture.py"), *variant])
    subprocess.check_call([sys.executable, str(ROOT / "scripts/run_all.py"), "--from", "1", "--single-cell-only"], env=env)
    res = pd.read_csv(ROOT / "tests/fixture/tables/state_association_pre.tsv", sep="\t").set_index("cell_state")
    q = res.loc["memory_like_share_of_CD8", "q_BH"]
    assert res.loc["memory_like_share_of_CD8", "median_R"] > res.loc["memory_like_share_of_CD8", "median_NR"]
    assert q < 0.05, f"planted signal not recovered (q = {q})"
    print(f"PASS: planted memory-like CD8 signal recovered (q = {q:.3g})")
    m = pd.read_csv(ROOT / "tests/fixture/tables/loocv_metrics.tsv", sep="\t").set_index("method")
    auc = m.loc["Signature (rank score)", "AUROC"]
    assert auc > 0.7, f"signature failed to predict planted signal (held-out AUROC {auc:.2f})"
    sig = pd.read_csv(ROOT / "tests/fixture/tables/signature_frozen.tsv", sep="\t")
    assert 5 <= len(sig) <= 20, f"signature size {len(sig)} outside 5-20"
    print(f"PASS: step 4 held-out AUROC {auc:.2f}; frozen signature has {len(sig)} genes")
print("\nAll fixture tests passed.")
