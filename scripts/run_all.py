"""Run every step (0-8) in order (no Snakemake needed).

    python scripts/run_all.py             # everything
    python scripts/run_all.py --from 1    # skip the download
"""
import argparse
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
STEPS = ["00_download.py", "01_sc_qc_integrate.py", "02_sc_annotate.py", "03_association.py", "03b_prespecified_auroc.py", "04_signature.py", "04b_sensitivity_C.py", "04c_calibration.py", "checkin_summary.py",
         "06_bulk_harmonize.py", "07_score_evaluate.py", "07b_exploratory_gene_diagnostics.py", "07c_threshold_and_age.py", "08_riaz_prereg.py", "09_loco_bulk.py", "10_presentation_figures.py"]

ap = argparse.ArgumentParser()
ap.add_argument("--from", dest="start", type=int, default=0, help="first step number to run (index into the step list; 0 = download)")
ap.add_argument("--single-cell-only", action="store_true",
                help="stop after the discovery steps (used by the synthetic fixture test, which has no bulk data)")
args = ap.parse_args()
if args.single_cell_only:
    STEPS = STEPS[:STEPS.index("checkin_summary.py") + 1]

for script in STEPS[args.start:]:
    print(f"\n=== {script} ===", flush=True)
    rc = subprocess.call([sys.executable, str(HERE / script)])
    if rc != 0:
        sys.exit(f"{script} failed with exit code {rc}")
print("\nAll steps finished. See docs/CHECKIN.md and results/.")
