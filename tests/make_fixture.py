"""Write a small synthetic dataset in the GSE120575 file layout, to test the code
end to end in seconds. It is NOT data and its results mean nothing biologically.

    python tests/make_fixture.py [--no-sample-line]
    MELANOMA_CONFIG=tests/fixture/config.yaml python scripts/run_all.py --from 1
"""
import argparse
import gzip
from pathlib import Path

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "tests" / "fixture"

ap = argparse.ArgumentParser()
ap.add_argument("--no-sample-line", action="store_true", help="omit the per-cell biopsy header line")
args = ap.parse_args()

rng = np.random.default_rng(0)
cfg = yaml.safe_load(open(ROOT / "config" / "config.yaml"))
types = {"CD8_mem": ["CD8A", "CD8B", "CD3E", "TCF7", "IL7R", "SELL", "CCR7"],
         "CD8_exh": ["CD8A", "CD8B", "CD3E", "HAVCR2", "ENTPD1", "LAG3", "PDCD1", "TOX"],
         "CD4": ["CD4", "IL7R", "CD3E"], "Treg": ["FOXP3", "IL2RA", "CTLA4", "CD4"],
         "NK": ["NCAM1", "KLRD1", "NKG7", "GNLY"], "B": ["MS4A1", "CD79A", "CD19"],
         "Plasma": ["MZB1", "JCHAIN", "IGHG1"], "Myeloid": ["CD14", "CD68", "LYZ", "C1QA", "CSF1R"],
         "DC": ["CLEC9A", "FCER1A", "CD1C", "LILRA4"]}
markers = sorted({g for v in types.values() for g in v} |
                 {g for v in cfg["markers"].values() for g in v} | {g for v in cfg["cd8_states"].values() for g in v})
genes = markers + [f"GENE{i}" for i in range(600)]
gidx = {g: i for i, g in enumerate(genes)}

# background genes span a realistic range of expression, so marker ranks are not saturated
is_bg = np.arange(len(genes)) >= len(markers) + 300          # last 300 genes are steady background
base_level = np.where(is_bg, rng.uniform(0, 6, len(genes)), 0.0).astype(np.float32)

samples = [("Pre_P%d" % i, "Responder" if i <= 9 else "Non-responder") for i in range(1, 20)]
samples += [("Post_P%d" % i, "Responder" if i <= 3 else "Non-responder") for i in range(1, 7)]
base_mix = np.array([.15, .15, .2, .05, .1, .1, .05, .15, .05])
cells, cell_sample, cols = [], [], []
for s, resp in samples:
    mix = base_mix.copy()
    if resp == "Responder":
        mix[0] += .15; mix[1] -= .1  # responders richer in memory-like CD8
    mix /= mix.sum()
    for j, t in enumerate(rng.choice(list(types), size=80, p=mix)):
        # background genes: a steady gene-specific level (spanning 0-6) with small cell-to-cell noise,
        # plus sparse random expression for the first genes; markers are added on top below
        x = np.where(is_bg, base_level + rng.normal(0, 0.3, len(genes)), 0).astype(np.float32)
        noise = (~is_bg) & (rng.random(len(genes)) < 0.08)
        x[noise] = rng.gamma(2, 1.2, noise.sum())
        for g in types[t]:
            x[gidx[g]] = rng.normal(7, 1.2)
        x += rng.normal(0, 0.3) * (rng.random() < 0.5)  # small per-cell shift
        x = np.clip(x, 0, None)
        name = f"{s}_cell{j}"
        cells.append(name); cell_sample.append(s); cols.append(x)
M = np.vstack(cols).T  # genes x cells

raw = OUT / "raw" / "sade_feldman"
raw.mkdir(parents=True, exist_ok=True)
with gzip.open(raw / "GSE120575_Sade_Feldman_melanoma_single_cells_TPM_GEO.txt.gz", "wt") as fh:
    fh.write("\t" + "\t".join(cells) + "\t\n")
    if not args.no_sample_line:
        fh.write("\t" + "\t".join(cell_sample) + "\t\n")
    for g, row in zip(genes, M):
        fh.write(g + "\t" + "\t".join(f"{v:.3f}" for v in row) + "\t\n")
resp = dict(samples)
with gzip.open(raw / "GSE120575_patient_ID_single_cells.txt.gz", "wt", encoding="latin-1") as fh:
    for k in range(19):
        fh.write(f"Metadata line {k}\tfree text\n")
    fh.write("Sample name\ttitle\tsource name\torganism\tcharacteristics: patinet ID (Pre=baseline; Post= on treatment)\t"
             "characteristics: response\tcharacteristics: therapy\n")
    for i, (c, s) in enumerate(zip(cells, cell_sample)):
        fh.write(f"Sample {i+1}\t{c}\tmelanoma tumor\tHomo sapiens\t{s}\t{resp[s]}\tanti-PD1\n")
    fh.write("\n\nTrailing note line\n")

c2 = dict(cfg)
c2["paths"] = {"raw": "tests/fixture/raw", "processed": "tests/fixture/processed",
               "figures": "tests/fixture/figures", "tables": "tests/fixture/tables"}
c2["checkin_path"] = "tests/fixture/CHECKIN.md"
c2["signature"] = dict(cfg["signature"], n_permutations=4, n_bootstrap=20, n_bootstrap_ci=200, n_top_variance=300, min_mean_expr=0.1)
c2["qc"] = dict(cfg["qc"], min_genes_per_cell=5, min_cells_per_gene=3, n_hvg=300, n_pcs=15)
yaml.safe_dump(c2, open(OUT / "config.yaml", "w"), sort_keys=False)
print(f"fixture: {len(cells)} cells x {len(genes)} genes -> {raw}")
