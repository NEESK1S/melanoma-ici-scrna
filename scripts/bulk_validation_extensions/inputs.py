"""Verified public inputs and historical Step 6 preprocessing."""

import hashlib
import importlib.util
import io
import json
import re
import shutil
import subprocess
import sys
import tempfile
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import yaml

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
REPORT_DIR = REPO / "docs" / "bulk_validation_extensions"
STATE_COMMIT = "85b159aad30b41e48e7a25b4b14ce6455f208459"
CROSS_COMMIT = "6f85593f53b2722730d3720d38c329d67988920f"
COHORTS = {"hugo": (26, 14), "riaz": (51, 10), "gide": (41, 19), "liu": (118, 47)}


def revision_file(commit, name):
    try:
        return subprocess.check_output(
            ["git", "-C", str(REPO), "show", f"{commit}:{name}"]
        )
    except subprocess.CalledProcessError as error:
        raise RuntimeError(
            f"Cannot read {name} at {commit}. Use a Git clone with project history."
        ) from error


def verify_source(path, record):
    with path.open("rb") as handle:
        digest = hashlib.file_digest(handle, "sha256").hexdigest()
    if path.stat().st_size != record["bytes"] or digest != record["sha256"]:
        raise ValueError(f"Source size or SHA256 differs: {path}")


def download_source(path, record):
    path.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(3):
        with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as temporary:
            pending = Path(temporary.name)
            try:
                with requests.get(record["url"], stream=True, timeout=(15, 90)) as response:
                    response.raise_for_status()
                    for block in response.iter_content(1024 * 1024):
                        temporary.write(block)
                temporary.close()
                verify_source(pending, record)
                pending.replace(path)
                return
            except requests.RequestException as error:
                response = error.response
                if attempt == 2 or (response is not None and response.status_code in (401, 403)):
                    raise RuntimeError(f"Cannot download {record['url']}: {error}") from error
                time.sleep(2 * (attempt + 1))
            finally:
                pending.unlink(missing_ok=True)


def stage_inputs(cache, raw):
    """Stage only manifest-listed files so unrelated annotations cannot change results."""
    records = json.loads((HERE / "sources.json").read_text())
    for record in records:
        relative = Path(record["path"]).relative_to("data/raw")
        path = cache / relative
        if not path.exists():
            print(f"Downloading {relative}", flush=True)
            download_source(path, record)
        verify_source(path, record)
        target = raw / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, target)
    counts = raw / "gide/cancercell_normalized_counts_genenames.txt"
    with zipfile.ZipFile(raw / "gide/Gide_Quek_CancerCell2019-master.zip", "w") as archive:
        archive.write(counts, counts.name)


def load_harmonizer(commit, directory):
    """Load unmodified project code from a pinned commit in the run's temporary directory."""
    directory.mkdir()
    for name in ("common.py", "06_bulk_harmonize.py"):
        (directory / name).write_bytes(revision_file(commit, f"scripts/{name}"))
    sys.path.insert(0, str(directory))
    try:
        spec = importlib.util.spec_from_file_location(
            "bulk_harmonize", directory / "06_bulk_harmonize.py"
        )
        loader = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(loader)
    finally:
        sys.path.pop(0)
        sys.modules.pop("common", None)
    config = yaml.safe_load(revision_file(commit, "config/config.yaml"))
    return loader, config


def collapse_genes(expression):
    """Keep the highest mean source row per gene, breaking ties by input order."""
    valid = expression.index.notna() & (expression.index.astype(str) != "")
    expression = expression.loc[valid]
    if not np.isfinite(expression.to_numpy(dtype=float)).all():
        raise ValueError("Nonfinite source expression")
    order = np.argsort(-expression.mean(axis=1).to_numpy(), kind="stable")
    ranked = expression.iloc[order]
    return ranked.loc[~ranked.index.duplicated(keep="first")]


def validate_cohort(cohort, expression, labels):
    n, responders = COHORTS[cohort]
    if (
        len(labels) != n
        or (labels.response == "R").sum() != responders
        or not labels.response.isin(["R", "NR"]).all()
        or not labels.index.is_unique
        or not expression.index.is_unique
        or not expression.columns.equals(labels.index)
        or not np.isfinite(expression.to_numpy(dtype=float)).all()
    ):
        raise ValueError(f"{cohort}: unexpected cohort labels or expression")


def state_scores(raw, temporary):
    loader, config = load_harmonizer(STATE_COMMIT, temporary / "state_loader")
    loader.collapse_genes = collapse_genes
    frames = []
    for cohort in COHORTS:
        if cohort == "riaz":
            mapping = config["cohorts"]["riaz"]["riaz_entrez_map"]
            result, error = loader.load_riaz(raw / cohort, mapping)
        else:
            result, error = loader.LOADERS[cohort](raw / cohort)
        if result is None:
            raise ValueError(f"{cohort}: {error}")
        expression, labels = result
        labels = labels.assign(response=labels.recist.map({"CR": "R", "PR": "R", "SD": "NR", "PD": "NR"}))
        labels = labels.dropna(subset=["response"])
        if (labels.groupby("patient").recist.nunique() > 1).any():
            raise ValueError(f"{cohort}: conflicting patient outcomes")
        labels = labels.groupby("patient").first()
        if expression.columns.duplicated().any():
            expression = expression.T.groupby(level=0).mean().T
        if cohort == "hugo":
            mapping = {sample: re.sub(r"[AB]$", "", sample) for sample in expression.columns}
            expression = loader.average_replicates(expression, mapping)
        if cohort == "riaz":
            expression = expression.rename(index={"ENTREZ_915": "CD3D", "ENTREZ_916": "CD3E"})
        expression = expression.loc[:, labels.index]
        validate_cohort(cohort, expression, labels)
        ranks = expression.rank(axis=0, pct=True, method="average").T
        scores = pd.DataFrame({
            "cohort": cohort,
            "state_proxy": ranks[["LTB", "CCR7"]].mean(axis=1),
            "abundance_proxy": ranks[["CD3D", "CD3E"]].mean(axis=1),
            "CD8A_proxy": ranks["CD8A"],
            "response": labels.response,
        })
        # The published fits read the serialized scores using pandas' default float parser.
        serialized = scores.to_csv(sep="\t", index=False, float_format="%.17g")
        frames.append(pd.read_csv(io.StringIO(serialized), sep="\t"))
    return pd.concat(frames, ignore_index=True)


def cross_inputs(raw, temporary):
    loader, config = load_harmonizer(CROSS_COMMIT, temporary / "cross_loader")
    processed = temporary / "processed"
    tables = temporary / "step6_tables"
    tables.mkdir()
    config["paths"] = {"raw": raw, "processed": processed, "tables": tables}
    loader.load_config = lambda: config
    if loader.main() != 0:
        raise RuntimeError("Pinned Step 6 preprocessing failed")
    bulk = processed / "bulk"
    labels = pd.read_csv(bulk / "bulk_labels.tsv", sep="\t")
    reference = pd.read_csv(
        io.BytesIO(revision_file(CROSS_COMMIT, "results/tables/loco_predictions.tsv")),
        sep="\t", index_col=0,
    )
    matrices = []
    metadata = []
    for cohort in COHORTS:
        selected = labels.loc[labels.cohort == cohort].set_index("patient")
        expression = pd.read_csv(bulk / f"{cohort}_expr.tsv.gz", sep="\t", index_col=0)
        expression = expression.loc[:, selected.index]
        validate_cohort(cohort, expression, selected)
        identifiers = [f"{cohort}:{patient}" for patient in selected.index]
        response = (selected.response == "R").astype(int)
        np.testing.assert_array_equal(response, reference.loc[identifiers, "y"])
        metadata.append(pd.DataFrame({"cohort": cohort, "y": response.to_numpy()}, index=identifiers))
        expression.columns = identifiers
        matrices.append(expression.T)
    shared = sorted(set.intersection(*(set(matrix.columns) for matrix in matrices)))
    if len(shared) != 16517:
        raise ValueError(f"Expected 16,517 shared genes, found {len(shared)}")
    features = pd.concat([matrix.loc[:, shared].rank(axis=1, pct=True) for matrix in matrices])
    return features, pd.concat(metadata), reference
