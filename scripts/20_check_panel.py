"""Check both sets of external scores offline, using only Python's standard library.

Run without arguments to read the saved five-gene inputs. After Step 6, use
--from-bulk data/processed/bulk to recreate them. Use --write-comparison to
regenerate the cohort-level table of changed classifications. No fitting takes place.
"""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
from statistics import fmean, pstdev

TABLES = Path(__file__).resolve().parents[1] / "results/tables"
RUN = TABLES / "revision4"
PANEL = RUN / "panel_expression.tsv"
COMPARISON = RUN / "diagnostics/scaling_changes.tsv"
COUNTS = {"liu": (118, 47), "hugo": (26, 14), "riaz": (51, 10), "gide": (41, 19)}


def read(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def extract(folder, genes):
    labels = read(folder / "bulk_labels.tsv")
    rows = []
    for cohort in COUNTS:
        meta = {r["patient"]: r for r in labels if r["cohort"] == cohort}
        with gzip.open(folder / f"{cohort}_expr.tsv.gz", "rt") as f:
            table = csv.reader(f, delimiter="\t")
            patients = next(table)[1:]
            selected = {row[0]: row[1:] for row in table if row[0] in genes}
        if set(patients) != set(meta) or set(selected) != set(genes):
            raise ValueError(f"Unexpected patient or gene keys in {cohort}")
        for j, patient in enumerate(patients):
            # The Hugo matrix stores the average of Pt27A and Pt27B under Pt27.
            row = meta[patient]
            rows.append(dict(cohort=cohort, sample=row["sample"], response=row["response"],
                             **{gene: selected[gene][j] for gene in genes}))
    return rows


def scores(rows, features, intercept, reference):
    values = [[float(r[f["gene"]]) for r in reference] for f in features]
    params = [(fmean(col), pstdev(col) or 1.0) for col in values]
    for row in rows:
        logit = intercept + sum(f["coefficient"] * (float(row[f["gene"]]) - mu) / sd
                                for f, (mu, sd) in zip(features, params))
        yield 1 / (1 + math.exp(-logit))


def verify(rows, model):
    by_cohort = {c: [r for r in rows if r["cohort"] == c] for c in COUNTS}
    if len(rows) != sum(n for n, _ in COUNTS.values()):
        raise ValueError("Unexpected panel size")
    for c, part in by_cohort.items():
        if (len(part), sum(r["response"] == "R" for r in part)) != COUNTS[c] or (
                len({r["sample"] for r in part}) != len(part) or
                {r["response"] for r in part} != {"R", "NR"}):
            raise ValueError(f"Unexpected sample keys or outcomes in {c}")
    train = by_cohort["liu"]
    for f in model["features"]:
        vals = [float(r[f["gene"]]) for r in train]
        if abs(fmean(vals) - f["mean"]) > 1e-12 or abs(pstdev(vals) - f["scale"]) > 1e-12:
            raise ValueError("Liu scaling does not match the locked model")
    old, new = (read(p) for p in (TABLES / "bulkdisc_validation_predictions.tsv",
                                  RUN / "external/validation_predictions.tsv"))
    if len(old) != 118 or len(new) != 118:
        raise ValueError("Unexpected prediction count")
    comparison = []
    for c in ("hugo", "riaz", "gide"):
        part = by_cohort[c]
        calls = []
        for saved, reference in ((old, part), (new, train)):
            index = {r["sample"]: r for r in saved if r["cohort"] == c}
            probabilities = scores(part, model["features"], model["intercept"], reference)
            predicted = []
            for row, prob in zip(part, probabilities, strict=True):
                record = index[row["sample"]]
                observed = int(row["response"] == "R")
                if int(record["response"]) != observed or not math.isclose(
                        prob, float(record["prob_responder"]), rel_tol=0, abs_tol=1e-12):
                    raise ValueError(f"Score or label mismatch for {c} {row['sample']}")
                predicted.append(int(prob >= model["threshold"]))
            calls.append(predicted)
        truth = [int(row["response"] == "R") for row in part]
        transitions = [(a == y, b == y) for a, b, y in zip(*calls, truth, strict=True)]
        lost = transitions.count((True, False))
        gained = transitions.count((False, True))
        before = sum(a for a, _ in transitions)
        after = sum(b for _, b in transitions)
        comparison.append(dict(cohort=c, n=len(part), draft3_correct=before, draft4_correct=after,
                               changed=lost + gained, correct_to_incorrect=lost, incorrect_to_correct=gained))
        print(f"{c}: {sum(calls[1])}/{len(part)} predicted responders using Liu scaling. "
              f"Correct in drafts 3 and 4: {before} and {after}. Changed: {lost + gained}.")
    total = {"cohort": "pooled"}
    for key in comparison[0]:
        if key != "cohort":
            total[key] = sum(row[key] for row in comparison)
    correct = [total["draft3_correct"], total["draft4_correct"]]
    changed = total["changed"]
    if (correct, changed) != ([65, 53], 56):
        raise ValueError("Unexpected difference between the two scoring rules")
    print(f"Verified 118 scores per draft, {changed} changed classifications, {correct[0]} vs {correct[1]} correct.")
    return [*comparison, total]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from-bulk", type=Path, help="Regenerate the five-gene table from Step 6")
    parser.add_argument("--write-comparison", action="store_true", help="Rebuild scaling_changes.tsv")
    args = parser.parse_args()
    payload = (RUN / "locked_model.json").read_bytes()
    checksum = hashlib.sha256(payload).hexdigest()
    if checksum != (RUN / "locked_model.sha256").read_text().strip():
        raise ValueError("Model checksum mismatch")
    if checksum != json.loads((RUN / "external/provenance.json").read_text())["model_sha256"]:
        raise ValueError("External scores refer to a different model")
    model = json.loads(payload)
    genes = [f["gene"] for f in model["features"]]
    rows = extract(args.from_bulk, genes) if args.from_bulk else read(PANEL)
    comparison = verify(rows, model)
    if args.write_comparison:
        with COMPARISON.open("w", newline="", encoding="utf-8") as out:
            writer = csv.DictWriter(out, list(comparison[0]), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(comparison)
    if read(COMPARISON) != [{k: str(v) for k, v in row.items()} for row in comparison]:
        raise ValueError("Saved changes by cohort disagree with the two sets of predictions")
    print(f"Verified changes by cohort. Correct to incorrect: {comparison[-1]['correct_to_incorrect']}. "
          f"Incorrect to correct: {comparison[-1]['incorrect_to_correct']}.")
    if args.from_bulk:
        with PANEL.open("w", newline="", encoding="utf-8") as out:
            writer = csv.DictWriter(out, ["cohort", "sample", "response", *genes],
                                    delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
