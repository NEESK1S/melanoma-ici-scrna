"""Plot the 118 saved out-of-cohort scores and response labels without refitting.

Run from the project root. Horizontal position is the logit of the original
model score. Vertical offsets only separate overlapping symbols. Axes display
the original score units. Both summaries are computed from the plotted points.
"""
import argparse
import csv
from math import log
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle


WIDTH, HEIGHT = 6.9 * 72, 1.95 * 72
LEFT, RIGHT = 44, 391
START, END = 16.5, HEIGHT - 26.5
INK, MUTED, GRID = "#142530", "#334950", "#D3DCE0"
BLUE, ORANGE = "#005E96", "#B94C10"
THRESHOLD = .5
COHORTS = ["hugo", "riaz", "gide"]


def position(p):
    logit = log(p / (1 - p))
    return LEFT + (RIGHT - LEFT) * (logit + 10.95) / 16.1


def read_data(path):
    data = {c: {0: [], 1: []} for c in COHORTS}
    seen = set()
    with path.open(encoding="utf8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            name = row["cohort"]
            key = (name, row["sample"])
            p = float(row["prob_responder"])
            if key in seen or not 0 < p < 1 or not LEFT + 2 < position(p) < RIGHT - 2:
                raise ValueError("Check unique sample IDs and score limits.")
            seen.add(key)
            data[name][int(row["response"])].append(p)
    if [(len(data[c][1]), len(data[c][0])) for c in COHORTS] != [(14, 12), (10, 41), (19, 22)]:
        raise ValueError("Unexpected sample sizes for this report.")
    return data


def spread(xs, spacing=3.55):
    """Place sorted x coordinates in the nearest free lane, preserving each x."""
    groups = []
    for x in sorted(xs):
        for lane in groups:
            if x - lane[-1] >= spacing:
                lane.append(x)
                break
        else:
            groups.append([x])
    by_distance = sorted(range(len(groups)), key=lambda i: abs(i - (len(groups) - 1) / 2))
    return [(x, (i - (len(groups) - 1) / 2) * spacing)
            for lane, i in zip(groups, by_distance) for x in lane]


def draw(data, out):
    out.mkdir(parents=True, exist_ok=True)
    fig = plt.figure(figsize=(WIDTH / 72, HEIGHT / 72), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, WIDTH), ylim=(HEIGHT, 0))
    ax.set_axis_off()

    def text(x, y, value, size=8, align="center", bold=False, color=INK):
        ax.text(x, y, value, fontsize=size, ha=align, va="center",
                weight="bold" if bold else "normal", color=color, zorder=5)

    def line(x1, y1, x2, y2, color=GRID, width=.45, **kw):
        ax.plot([x1, x2], [y1, y2], color=color, lw=width, zorder=1, **kw)

    def symbol(x, y, response):
        if response == 1:
            item = Circle((x, y), 1.5, fc=BLUE, edgecolor="none")
        else:
            item = Rectangle((x - 1.075, y - 1.075), 2.15, 2.15,
                             fc="white", edgecolor=ORANGE, lw=.72)
        item.set_zorder(4)
        ax.add_patch(item)

    text(3, 7.4, "Cohort", 8.1, "left", True)
    symbol(55, 7.4, 1)
    text(61, 7.4, "Responder", 8.0, "left")
    symbol(118, 7.4, 0)
    text(124, 7.4, "Non-responder", 8.0, "left")
    text(position(.5), 7.4, "0.5 cutoff", 7.9, bold=True)
    text(423, 7.4, "Predicted R", 7.95, bold=True)
    text(475, 7.4, "AUROC", 7.95, bold=True)
    ticks = [.0001, .001, .01, .1, .5, .9, .99]
    for p in ticks:
        x = position(p)
        if p == THRESHOLD:
            line(x, START - 2, x, END, INK, .94, dashes=(3, 1.7))
        else:
            line(x, START, x, END, "#DBE1E4", .45)
        line(x, END, x, END + 2.3, MUTED, .55)
        text(x, END + 8.1, f"{p:g}", 7.5, bold=p == THRESHOLD)

    line(1.7, START, WIDTH - 1.7, START, "#9AABB3", .55)
    line(1.7, END, WIDTH - 1.7, END, "#9AABB3", .55)
    plotted = 0
    boundaries = [START, START + 28.6, END - 28.6, END]
    for j, cohort in enumerate(COHORTS):
        top, bottom = boundaries[j:j+2]
        mid = (top + bottom) / 2
        r, nr = data[cohort][1], data[cohort][0]
        n = len(r) + len(nr)
        called = sum(p >= THRESHOLD for p in r + nr)
        auc = sum((a > b) + .5 * (a == b) for a in r for b in nr) / (len(r)*len(nr))
        text(3, mid - 4.8, cohort.title(), 8.9, "left", True)
        text(3, mid + 5.6, f"n = {n}", 7.3, "left", color=MUTED)
        text(423, mid, f"{called} / {n}", 8.65)
        text(475, mid, f"{auc:.3f}", 8.65)
        if j:
            line(1.7, top, WIDTH - 1.7, top)
        lanes = [spread(map(position, group)) for group in (r, nr)]
        spans = [max(abs(dy) for _, dy in lane) + 1.5 for lane in lanes]
        gap = (bottom - top - 2 * sum(spans)) / 3
        if gap < .6:
            raise ValueError("New scores require more vertical space.")
        for response, lane, center in [(1, lanes[0], top + gap + spans[0]),
                                       (0, lanes[1], bottom - gap - spans[1])]:
            for x, dy in lane:
                symbol(x, center + dy, response)
                plotted += 1
    if plotted != 118:
        raise AssertionError("All 118 patients must be represented.")
    text((LEFT + RIGHT) / 2, HEIGHT - 5.8, "Five-gene model score (logit scale)", 8.1)
    for ext in ("png", "pdf"):
        options = {"metadata": {"CreationDate": None, "ModDate": None}} if ext == "pdf" else {}
        fig.savefig(out / f"external_scores.{ext}", dpi=400, facecolor="white", **options)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", type=Path,
                    default=Path("results/tables/revision4/external/validation_predictions.tsv"))
    ap.add_argument("--out", type=Path, default=Path("results/figures/diagnostics"))
    args = ap.parse_args()
    with plt.rc_context({"font.family": "DejaVu Sans", "pdf.fonttype": 42}):
        draw(read_data(args.input), args.out)


if __name__ == "__main__":
    main()
