"""Reproduce the 104-window aggregate scores from disk_reader outputs."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from .strokes import SHAPES

FIELDS = ("ap_seen", "ap", "auc", "common", "near", "isolated")
METHODS = ("seed", "disk")


def load(root):
    rows = []
    for i, (count, _) in enumerate(SHAPES):
        for j in range(count):
            r = json.loads((root / f"{i}-{j:02d}.json").read_text())
            if (r["canvas"], r["stroke"]) != (i, j):
                raise ValueError("Check window")
            rows.append(r)
    if sum(t["n"] for t in rows) != 48466 or sum(t["ink"] for t in rows) != 9437:
        raise ValueError("Check evaluation points")
    return rows


def metrics(rows):
    out = {}
    for key in FIELDS:
        values = np.array(
            [
                [r[m][key] for m in METHODS]
                for r in rows
                if all(r[m][key] is not None for m in METHODS)
            ]
        ).reshape(-1, 2)
        if not len(values):
            continue
        better = values[:, 1] > values[:, 0]
        worse = values[:, 1] < values[:, 0]
        out[key] = [
            len(values),
            *values.mean(0).tolist(),
            int(better.sum()),
            int((~better & ~worse).sum()),
            int(worse.sum()),
        ]
    return out


def report(rows):
    per = {}
    for name in sorted(set(r["scroll"] for r in rows)):
        group = [r for r in rows if r["scroll"] == name]
        per[name] = metrics(group)
    totals = {
        k: sum(r[k] for r in rows) for k in ("n", "ink", "near", "common", "isolated", "pixels")
    }
    for method in METHODS:
        totals[method] = {
            k: sum(r[method][k] for r in rows) for k in ("support", "positive", "within2", "above8")
        }
    macro = {
        k: np.mean([s[k][1:3] for s in per.values()], axis=0).tolist()
        for k in FIELDS
        if all(k in s for s in per.values())
    }
    return dict(counts=totals, windows=metrics(rows), by_scroll=per, equal_scroll=macro)


def table(rows, path):
    def line(r):
        row = {
            k: r[k]
            for k in (
                "canvas",
                "stroke",
                "scroll",
                "n",
                "ink",
                "pixels",
                "common",
                "near",
                "isolated",
            )
        }
        for name in METHODS:
            for field in ("support", "positive", "within2", "above8", *FIELDS):
                v = r[name][field]
                row[name + "_" + field] = round(v, 8) if isinstance(v, float) else v
        return row

    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=line(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(map(line, rows))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scores", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    rows = load(args.scores)
    table(rows, args.out)
    print(json.dumps(report(rows), allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
