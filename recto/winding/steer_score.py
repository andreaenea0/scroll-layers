# SPDX-License-Identifier: MIT
"""Second mark with a position selected before seeing remaining reference points."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from .ink_steer import Guide, sample
from .ink_first import panel_cases
from .ink_tiles import readcube
from .ink_panels import record, PANEL, scan


def score(chart, mesh, start, points, positive):
    # Evaluate float32 native exports, including missing reference points in the denominator.
    grid = ((mesh+start).astype("f4").astype(float)-start-chart.center) @ chart.ax[2]
    rc = ((points-chart.center) @ chart.ax[:2].T + chart.shift)/2.
    delta = abs(sample(grid, rc) - (points-chart.center) @ chart.ax[2])
    delta = np.where(np.isfinite(delta), delta, np.inf)
    return np.array([(delta <= 2).sum(), (delta <= 4).sum(), (delta > 8).sum(),
                     (delta > 16).sum(), ((delta <= 4) & positive).sum(),
                     np.isfinite(delta).sum()], dtype=int)


def trial(raw, start, points, positive):
    j = np.argmin(np.sum((points-127.5)**2, axis=1))
    first = points[j].copy()
    guide = Guide(raw, first)
    q, gains = guide.choices()
    before = score(guide.chart, guide.mesh, start, points, positive)
    marks = guide.project(points)
    options = []
    accepted = []
    for query in q:
        d = np.linalg.norm(marks-query, axis=1)*2
        k = d.argmin()
        if d[k] > 8:
            accepted.append(False)
            options.append(before)
            continue
        try:
            grid = guide.apply(points[k])
        except ValueError:
            accepted.append(False)
            options.append(before)
            continue
        accepted.append(True)
        options.append(score(guide.chart, grid, start, points, positive))
    selected = gains.argmax() if len(q) else None
    return dict(n=len(points), positives=int(positive.sum()), choices=len(q),
                raw_sha256=hashlib.sha256(raw).hexdigest(),
                picked=int(bool(accepted) and accepted[selected]),
                random_answer=float(np.mean(accepted)) if accepted else 0.,
                one=before.tolist(),
                guide=options[selected].tolist() if options else before.tolist(),
                random=np.mean(options, axis=0).tolist() if options else before.tolist())


def test(root, source, name):
    row = record(root / "panels", name, False)
    positive = row["label"][row["known"]].astype(bool)
    for i, start, ii, points in panel_cases(row):
        raw = readcube(source, start)
        yield dict(name=name, tile=i, **trial(raw, start, points, positive[ii]))


def report(rows):
    out = {}
    for name in PANEL:
        items = [r for r in rows if r["name"] == name]
        sums = {k:np.sum([r[k] for r in items], axis=0).tolist() for k in ("one", "guide", "random")}
        out[name] = dict(crops=len(items), n=sum(r["n"] for r in items),
                         positives=sum(r["positives"] for r in items),
                         picked=sum(r["picked"] for r in items),
                         random_answer=sum(r["random_answer"] for r in items), **sums)
    avg = {a:np.mean([np.array(row[a])/row["n"] for row in out.values()], axis=0).tolist()
           for a in ("one", "guide", "random")}
    return dict(by_scroll=out, equal_scroll=avg, crops=rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("--fetch", action="store_true")
    args = p.parse_args()
    results = []
    for name in PANEL:
        record(args.cache / "panels", name, args.fetch)
        vol = scan(args.cache, name, args.fetch)
        results.extend(test(args.cache, vol, name))
    print(json.dumps(report(results), allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
