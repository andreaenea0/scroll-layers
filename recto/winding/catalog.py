"""Identify nominal steps that deserve inspection in the PHerc. 139 inventory."""

import argparse
import json
from pathlib import Path

import numpy as np

from recto.stack.input import Scan, measure
from recto.stack.solver import count_peaks

from .evaluate import distances, score
from .restore import inputs
from .solver import area_map, grid, inside, restore


def proximity(ref, other):
    d = distances(ref[inside(ref)], other)
    small = grid(inside(ref), d <= 4)
    w = area_map(np.where(small[..., None], ref, -1))
    return [
        len(d),
        int((d <= 2).sum()),
        int((d <= 4).sum()),
        int((d <= 8).sum()),
        round(float(w.sum()), 4),
        np.percentile(d, [10, 50, 90]).round(2).tolist(),
    ]


def inspect(s, lo, hi):
    f, _, _ = measure(s, lo, hi, 1)
    a, b = f["Q"], s.grid(hi)[0]
    count = count_peaks(f)
    t = f["span"]
    paired = f["ok"] & (t < 80) & (t > -80)
    vals = t[paired]
    z = dict(
        lo=lo,
        hi=hi,
        paired=int(paired.sum()),
        active=int(f["active"].sum()),
        tq=np.percentile(vals, [10, 25, 50, 75, 90]).round(3).tolist() if len(vals) else None,
        peaks=np.bincount(count, minlength=4).tolist(),
        geom=[proximity(a, b), proximity(b, a)],
    )
    if hi == lo + 2:
        review, _, report = restore(f)
        z["accepted"] = report["accepted"]
        if report["accepted"]:
            z["area"] = report["review"]["cm2"]
            # The intervening public segment is loaded only to describe agreement.
            m = score(s.grid(lo + 1)[0], review)
            z["rg"] = [m["recall2"], m["precision2"]]
    return z


def flags(z):
    close = all(g[2] > 0.5 * g[0] for g in z["geom"])
    gap = z["active"] > 0 and z["peaks"][0] <= 0.5 * z["active"]
    return dict(possible_overlap=close, possible_extra=gap)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="New results directory")
    parser.add_argument("--focus", action="store_true", help="Only inspect 40 to 44 and 45 to 47")
    inputs(parser)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    s = Scan(139, args.fetch or args.offline, online=args.fetch is not None, m7=args.m7)
    edges = (40, 41, 42, 43, 45, 46) if args.focus else range(23, 59)
    for lo, hi in [(i, i + 1) for i in edges] + [(40, 42), (41, 43), (42, 44), (45, 47)]:
        result = inspect(s, lo, hi)
        result.update(flags(result))
        path = args.out / f"{lo}-{hi}.json"
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
        print(json.dumps([lo, hi, flags(result)]), flush=True)


if __name__ == "__main__":
    main()
