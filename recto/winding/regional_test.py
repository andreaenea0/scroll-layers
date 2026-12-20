"""Evaluate the optional regional rule on all 71 PHerc. 139 intervals."""

import argparse
import json
from pathlib import Path

from recto.stack.input import Scan, measure

from .data import read_xyz
from .evaluate import score
from .regional import alternatives, propose
from .restore import inputs
from .solver import faces

CONTROL = (50, 35, 36, 41, 42, 43)


def compare(v, lo, hi, f, vc=None):
    q, info = propose(f)
    row = dict(lo=lo, hi=hi, selection=info)
    if hi == lo + 1:
        return row
    if not q:
        raise ValueError("No valid rays")
    q.update(alternatives(f, q))
    i = lo + 1
    if vc is not None and i in CONTROL:
        for side, k in [("out", lo), ("in", hi)]:
            q["vc_" + side] = read_xyz(vc / f"{k}-{side}-1.tifxyz")
    ref = v.grid(i)[0]
    scores = {}
    for name, p in q.items():
        if not faces(p).any():
            scores[name] = [0.0] * 6
            continue
        r = score(ref, p)
        a, b = r["reference"], r["proposal"]
        scores[name] = [
            round(100 * float(z), 3)
            for z in [
                r["recall2"],
                r["precision2"],
                r["f1"],
                a["within4"] / a["n"],
                b["within4"] / b["n"],
            ]
        ] + [round(r["cm2"], 3)]
    row["scores"] = scores
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="New JSON report")
    parser.add_argument("--vc", type=Path, help="Native one-step runs for six comparisons")
    parser.add_argument("--case", type=int, choices=range(24, 59), help="Run just one removal")
    inputs(parser)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Use a new report")
    v = Scan(139, args.fetch or args.offline, online=args.fetch is not None, m7=args.m7)
    intervals = [(i, i + 2) for i in range(23, 58)] + [(i, i + 1) for i in range(23, 59)]
    if args.case is not None:
        intervals = [(args.case - 1, args.case + 1)]
    rows = []
    for lo, hi in intervals:
        f = measure(v, lo, hi, 1)[0]
        row = compare(v, lo, hi, f, args.vc)
        rows.append(row)
        print(json.dumps(row, allow_nan=False), flush=True)
    args.out.write_text(json.dumps(rows, allow_nan=False, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
