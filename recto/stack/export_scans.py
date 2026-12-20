"""Repeated crossings and registered CT checks on an external set of proposed gaps."""

import argparse
import json
from pathlib import Path

import numpy as np

from recto.stack.atlas_eval import Collector
from recto.stack.export_views import boxes
from recto.stack.exports import CASES, methods
from recto.stack.guard import remove
from recto.stack.input import Scan, measure
from recto.stack.ridge_eval import dense_rays
from recto.stack.trace import area
from recto.winding.corroborate import signals
from recto.winding.data import sha
from recto.winding.physical import crossings


def positions(g, output, regions):
    p, d, t = (g[k] for k in ("p", "d", "t"))
    mid = p + d * t[:, None] * 0.5
    picks = [np.flatnonzero(((mid >= b) & (mid < b + 384)).all(-1)) for b in regions]
    idx = np.concatenate(picks)
    j = np.repeat(np.arange(len(regions)), [len(t) for t in picks])
    p, d, t = p[idx], d[idx], t[idx]
    z = {
        k: crossings(p, d, t, q)
        for k, q in output.items()
        if k in ["interleaf", "ridge", "local_ridge", "review"]
    }
    joint = np.isfinite(z["interleaf"]) & np.isfinite(z["ridge"])
    return p[joint], d[joint], j[joint], {k: w[joint] for k, w in z.items()}


def multiview(v, g, output, regions):
    p, d, j, z = positions(g, output, regions)
    result = []
    for scan in ["jan", "apr"]:
        results = {}
        for name in ["interleaf", "ridge", "local_ridge", "review"]:
            valid = np.isfinite(z[name])
            pos = p[valid] + z[name][valid, None] * d[valid]
            u, w = signals(
                v, dict(p=pos, n=d[valid], r=np.floor(pos[:, 2]), c=np.floor(pos[:, 1])), scan
            )
            good = (u.min(1) > 0) & np.isfinite(u).all(1)
            y = np.full((len(j), 3), np.nan)
            y[np.flatnonzero(valid)[good]] = np.column_stack(
                [u[good][:, np.isin(w, [s - 1, s, s + 1])].mean(1) for s in [-6, 0, 6]]
            )
            results[name] = y
        same = np.isfinite(results["interleaf"][:, 1]) & np.isfinite(results["ridge"][:, 1])
        for r in range(len(regions)):
            subset = (j == r) & same
            rec = dict(scan=scan, box=r, paired=int(subset.sum()), stats={})
            for name, y in results.items():
                lo, center, hi = y[subset & np.isfinite(y[:, 1])].T
                if len(center):
                    rec["stats"][name] = dict(
                        n=len(center),
                        mean=round(float(center.mean()), 4),
                        low=round(float(lo.mean()), 4),
                        high=round(float(hi.mean()), 4),
                        peak=int(((center > lo) & (center > hi)).sum()),
                    )
            result.append(rec)
    return result


def evaluate(v, a, b, archive):
    f = measure(v, a, b, 1)[0]
    output = methods(v, a, b, f, archive)
    g = dense_rays(f)
    result = {"guard": {}}
    ctx = Collector(g["p"], g["d"], g["t"], output=True)
    try:
        for name in ["interleaf", "ridge", "local_ridge"]:
            q = output[name]
            trimmed, report = remove(ctx, q, len(g["t"]))
            report.update(
                area_cm2=round(float(area(q, v.pitch)), 5),
                retained_cm2=round(float(area(trimmed, v.pitch)), 5),
                xyz_sha256=sha(trimmed),
            )
            result["guard"][name] = report
    finally:
        ctx.close()
    if v.number == 139:
        result["registered"] = multiview(v, g, output, boxes(archive, v.number, a, b))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--fetch", type=Path, required=True)
    parser.add_argument("--m7-139", type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    for n, a, b in CASES:
        v = Scan(n, args.fetch, online=True, m7=args.m7_139 if n == 139 else None)
        result = evaluate(v, a, b, args.archive)
        filename = args.out / f"scans-{a}.json"
        filename.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print(filename, flush=True)


if __name__ == "__main__":
    main()
