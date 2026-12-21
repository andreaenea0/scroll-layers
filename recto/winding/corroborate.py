"""Three CT acquisitions at fixed points on the largest separated patch."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from recto.stack.input import Scan

from .data import sample
from .fine import FINE, fine_zyx
from .polar import directions, quads
from .regional_scan import (
    JANUARY,
    TRANSFORM,
    TRANSFORM_SHA,
    Grid,
    coordinates,
    source_file,
    warp,
)
from .solver import dot, unit
from .unroll import largest


def positions(chart, bound, step=4, threshold=4):
    a = np.load(bound, mmap_mode="r")
    accept = a > threshold * 1024
    accept = largest(accept)[0]
    with np.load(chart, allow_pickle=False) as row:
        x = row["radius2"]
        z0 = int(row["z0"])
        start = int(row["start"])
        ctr = row["ctr"]
    if accept.shape != tuple(s - 1 for s in x.shape) or (accept & ~quads(x > 0)).any():
        raise ValueError("Mismatched bound and surface")
    i, j = np.where(accept[::step, ::step])
    i *= step
    j *= step
    dirs = directions(4096)

    def xyz(i, j):
        return np.column_stack([ctr + x[i, j, None] * 0.5 * dirs[(start + j) % 4096], z0 + i * 2])

    a, b, c, d = xyz(i, j), xyz(i, j + 1), xyz(i + 1, j + 1), xyz(i + 1, j)
    p = 0.5 * (a + c)
    normal = unit(np.cross(c - a, d - b))
    assert (dot(normal[:, :2], dirs[(start + j) % 4096]) > 0).all()
    return dict(p=p, n=normal, r=i, c=j)


def signals(v, a, k):
    """Sample profiles from -12 through +12 T2 voxels. Keep zero for unavailable data."""
    if k == "jan":
        tr = source_file(TRANSFORM, v.cache, True).read_bytes()
        if hashlib.sha256(tr).hexdigest() != TRANSFORM_SHA:
            raise ValueError("Unexpected registration revision")
        tf = json.loads(tr)
        g = Grid(JANUARY, v.cache)
    if k == "apr":
        g = Grid(FINE, v.cache)
    p = a["p"]
    n = a["n"]
    z = a["r"]
    c = a["c"]
    order = np.lexsort((z, c // 32, z // 32))
    w = np.arange(-12, 12.01, 0.5)
    values = np.zeros((len(p), len(w)), np.float32)
    for offset in range(0, len(p), 45000):
        ii = order[offset : offset + 45000]
        U = np.zeros((len(ii), len(w)), np.float16)
        for t in range(0, len(ii), 14000):
            ix = ii[t : t + 14000]
            if k == "raw":
                U[t : t + len(ix)] = sample(v, "raw", p[ix, None] + n[ix, None] * w[None, :, None])
            else:
                f = (
                    lambda d: (warp(p[ix] + n[ix] * d, tf) + 0.5) / 2 - 0.5
                    if k == "jan"
                    else fine_zyx(p[ix] + n[ix] * d)[:, ::-1]
                )
                lo, hi = f(-12), f(12)
                valid = (
                    (np.minimum(lo, hi) > 2) & (np.maximum(lo, hi) < np.array(g.shape)[::-1] - 3)
                ).all(1)
                ids = np.flatnonzero(valid)
                if len(ids):
                    d = (hi[ids] - lo[ids]) / 24
                    U[t + ids] = coordinates(
                        g, lo[ids, None] + d[:, None] * (w + 12)[None, :, None]
                    )

        values[ii] = U
    return values, w


def contrast(values, w, shifts):
    valid = (values.min(axis=1) > 0) & np.isfinite(values).all(axis=1)

    def mean(c):
        return values[:, abs(w - c) <= 1].mean(axis=1)

    columns = [mean(1.5 + s) - mean(-4.5 + s) for s in shifts]
    return valid, np.column_stack(columns)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chart", type=Path, help="chart.npz from unroll")
    parser.add_argument("bound", type=Path, help="bound.npy from clearance on this chart")
    parser.add_argument("out", type=Path, help="New JSON results file")
    parser.add_argument(
        "--fetch", type=Path, required=True, help="Raw CT cache, including registrations"
    )
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Use a new report path")
    v = Scan(139, args.fetch, online=True)
    a = positions(args.chart, args.bound)
    shifts = [-6, -3, 0, 3, 6]
    result = dict(sampled=len(a["p"]), shift_voxels=shifts)
    common = np.ones(len(a["p"]), bool)
    rows = []
    for k in ["raw", "jan", "apr"]:
        values, w = signals(v, a, k)
        valid, q = contrast(values, w, shifts)
        common &= valid
        rows.append(q)
        joint = np.array([r[common] for r in rows])
        if not common.any():
            result[k] = dict(valid=int(valid.sum()), common=0)
            print(k, result[k], flush=True)
            continue
        result[k] = dict(
            valid=int(valid.sum()),
            mean_contrast=np.round(q[valid].mean(axis=0, dtype=np.float64), 3).tolist(),
            positive=(q[valid] > 0).sum(axis=0).tolist(),
            common=int(common.sum()),
            joint_positive=(joint > 0).all(axis=0).sum(axis=0).tolist(),
            joint_above_15=(joint > 15).all(axis=0).sum(axis=0).tolist(),
            joint_best_at_center=int((joint.argmax(axis=2) == 2).all(axis=0).sum()),
            joint_unique_best_at_center=int(
                (
                    (joint[:, :, 2] > joint[:, :, :2].max(axis=2))
                    & (joint[:, :, 2] > joint[:, :, 3:].max(axis=2))
                )
                .all(axis=0)
                .sum()
            ),
        )
        print(k, result[k], flush=True)
    args.out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
