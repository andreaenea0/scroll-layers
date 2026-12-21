"""Check a single-click surface against other labelled points in the same context."""

import argparse
import json
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi

from .ink_profiles import data
from .ink_field import Leaves
from .ink_tiles import blocks, readcube
from .ink_trace import anchored, coarse


def panel(cache, case, fetch=False):
    p, n, y, t, v, line, um, boxes = data(case, cache, fetch)
    for k, (start, idx) in enumerate(blocks(p)):
        q = p[idx] - start
        active = ((q >= 12) & (q <= 243)).all(1)
        distance = np.linalg.norm(q - 127.5, axis=1)
        valid = active & y[idx] & (distance <= 85)
        if not valid.any():
            continue
        pos = np.argmin(np.where(valid, distance, np.inf))
        dr = np.linalg.norm(q - q[pos], axis=1)
        check = active & (dr >= 24) & (dr <= 112)
        if np.count_nonzero(y[idx[check]]) < 16 or np.count_nonzero(~y[idx[check]]) < 32:
            continue
        yield k, v, start, q[pos], n[idx[pos]], q[check], y[idx[check]], idx[check]


def distances(chart, mesh, q):
    # Intersect an orthographic line through each reference point with the regular grid.
    rc, _ = chart.coords(q)
    hit = np.stack(
        [
            ndi.map_coordinates(a, (rc / 2).T, order=1, mode="constant", cval=np.nan)
            for a in mesh.transpose(2, 0, 1)
        ],
        axis=1,
    )
    return np.linalg.norm(hit - q, axis=1)


def counts(d):
    return [
        int(i)
        for i in [
            len(d),
            np.isfinite(d).sum(),
            (d <= 2).sum(),
            (d <= 4).sum(),
            (d > 8).sum(),
            (d > 16).sum(),
        ]
    ]


def evaluate(cache, case, fetch=False):
    for k, v, start, point, norm, q, y, ids in panel(cache, case, fetch):
        raw = readcube(v, start)
        L = Leaves(raw, None)
        W = coarse(L)
        for offset in [0, -4, 4]:
            seed = point + offset * norm
            for name, chart in [("plane", L), ("fine", L), ("trace", W)]:
                mesh = anchored(chart, seed, plane=name == "plane")
                d = distances(L, mesh, q)
                yield dict(
                    case=case,
                    tile=k,
                    offset=offset,
                    method=name,
                    all=counts(d),
                    ink=counts(d[y]),
                    blank=counts(d[~y]),
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument(
        "--case", type=int, choices=[0, 1, 2, 58, 60], nargs="+", default=[0, 1, 2, 58, 60]
    )
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    for case in args.case:
        for record in evaluate(args.cache, case, args.fetch):
            print(json.dumps(record), flush=True)


if __name__ == "__main__":
    main()
