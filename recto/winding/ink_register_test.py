# SPDX-License-Identifier: MIT
"""One control point per disjoint evaluation interior, with no supplied normal."""
import argparse
import json
from pathlib import Path
import time

import numpy as np
from scipy import ndimage as ndi

from .ink_field import Leaves
from .ink_first import panel_cases
from .ink_panels import PANEL, record, scan
from .ink_register import register
from .ink_tiles import readcube
from .ink_trace import anchored, coarse


def counts(err):
    return [int(np.sum(err <= t)) for t in (2, 4, 8)]


def measure(chart, mesh, points, ink):
    """Distance to the bilinear mesh along the common chart depth direction."""
    rc = (points - chart.center) @ chart.ax[:2].T + chart.shift
    hit = np.column_stack([
        ndi.map_coordinates(v, (rc / 2).T, order=1, mode="constant", cval=np.nan)
        for v in mesh.transpose(2, 0, 1)
    ])
    dist = np.linalg.norm(hit - points, axis=-1)
    ok = np.isfinite(mesh).all(axis=2)
    faces = ok[:-1, :-1] & ok[1:, :-1] & ok[:-1, 1:] & ok[1:, 1:]
    lengths = [np.linalg.norm(np.diff(mesh, axis=i), axis=-1) for i in [0, 1]]
    valid = np.concatenate([a[np.isfinite(a)] for a in lengths])
    return dict(
        hits=counts(dist), ink_hits=counts(dist[ink]),
        missing=int(np.count_nonzero(~np.isfinite(dist))),
        quads=int(faces.sum()), edges_over_4=int((valid > 4).sum()),
        max_edge=float(valid.max(initial=0)),
    )


def cases(cache, name, online):
    row = record(cache / "panels", name, online)
    source = scan(cache, name, online)
    for i, base, index, q in panel_cases(row):
        seed = q[np.argmin(np.sum((q - 127.5) ** 2, axis=1))]
        radius = np.linalg.norm(q - seed, axis=1)
        use = (radius >= 24) & (radius <= 112)
        raw = readcube(source, base)
        start = time.perf_counter()
        chart = Leaves(raw, None)
        wide = coarse(chart)
        grid = anchored(wide, seed)
        t = time.perf_counter()
        refined = register(wide, seed, grid)
        end = time.perf_counter()
        if not np.array_equal(np.isfinite(grid), np.isfinite(refined)):
            raise ValueError("Topology changed")
        candidates = dict(plane=anchored(wide, seed, plane=True),
                          fine=anchored(chart, seed), original=grid, registered=refined)
        y = row["label"][row["known"]][index][use].astype(bool)
        yield dict(panel=name, tile=i, n=len(y), ink=int(y.sum()),
                   initial_seconds=round(t - start, 4), extra_seconds=round(end - t, 4),
                   scores={k: measure(chart, g, q[use], y) for k, g in candidates.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    access = parser.add_mutually_exclusive_group(required=True)
    access.add_argument("--fetch", type=Path)
    access.add_argument("--offline", type=Path)
    parser.add_argument("--only", choices=tuple(PANEL), nargs="+")
    a = parser.parse_args()
    data = []
    for name in a.only or PANEL:
        data.extend(cases(a.fetch or a.offline, name, bool(a.fetch)))
    with a.out.open("x", encoding="utf-8") as f:
        json.dump(data, f, indent=2, allow_nan=False)
        f.write("\n")
    for k in data[0]["scores"]:
        total = np.sum([row["scores"][k]["hits"] for row in data], axis=0)
        print(k, total.tolist(), "of", sum(r["n"] for r in data))


if __name__ == "__main__":
    main()
