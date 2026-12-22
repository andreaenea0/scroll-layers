# SPDX-License-Identifier: MIT
"""Second-mark controls. No scores or labels enter either request policy."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy import sparse
from .ink_steer import Guide
from .steer_score import score
from .ink_first import panel_cases
from .ink_tiles import readcube
from .ink_panels import record, PANEL, scan


def components(mask, points):
    # Four-neighbour paths of scored sites only. Edges longer than six native
    # voxels cannot carry a path. Unlabelled holes can split a real sheet.
    grid = np.full(mask.shape, -1, dtype=int)
    grid[mask] = np.arange(len(points))
    rows = []
    cols = []
    for axis in (0, 1):
        ids = grid.swapaxes(axis, 0)
        a, b = ids[1:], ids[:-1]
        r, c = np.where((a>=0)&(b>=0))
        i, j = a[r,c], b[r,c]
        ok = np.linalg.norm(points[i]-points[j], axis=1) <= 6.
        rows.extend(i[ok])
        cols.extend(j[ok])
    graph = sparse.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(len(points),)*2)
    return sparse.csgraph.connected_components(graph, directed=False, return_labels=True)[1]


def request(guide, blind):
    original = guide.diff
    if blind:
        guide.diff = np.zeros_like(guide.diff)
    try:
        q, w = guide.choices()
    finally:
        guide.diff = original
    return q[np.argmax(w)] if len(q) else None


def check(raw, start, points, labels, mask):
    j = np.argmin(np.sum((points-127.5)**2, axis=1))
    first = points[j].copy()
    guide = Guide(raw, first)
    asks = [request(guide, b) for b in (False, True)]
    chart = guide.chart
    marks = guide.project(points)
    connected = components(mask, points)
    def answer(query):
        if query is None:
            return None
        d = np.linalg.norm(marks-query, axis=1)*2
        k = d.argmin()
        return int(k) if d[k] <= 8 else None
    pick, control = [answer(q) for q in asks]
    def counts(grid, use=slice(None)):
        c = score(chart, grid, start, points[use], labels[use])
        return c[[1, 2, 4]].tolist()
    record = dict(n=len(points), ink=int(labels.sum()), one=counts(guide.mesh),
                  same_request=bool(asks[0] is not None and np.array_equal(*asks)),
                  raw_sha256=hashlib.sha256(raw).hexdigest())
    def change(tag, k, shift=0., zero=False):
        status, grid = "no_point", guide.mesh
        if k is not None:
            try:
                current = guide.diff
                if zero:
                    guide.diff = np.zeros_like(current)
                grid = guide.apply(points[k]+shift*guide.normal)
                status = "applied"
            except ValueError:
                status = "rejected"
            finally:
                guide.diff = current
        record[tag] = dict(status=status, scores=counts(grid))
        return grid
    value = change("original", pick)
    change("position_only", control)
    change("correction_only", pick, zero=True)
    change("both_zero", control, zero=True)
    change("connected", pick if pick is not None and connected[pick]==connected[j] else None)
    for shift in (-4, -2, 2, 4):
        change("offset_%+d" % shift, pick, shift=shift)
    keep = np.linalg.norm(points-first, axis=1) >= 32
    if pick is not None:
        keep &= np.linalg.norm(points-points[pick], axis=1) >= 32
    record["distant"] = dict(n=int(keep.sum()), one=counts(guide.mesh,keep), guide=counts(value,keep))
    return record


def cases(root, name, vol):
    row = record(root / "panels", name, False)
    positive = row["label"][row["known"]].astype(bool)
    for i, start, ii, points in panel_cases(row):
        mask = np.zeros_like(row["known"], dtype=bool)
        mask.flat[np.flatnonzero(row["known"])[ii]] = True
        yield dict(name=name, tile=i, **check(readcube(vol,start),start,points,positive[ii],mask))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    for name in PANEL:
        record(args.cache / "panels", name, args.fetch)
        vol = scan(args.cache, name, args.fetch)
        for row in cases(args.cache, name, vol):
            print(json.dumps(row,allow_nan=False),flush=True)


if __name__ == "__main__":
    main()
