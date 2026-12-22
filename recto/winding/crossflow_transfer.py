# SPDX-License-Identifier: MIT
"""Same PHerc. 1203 volume, four named meshes without a full eligible Folio band."""
import argparse
import json
from pathlib import Path

import cv2
import numpy as np

from recto.winding import folio, folio_transfer as old
from recto.winding import crossflow as method
from recto.winding import crossflow_1203 as trial

XY_START = (2560, 3072, 3584)
PINS = np.arange(0, 129, 32)
IDS = old.IDS[6:]


def cases(meshes, lo, x0):
    z = np.arange(lo, lo + old.EDGE + 1, 4)
    x = np.arange(x0, x0 + 513, 4)
    xx, zz = np.meshgrid(x, z)
    for k in IDS:
        y = old.intersect(meshes[k], x, z)
        valid = (y >= old.BOX[1] + 24) & (y <= old.BOX[3] - 24)
        if not valid[[0, -1]][:, PINS].all() or valid.mean() < 0.70:
            continue
        ref = np.stack([xx, y, zz], -1)
        yield k, ref, valid, ref[[0, -1]][:, PINS]


def distances(ref, grid):
    live = grid[..., 1] >= 0
    if live.all():
        return old.errors(ref, grid[..., :2], PINS, PINS)
    d = np.full(live.shape, np.inf)
    for i, (l, h) in enumerate(zip(PINS, PINS[1:])):
        span = slice(l + int(i != 0), h + 1)
        for k, row in enumerate(ref):
            ok = live[k, l:h] & live[k, l + 1:h + 1]
            if ok.any():
                start = grid[k, l:h, :2][ok]
                v = grid[k, l + 1:h + 1, :2][ok] - start
                delta = row[span, None, :2] - start[None]
                t = np.clip((delta * v).sum(-1) / np.maximum((v * v).sum(-1), 1e-6), 0, 1)
                d[k, span] = np.sqrt(((delta - t[..., None] * v) ** 2).sum(-1).min(-1))
    return d


def compare(raw, meshes, lo):
    tensor = None
    for x0 in XY_START:
        items = list(cases(meshes, lo, x0))
        if not items:
            continue
        x = x0 + 4 * PINS
        z = np.array([lo, lo + old.EDGE])
        marks = [xyz[..., 1] for _, _, _, xyz in items]
        grids, info = method.reconstruct(raw, x, z, marks, old.BOX)
        for item, grid, stats in zip(items, grids, info["layers"], strict=True):
            tag, ref, valid, xyz = item
            scan, init, pins, _ = folio.initialize(raw, xyz, old.BOX)
            if tensor is None:
                tensor = folio.field(scan)
            q, _ = folio.fit(scan, init, pins, tensor)
            err_1 = old.errors(ref, q + scan.lo, PINS, pins)
            err_2 = distances(ref, grid)
            keep = valid.copy()
            keep[:10] = keep[-10:] = False
            yield dict(
                id=tag, start_z=lo, start_x=x0,
                folio=trial.summarize(err_1, keep), crossflow=trial.summarize(err_2, keep),
                folio_grid=folio.inspect(folio.global_grid(scan, q)), crossflow_grid=stats,
            )


def main():
    from recto.winding.ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scan", type=Path)
    p.add_argument("meshes", type=Path)
    a = p.parse_args()
    cv2.setNumThreads(1)
    raw = source(a.scan)
    meshes = {k: old.load(a.meshes / ("auto_grown_" + k)) for k in IDS}
    results = [r for lo in old.Z0 for r in compare(raw, meshes, lo)]
    print(json.dumps(results, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
