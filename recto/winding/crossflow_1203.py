# SPDX-License-Identifier: MIT
"""Fixed PHerc. 1203 comparison at ten marks per band, including all unsupported sites."""
import argparse
import json
from pathlib import Path

import cv2
import numpy as np

from recto.winding import folio_transfer as old
from recto.winding import crossflow as method


def errors(ref, grid):
    """Same ordered sub-arc as Folio. A missing edge cannot receive credit."""
    valid = grid[..., 1] >= 0
    if valid.all():
        return old.errors(ref, grid[..., :2], old.PINS, old.PINS)
    result = np.full(valid.shape, np.inf)
    for i, (l, h) in enumerate(zip(old.PINS, old.PINS[1:])):
        span = slice(l + int(i != 0), h + 1)
        for k, row in enumerate(ref):
            ok = valid[k, l:h] & valid[k, l + 1:h + 1]
            if not ok.any():
                continue
            start = grid[k, l:h, :2][ok]
            v = grid[k, l + 1:h + 1, :2][ok] - start
            delta = row[span, None, :2] - start[None]
            u = np.clip((delta * v).sum(-1) / np.maximum((v * v).sum(-1), 1e-6), 0, 1)
            result[k, span] = np.sqrt(((delta - u[..., None] * v) ** 2).sum(-1).min(-1))
    return result


def summarize(e, valid):
    d = e[valid]
    if np.isnan(d).any():
        raise ValueError("Check reference support")
    if np.isfinite(d).all():
        return dict(unmatched=0, **old.summary(e, valid))
    matched = d[np.isfinite(d)]
    return dict(
        n=len(d), unmatched=len(d) - len(matched), hits=[int((d <= t).sum()) for t in (2, 4, 8)],
        matched_mean=float(matched.mean()) if len(matched) else None,
    )


def measure(scan, meshes, lo):
    items = list(old.inputs(meshes, lo))
    marks = [xyz[..., 1] for _, _, _, xyz in items]
    x = old.X[old.PINS]
    z = np.array([lo, lo + old.EDGE])
    grids, info = method.reconstruct(scan, x, z, marks, old.BOX)
    rows = []
    for (name, ref, valid, _), grid, diagnostics in zip(items, grids, info["layers"], strict=True):
        e = errors(ref, grid)
        interior = valid.copy()
        interior[:10] = interior[-10:] = False
        rows.append(dict(
            id=name, start_z=lo, interior=summarize(e, interior), all=summarize(e, valid),
            **diagnostics,
        ))
    return dict(level=lo, rows=rows, order_before_mask=info["order_before_mask"])


def main():
    from recto.winding.ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scan", type=Path)
    p.add_argument("meshes", type=Path)
    args = p.parse_args()
    cv2.setNumThreads(1)
    raw = source(args.scan)
    meshes = {k: old.load(args.meshes / ("auto_grown_" + k)) for k in old.IDS}
    print(json.dumps([measure(raw, meshes, lo) for lo in old.Z0], indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
