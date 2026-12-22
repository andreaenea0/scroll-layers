# SPDX-License-Identifier: MIT
"""Compare winding constraints on the same PHerc. 211 development strip as Geodesic."""
import argparse
import json
from pathlib import Path
import cv2
import numpy as np
import tifffile

from . import carry, carry_211, folio, folio_211 as f, folio_inputs as data, geodesic, geodesic_211, turn

CENTER = np.array([3400.0, 3660.0])
RADII = (158, 1120)
NAMES = ("free", "pitch", "ten")


def angles(xy):
    x, y = (xy - CENTER).T
    return np.unwrap(np.arctan2(y, x))


def correspondence(r, q):
    """Match at the same Z, limiting unwrapped azimuth to a quarter turn."""
    r, q = r[:, :2].astype(float), q[:, :2].astype(float)
    ref = angles(r)
    a = angles(q)
    a += 2 * np.pi * np.rint((ref[0] - a[0]) / (2 * np.pi))
    mid = 0.5 * (a[:-1] + a[1:])
    origin = q[:-1]
    vec = np.diff(q, axis=0)
    length = np.maximum(1e-12, (vec * vec).sum(1))
    u, d = np.empty(len(r)), np.empty(len(r))
    # Restrict the search to angular bins, then enforce the exact cutoff per point.
    for i in range(0, len(r), 96):
        sel = slice(i, i + 96)
        low, high = ref[sel].min() - np.pi / 2, ref[sel].max() + np.pi / 2
        k = np.flatnonzero((mid >= low) & (mid <= high))
        delta = r[sel, None] - origin[k]
        pos = np.clip((delta * vec[k]).sum(-1) / length[k], 0, 1)
        error = ((delta - vec[k] * pos[..., None]) ** 2).sum(-1)
        error[abs(ref[sel, None] - mid[k]) > np.pi / 2] = np.inf
        if not len(k) or not np.isfinite(error).any(1).all():
            raise ValueError("Missing sector in reconstruction")
        j = np.argmin(error, axis=1)
        rows = np.arange(len(j))
        d[sel] = np.sqrt(error[rows, j])
        u[sel] = k[j] + pos[rows, j]
    return u, d


def compare(ref, grid, info):
    valid = np.isfinite(ref).all(-1)
    u = np.full(valid.shape, np.nan)
    d = u.copy()
    for i, ok in enumerate(valid):
        u[i, ok], d[i, ok] = correspondence(ref[i, ok], grid[i])
    dz = abs(f.ZS - f.ZS[52])[:, None]
    summary = dict(
        grid=folio.inspect(grid),
        all=f.folio_transfer.summary(d, valid),
        far=f.folio_transfer.summary(d, valid & (dz >= 40)),
        edge=f.folio_transfer.summary(d, valid & (dz >= 160)),
        guide=f.folio_transfer.summary(d, valid & (dz == 0)),
        mark_error=info["max_mark_error"],
        **carry.check_rows(grid),
    )
    for k in ("low_separation", "high_separation", "order_warnings", "inferred_radii"):
        if k in info:
            summary[k] = info[k]
    return summary, u, d


def geometry(scan, xy):
    row = 52
    w = folio.Window(scan, xy[None], f.ZS, f.BOX)
    vel = carry.motion(w)
    charts = geodesic.field(w, vel, row)
    for name, pitch in (("free", 0), ("pitch", 20)):
        grid, info = turn.fit(w, vel, charts, row, xy[[0, -1]], CENTER, RADII, pitch)
        yield name, grid, info
    first, knots = geodesic.connect(charts, xy - w.lo)
    grid, info = geodesic.finish(w, vel, xy, row, first, knots)
    yield "ten", grid, info


def main():
    from .ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path, help="Local directory prepared by folio_inputs")
    p.add_argument("output", type=Path, help="New output directory")
    p.add_argument("--weights", type=Path, help="Optional pinned Argus v3 weights")
    args = p.parse_args()
    cv2.setNumThreads(1)
    if args.output.exists():
        p.error("Use a new folder")
    data.prepare(args.folder)
    scan = source(args.folder / "local.zarr")
    seg = args.folder / "segment"
    mesh = np.stack(
        [f.checked(seg / data.GRID / (c + ".tif"), h) for c, h in zip("xyz", f.MESH_HASH)], -1
    )
    args.output.mkdir(parents=True, exist_ok=False)
    xy = f.section(mesh, f.ZS[52], geodesic_211.COLS)[:, :2]
    marks = np.column_stack([xy[[0, -1]], np.full(2, f.ZS[52])])
    np.savetxt(args.output / "ends.csv", marks, delimiter=",")
    for name, grid, info in geometry(scan, xy):
        folio.export(args.output / (name + ".tifxyz"), grid, "20250821151803", info)
    ref = np.stack([f.section(mesh, z, f.COLS) for z in f.ZS])
    if args.weights:
        from .ink_argus import reader

        net = reader(args.weights, threads=1)
        images = {
            k: f.checked(seg / "ink-detection" / (f.PREFIX + suffix + ".tif"), h)
            for k, (suffix, h) in f.SCORES.items()
        }
    for name in NAMES:
        dest = args.output / (name + ".tifxyz")
        grid = np.stack([tifffile.imread(dest / (c + ".tif")) for c in "xyz"], -1)
        info = json.loads((dest / "trace.json").read_bytes())
        result, u, d = compare(ref, grid, info)
        if args.weights:
            result.update(carry_211.assess_ink(scan, grid, ref, u, d, images, net))
        print(json.dumps(dict(method=name, **result), allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
