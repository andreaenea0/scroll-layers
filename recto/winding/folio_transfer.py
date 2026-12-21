"""Transfer the paired contour fit to fixed XZ rays on public PHerc. 1203 meshes."""

import argparse
import json
from pathlib import Path
import cv2
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.spatial import cKDTree
import tifffile

from . import folio

IDS = (
    "20250923163217042",
    "20250923163219195",
    "20250923163223390",
    "20250923163227956",
    "20250923163230146",
    "20250923163231537",
    "20250923164615417",
    "20250930104534929",
    "20251005230830030",
    "20251005230830031",
)
Z0 = (6400, 6848, 7296)
EDGE = 416
X = np.arange(2560, 4097, 4)
PINS = np.arange(0, len(X), 96)
BOX = (2432, 4096, 4224, 4864)


def load(path):
    return np.stack([tifffile.imread(path / (c + ".tif")) for c in "xyz"], -1).astype(float)


def cross(a, b):
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


def intersect(q, x, z):
    """Piecewise linear mesh with a top-left to bottom-right diagonal."""
    gx, gz = np.meshgrid(x, z)
    rays = np.column_stack([gx.ravel(), gz.ravel()])
    tree = cKDTree(rays)
    lo = np.full(len(rays), np.inf)
    hi = np.full(len(rays), -np.inf)
    quad = np.stack([q[:-1, :-1], q[:-1, 1:], q[1:, 1:], q[1:, :-1]], 2)
    quad = quad[np.isfinite(quad).all((2, 3)) & (quad >= 0).all((2, 3))]
    for indices in [(0, 1, 2), (0, 2, 3)]:
        geom = quad[:, indices]
        proj = geom[..., ::2]
        center = proj.mean(1)
        radius = np.linalg.norm(proj - center[:, None, :], axis=2).max(1)
        pts = tree.query_ball_point(center, radius + 1.0e-5)
        sizes = np.array([len(row) for row in pts], int)
        if not sizes.sum():
            continue
        ids = np.concatenate(pts).astype(int)
        a, b, c = np.repeat(geom, sizes, axis=0).transpose(1, 0, 2)
        u = b[:, ::2] - a[:, ::2]
        v = c[:, ::2] - a[:, ::2]
        area = cross(u, v)
        w = rays[ids] - a[:, ::2]
        with np.errstate(divide="ignore", invalid="ignore"):
            f = cross(w, v) / area
            g = cross(u, w) / area
            h = a[:, 1] + (b[:, 1] - a[:, 1]) * f + (c[:, 1] - a[:, 1]) * g
        valid = (abs(area) > 1.0e-5) & (f >= -1.0e-7) & (g >= -1.0e-7) & (f + g <= 1 + 1.0e-7)
        np.minimum.at(lo, ids[valid], h[valid])
        np.maximum.at(hi, ids[valid], h[valid])
    return np.where((hi >= lo) & (hi - lo < 0.001), lo, np.nan).reshape(gx.shape)


def inputs(meshes, lo):
    zs = np.arange(lo, lo + EDGE + 1, 4)
    for ident, mesh in meshes.items():
        y = intersect(mesh, X, zs)
        valid = (y >= BOX[1] + 24) & (y <= BOX[3] - 24)
        if not valid[[0, -1]][:, PINS].all() or valid.mean() < 0.70:
            continue
        g = np.stack([np.broadcast_to(X, y.shape), y, np.broadcast_to(zs[:, None], y.shape)], -1)
        yield ident, g, valid, g[[0, -1]][:, PINS]


def spline(points, pins, n):
    first, last = [CubicSpline(pins, row, axis=0)(np.arange(pins[-1] + 1)) for row in points]
    t = np.linspace(0, 1, n)[:, None, None]
    return (first + (last - first) * t).astype("f")


def distance(q, p):
    """Distance from each XY reference to its corresponding ordered sub-arc."""
    a = p[:-1]
    u = p[1:] - a
    vec = q[:, None, :] - a[None]
    frac = np.clip((vec * u).sum(-1) / np.maximum((u * u).sum(-1), 1.0e-6), 0.0, 1.0)
    return np.sqrt(np.min(((vec - frac[..., None] * u) ** 2).sum(-1), axis=1))


def errors(ref, points, knots, pins):
    dist = np.full(ref.shape[:2], np.nan)
    for i, (l, h) in enumerate(zip(knots, knots[1:])):
        start, stop = pins[i : i + 2]
        ix = slice(l + int(i != 0), h + 1)
        for k, r in enumerate(ref):
            dist[k, ix] = distance(r[ix, :2], points[k, start : stop + 1, :2])
    return dist


def summary(d, use):
    val = d[use]
    if not np.isfinite(val).all():
        raise ValueError("Nonfinite error on an eligible position")
    return dict(
        n=len(val),
        hits=[int((val <= t).sum()) for t in (2, 4, 8)],
        mae=float(val.mean()),
        p95=float(np.percentile(val, 95)),
    )


def measure(scan, ref, valid, g, pins, result):
    points = ref[[0, -1]][:, PINS, :2]
    control = spline(points, pins, len(ref))
    keep = valid.copy()
    keep[:10] = keep[-10:] = False
    ans = {}
    for name, q in [("cubic", control), ("loft", g + scan.lo), ("folio", result + scan.lo)]:
        e = errors(ref, q, PINS, pins)
        geom = folio.inspect(folio.global_grid(scan, q - scan.lo))
        ans[name] = dict(interior=summary(e, keep), all=summary(e, valid), grid=geom)
    return ans


def compare(source, meshes, levels=Z0):
    for lo in levels:
        vol = None
        for ident, ref, valid, xyz in inputs(meshes, lo):
            scan, g, pins, misses = folio.initialize(source, xyz, BOX)
            if vol is None:
                vol = folio.field(scan)
            q, sign = folio.fit(scan, g, pins, vol)
            ans = measure(scan, ref, valid, g, pins, q)
            yield dict(
                id=ident,
                start_z=lo,
                edge_side=sign,
                review_intervals=int((misses.max(0) > 26).sum()),
                results=ans,
            )
        del vol


def main():
    from .ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scan", type=Path)
    p.add_argument("meshes", type=Path, help="Local copy of PHerc1203/segments/raw")
    args = p.parse_args()
    cv2.setNumThreads(1)
    meshes = {i: load(args.meshes / ("auto_grown_" + i)) for i in IDS}
    for result in compare(source(args.scan), meshes):
        print(json.dumps(result, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
