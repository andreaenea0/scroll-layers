"""Fit an ordered set of XZ height fields with one CT-derived depth coordinate."""

import argparse
import json
from itertools import combinations
from pathlib import Path
import cv2
import numpy as np
from scipy import ndimage as ndi

from . import folio
from .ink_field import cosine_field


def normal_field(window):
    """Estimate a shared normal on an eight-voxel lattice in ZYX order."""
    v = folio.field(window)
    z, y, x, c = v.shape
    pooled = v.reshape(z // 2, 2, y // 2, 2, x // 2, 2, c).mean((1, 3, 5), dtype="f")
    del v
    pooled = (pooled - 127) / 125
    for i in range(6):
        pooled[..., i] = ndi.gaussian_filter(pooled[..., i], 1.4, mode="nearest")
    xx, yy, zz, xy, xz, yz = np.moveaxis(pooled, -1, 0)
    v = pooled[..., [5, 1, 3]]
    for _ in range(2):
        dz, dy, dx = np.moveaxis(folio.unit(v), -1, 0)
        v = np.stack(
            [xz * dx + yz * dy + zz * dz, xy * dx + yy * dy + yz * dz, xx * dx + xy * dy + xz * dz],
            -1,
        )
        v *= np.where(v[..., 1:2] < 0, -1.0, 1.0)
    mag = np.sqrt(np.sum(v * v, -1))
    u = v / np.maximum(mag, 0.001)[..., None]
    w = np.clip(mag / 0.22, 0, 1) * np.clip((xx + yy + zz) * 2.7, 0, 1)
    u *= w[..., None]
    u[..., 1] += 1 - w
    u[..., 1] /= 0.92
    return folio.unit(u)


def integrate(u):
    """Free-boundary cosine solve alternating with bounded normal stretch."""
    w = np.ones(u.shape[:3], dtype="f")
    keep = w
    for j in range(1, 15):
        phi = cosine_field(u * w[..., None], 0.065)
        if j == 14:
            break
        scale = np.zeros_like(w)
        for k in range(3):
            scale += np.gradient(phi, axis=k) * u[..., k]
        pred = np.clip(0.035 + 0.965 * scale, 0.24, 2.7)
        w = pred + min(0.88, (j - 1) / (j + 2)) * (pred - keep)
        keep = pred
    return phi


def monotone(q, step):
    """Center the upper and lower monotone envelopes after subtracting a ramp."""
    ramp = np.arange(q.shape[2], dtype="f") * step
    t = q - ramp
    a = np.maximum.accumulate(t, axis=2)
    b = np.minimum.accumulate(t[:, :, ::-1], axis=2)[:, :, ::-1]
    return ramp + 0.5 * (a + b)


def interpolate(v, iz, ix, shape):
    """Bilinear extension. The same convex weights apply to every sheet."""
    x = np.arange(shape[1])
    z = np.arange(shape[0])
    rows = np.stack([np.interp(x, ix, r) for r in v])
    return np.stack([np.interp(z, iz, r) for r in rows.T], 1)


def inverse(prof, y, level):
    idx = np.sum(prof < level[..., None], axis=-1)
    i = np.clip(idx - 1, 0, len(y) - 2)
    a = np.take_along_axis(prof, i[..., None], axis=2)[..., 0]
    b = np.take_along_axis(prof, (i + 1)[..., None], axis=2)[..., 0]
    return y[i] + (y[i + 1] - y[i]) * np.clip((level - a) / (b - a), 0, 1)


def validate(x, z, rows):
    for axis in (x, z):
        if (
            len(axis) < 2
            or not np.isfinite(axis).all()
            or np.any(axis != np.floor(axis))
            or np.any(axis < 0)
            or np.any(np.diff(axis) <= 0)
            or np.any(np.diff(axis) % 4)
        ):
            raise ValueError(
                "Use increasing integer X and Z sites at multiples of four voxels from the first site"
            )
    if len(rows) < 1:
        raise ValueError("Expected at least one layer")
    for a in rows:
        if (
            a.shape != (len(z), len(x))
            or np.isinf(a).any()
            or not np.isfinite(a[[0, -1]][:, [0, -1]]).all()
        ):
            raise ValueError(
                "Each layer needs the same rectangular grid with at least four corner marks"
            )


class Chart:
    def __init__(self, source, x, z, rows, box):
        validate(x, z, rows)
        self.x = np.arange(x[0], x[-1] + 1, 4, dtype=int)
        self.z = np.arange(z[0], z[-1] + 1, 4, dtype=int)
        self.ix = ((x - x[0]) // 4).astype(int)
        self.iz = ((z - z[0]) // 4).astype(int)
        xy = np.concatenate(
            [np.stack([np.broadcast_to(x, r.shape), r], -1)[np.isfinite(r)] for r in rows], axis=0
        )
        if (z[-1] - z[0]) % 8 or z[0] % 4 or (box[2] - box[0]) % 8 or (box[3] - box[1]) % 8:
            raise ValueError("Use initial Z divisible by 4 and scan extents divisible by 8")
        window = folio.Window(source, xy[None], self.z, box)
        phi = integrate(normal_field(window))
        a = (self.x - window.lo[0] - 4) / 8
        b = (self.z - window.start - 4) / 8
        zz, xx, yy = np.meshgrid(b, a, np.arange(phi.shape[1]), indexing="ij")
        q = ndi.map_coordinates(phi, [zz, yy, xx], order=1, mode="nearest")
        self.profile = monotone(q, 0.25)
        self.y = window.lo[1] + np.arange(phi.shape[1]) * 8 + 4

    def fit(self, marks):
        """Map marks into the shared depth field and interpolate before inversion."""
        t = self.profile[self.iz][:, self.ix]
        depths = np.empty_like(marks, dtype=float)
        for i, j in np.ndindex(*depths.shape):
            depths[i, j] = np.interp(marks[i, j], self.y, t[i, j])
        c = [0, -1]
        plane = interpolate(depths[c][:, c], self.iz[c], self.ix[c], self.profile.shape[:2])
        depths = np.where(np.isfinite(marks), depths, plane[self.iz][:, self.ix])
        target = interpolate(depths, self.iz, self.ix, self.profile.shape[:2])
        out = inverse(self.profile, self.y, target)
        grid = np.empty((*out.shape, 3), dtype="f")
        grid[..., 0] = self.x
        grid[..., 1] = out
        grid[..., 2] = self.z[:, None]
        return grid


def compare_order(grids, iz, ix):
    """Report each conflict. An order certificate is local to these graph outputs."""
    out = []
    for a, b in combinations(range(len(grids)), 2):
        delta = grids[b][..., 1] - grids[a][..., 1]
        marks = delta[iz][:, ix]
        sign = 1 if (marks > 0).all() else (-1 if (marks < 0).all() else 0)
        out.append(
            dict(
                first=a + 1,
                second=b + 1,
                order_at_sites=int(sign),
                strict=bool(sign and np.all(sign * delta > 0)),
                minimum_gap=float(delta.min()),
                maximum_gap=float(delta.max()),
                within_four=int(np.count_nonzero(np.abs(delta) <= 4)),
            )
        )
    return out


def reconstruct(source, x, z, marks, box):
    chart = Chart(source, x, z, marks, box)
    grids = [chart.fit(r) for r in marks]
    report = dict(layers=[], order=compare_order(grids, chart.iz, chart.ix))
    for r, g in zip(marks, grids, strict=True):
        err = np.abs(g[chart.iz][:, chart.ix, 1] - r)
        report["layers"].append(
            dict(
                marks=int(np.isfinite(r).sum()),
                maximum_mark_error=float(np.nanmax(err)),
                grid=folio.inspect(g),
            )
        )
    return grids, report


def read_marks(path):
    """Rows are x,z,y1[,y2,...]. Blank Y values use the four-corner depth plane."""
    data = np.genfromtxt(path, delimiter=",", ndmin=2)
    if data.shape[1] < 3 or not np.isfinite(data[:, :2]).all():
        raise ValueError("Expected one X,Z site and one or more Y columns per row")
    x, z = (np.unique(v) for v in data[:, :2].T)
    if len(x) * len(z) != len(data) or len(np.unique(data[:, :2], axis=0)) != len(data):
        raise ValueError("Use a rectangular grid of unique X,Z rows")
    order = np.lexsort((data[:, 0], data[:, 1]))
    rows = [r.reshape(len(z), len(x)) for r in data[order, 2:].T]
    return x, z, rows


def main():
    from .ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scan", type=Path)
    p.add_argument("marks", type=Path, help="Rectangular X,Z,Y1[,Y2,...] CSV without header")
    p.add_argument("output", type=Path)
    p.add_argument("--xy-box", type=int, nargs=4, required=True, metavar=("X0", "Y0", "X1", "Y1"))
    p.add_argument("--volume-id")
    args = p.parse_args()
    if args.output.exists():
        p.error("Use a new output directory")
    cv2.setNumThreads(1)
    x, z, rows = read_marks(args.marks)
    grids, report = reconstruct(source(args.scan), x, z, rows, args.xy_box)
    args.output.mkdir(parents=True, exist_ok=False)
    for i, grid in enumerate(grids, 1):
        info = {"layer": i, **report["layers"][i - 1]}
        folio.export(args.output / f"candidate-{i:02}.tifxyz", grid, args.volume_id, info)
    result = json.dumps(report, indent=2, allow_nan=False)
    (args.output / "order.json").write_text(result + "\n")
    print(result)
    if any(not entry["strict"] for entry in report["order"]):
        print("Review required. At least one pair has no consistent strict order.")


if __name__ == "__main__":
    main()
