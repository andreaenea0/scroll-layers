# SPDX-License-Identifier: MIT
"""Trace XZ height fields by integrating local CT slopes in two orders."""
import argparse
import json
import uuid
from pathlib import Path

import cv2
import numpy as np
import tifffile
from scipy import ndimage as ndi
from scipy.interpolate import CubicSpline

from recto.winding import folio, strata


def lines(values, knots, count):
    """Piecewise linear interpolation along the last axis, always including both ends."""
    k = np.arange(count)
    i = np.clip(np.searchsorted(knots, k, side="right") - 1, 0, len(knots) - 2)
    a = ((k - knots[i]) / (knots[i + 1] - knots[i])).astype("f")
    return values[..., i] * (1 - a) + values[..., i + 1] * a


def across(derivative, knots, values):
    """Integrate at four-voxel pitch and spread each closure error over its own span."""
    result = np.empty_like(derivative)
    result[..., 0] = 0
    np.cumsum(2 * (derivative[..., 1:] + derivative[..., :-1]), -1, out=result[..., 1:])
    residual = values - result[..., knots]
    return result + lines(residual, knots, result.shape[-1])


def along(derivative, knots, values):
    return across(derivative.swapaxes(1, 2), knots, values.swapaxes(1, 2)).swapaxes(1, 2)


def sample(profile, local_y):
    t = np.clip(local_y / 4 - 0.5, 0, profile.shape[-1] - 1)
    i = np.minimum(t.astype(int), profile.shape[-1] - 2)
    offset = np.arange(profile.size // profile.shape[-1]).reshape(profile.shape[:2])
    j = offset * profile.shape[-1] + i
    a = np.take(profile, j)
    b = np.take(profile, j + 1)
    return a + (t - i).astype("f") * (b - a)


def profiles(window, x, z):
    """Estimate slopes by local regression of the CT normal on its Y component."""
    field = folio.field(window)

    def smooth(k):
        return ndi.gaussian_filter(field[..., k].astype("f") - 127, 4, mode="nearest")

    yy = np.maximum(smooth(1), 0.8)
    i = (z - window.start) // 4
    j, h = (x[[0, -1]] - window.lo[0]) // 4
    if i.min() < 1 or i.max() >= yy.shape[0] or j < 1 or h >= yy.shape[2]:
        raise ValueError("Leave a four-voxel margin at both ends of each axis")
    result = []
    for k in (5, 3):
        value = np.clip(-smooth(k) / yy, -2.2, 2.2)
        out = np.empty((len(z), len(x), yy.shape[1]), "f")
        for r, u in enumerate(i):
            # Input tensors represent cell centers. The requested XZ sites
            # lie half a cell to either side of two adjacent centers.
            block = value[u - 1:u + 1, :, j - 1:h] + value[u - 1:u + 1, :, j:h + 1]
            out[r] = (block.sum(0) * 0.25).T
        result.append(out)
    return result


def estimate(profiles_zyx, iy, iz, ix, marks, *, rounds=24):
    """A fixed-point solve. Every available mark participates in both integration orders."""
    vz, vx = profiles_zyx
    nz, nx = vz.shape[:2]
    targets = np.asarray(marks, dtype="f")
    corners = targets[:, [0, -1]][:, :, [0, -1]]
    base = lines(corners, ix[[0, -1]], nx)
    patch = lines(base.swapaxes(1, 2), iz[[0, -1]], nz).swapaxes(1, 2)
    missing = ~np.isfinite(targets)
    complete = np.where(missing, patch[:, iz][:, :, ix], targets)
    upper = CubicSpline(ix, complete, axis=2)(np.arange(nx))
    y = lines(upper.swapaxes(1, 2), iz, nz).swapaxes(1, 2).astype("f")
    for _ in range(rounds):
        dz = sample(vz, y - iy) * np.float32(0.875)
        dx = sample(vx, y - iy) * np.float32(0.875)
        on_rows = across(dx[:, iz], ix, complete)
        on_cols = along(dz[:, :, ix], iz, complete)
        xz = along(dz, iz, on_rows)
        zx = across(dx, ix, on_cols)
        update = 0.5 * (xz + zx)
        y += 0.6 * np.clip(update - y, -36, 36)
    y[:, iz[:, None], ix] = complete
    return y


def reconstruct(source, x, z, marks, box):
    strata.validate(x, z, marks)
    if (x[0] - box[0]) % 4 or z[0] % 4:
        raise ValueError("Use Z divisible by four and X aligned to the left of the CT box")
    axis_x = np.arange(x[0], x[-1] + 1, 4, dtype=int)
    axis_z = np.arange(z[0], z[-1] + 1, 4, dtype=int)
    ix = ((x - x[0]) // 4).astype(int)
    iz = ((z - z[0]) // 4).astype(int)
    xy = np.concatenate([
        np.stack([np.broadcast_to(x, r.shape), r], -1)[np.isfinite(r)] for r in marks
    ])
    window = folio.Window(source, xy[None], axis_z, box)
    slopes = profiles(window, axis_x, axis_z)
    out = estimate(slopes, window.lo[1], iz, ix, marks)
    grids = np.empty((*out.shape, 3), "f")
    grids[..., 0] = axis_x
    grids[..., 1] = out
    grids[..., 2] = axis_z[:, None]
    order = strata.compare_order(grids, iz, ix)
    layers = []
    for grid, row in zip(grids, marks):
        error = abs(grid[iz][:, ix, 1] - row)
        y = grid[..., 1]
        valid = (y >= box[1] + 4) & (y <= box[3] - 4)
        quads = valid[1:, 1:] & valid[1:, :-1] & valid[:-1, 1:] & valid[:-1, :-1]
        keep = np.zeros_like(valid)
        for i in range(2):
            for j in range(2):
                keep[i:i + len(quads), j:j + quads.shape[1]] |= quads
        if not keep.any() or not keep[iz][:, ix][np.isfinite(row)].all():
            raise ValueError("A mark lacks connected support. Enlarge the CT box or split the fit")
        layers.append(dict(
            marks=int(np.isfinite(row).sum()), maximum_mark_error=float(np.nanmax(error)),
            omitted_vertices=int(np.sum(~keep)), supported_quads=int(quads.sum()),
            components=int(ndi.label(quads)[1]), before_mask=folio.inspect(grid),
        ))
        grid[~keep] = -1
    return grids, dict(layers=layers, order_before_mask=order)


def export(path, grid, volume):
    valid = grid[..., 1] >= 0
    bounds = [fn(grid[valid], axis=0).tolist() for fn in (np.min, np.max)]
    meta = dict(format="tifxyz", type="seg", scale=[0.25, 0.25], uuid=str(uuid.uuid4()), bbox=bounds)
    if volume:
        meta["volume"] = volume
        meta["coordinates"] = dict(volume_uuid=str(volume), scale_factor=1.0)
    path.mkdir(parents=True, exist_ok=False)
    for k, c in enumerate("xyz"):
        tifffile.imwrite(path / (c + ".tif"), grid[..., k].astype("<f4"), metadata=None)
    (path / "meta.json").write_text(json.dumps(meta, indent=2, allow_nan=False) + "\n")


def main():
    from recto.winding.ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scan", type=Path)
    p.add_argument("marks", type=Path, help="X,Z,Y1[,Y2,...] CSV as in Strata")
    p.add_argument("out", type=Path)
    p.add_argument("--xy-box", type=int, nargs=4, required=True, metavar=("X0", "Y0", "X1", "Y1"))
    p.add_argument("--volume-id")
    a = p.parse_args()
    cv2.setNumThreads(1)
    if a.out.exists() or a.out.resolve().is_relative_to(a.scan.resolve()):
        p.error("Use a new folder outside the scan")
    x, z, rows = strata.read_marks(a.marks)
    grids, report = reconstruct(source(a.scan), x, z, rows, a.xy_box)
    a.out.mkdir(parents=True, exist_ok=False)
    for i, grid in enumerate(grids, 1):
        export(a.out / f"sheet-{i:02}.tifxyz", grid, a.volume_id)
    payload = json.dumps(report, indent=2, allow_nan=False)
    (a.out / "report.json").write_text(payload + "\n")
    print(payload)


if __name__ == "__main__":
    main()
