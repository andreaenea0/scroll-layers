# SPDX-License-Identifier: MIT
"""Project a single 145³ CT crop to a small, bounded-slope surface through its center.

No reader, weights, axis annotation or additional CT. Array coordinates are ZYX.
The grid has a four-voxel pitch in the two chosen projection axes.
"""
from pathlib import Path
import argparse
import json
import numpy as np
from scipy import ndimage as ndi
from scipy.fft import dctn, idctn


def orient(raw):
    """Use the dominant local gradient direction for the graph axis."""
    region = raw[65:80, 65:80, 65:80].astype("f")
    d = np.stack(np.gradient(region)).reshape(3, -1)
    w, v = np.linalg.eigh(d @ d.T)
    swap = int(np.argmax(np.abs(v[:, -1])))
    axes = np.arange(3)
    axes[[1, swap]] = axes[[swap, 1]]
    n = v[axes, -1]
    return np.ascontiguousarray(raw.transpose(axes)), axes, -n[::2] / n[1]


def slopes(v):
    """Fit height slopes by minimizing local squared tangential derivatives."""
    a = ndi.gaussian_filter(v, 1.22, output="f")
    g, h, k = (x[::2, ::2, ::2].copy() for x in np.gradient(a))

    def pool(u):
        return ndi.gaussian_filter(u, 5.5)

    dz, dy, dx = pool(g * h), pool(h * h) + 2.0, pool(k * h)
    den = 1 / np.maximum(np.sqrt(dz * dz + dy * dy + dx * dx), 1.0e-8)
    dz, dy, dx = dz * den, dy * den, dx * den
    return np.stack([-p / np.maximum(dy, 0.31) for p in (dz, dx)])


def integrate(y, field):
    """Relax to a common two-dimensional height whose gradients match the CT."""
    z, x = np.indices(y.shape, dtype="f") + 4.0
    freq = 2 - 2 * np.cos(np.arange(len(y), dtype="f") * (np.pi / len(y)))
    d = freq[:, None] + freq[None, :]
    inv = 1 / np.maximum(d + 0.6 * d * d, 1.0e-6)
    inv[0, 0] = 0
    for _ in range(13):
        pos = np.stack([z, y * 0.5, x])
        rhs = np.zeros_like(y)
        for axis, vol in enumerate(field):
            t = ndi.map_coordinates(vol, pos, order=1, mode="nearest")
            # Trapezoidal edge integral at two-voxel steps.
            a, b, c = np.swapaxes(t, axis, 0), np.swapaxes(rhs, axis, 0), np.swapaxes(y, axis, 0)
            dy = np.diff(c, axis=0)
            target = dy + np.clip(a[1:] + a[:-1] - dy, -3.4, 3.4)
            b[1:] += target
            b[:-1] -= target
        value = idctn(dctn(rhs, norm="ortho") * inv, norm="ortho")
        value += 72.0 - value[32, 32]
        y += (value - y) * 0.66
    return y


def refine(v, y):
    """Compare local profiles to the center patch and its signed contrast."""
    a = v[8:137:2, :, 8:137:2].transpose(0, 2, 1).astype("f")
    a = ndi.gaussian_filter1d(a, 1.0, axis=-1)
    g, h = np.gradient(y * 0.5)
    scale = np.sqrt(1 + g * g + h * h).clip(1, 2.1)

    def at(depth):
        i = np.clip(depth.astype(int), 0, a.shape[2] - 2)
        b = np.take_along_axis(a, i[..., None], -1)[..., 0]
        c = np.take_along_axis(a, (i + 1)[..., None], -1)[..., 0]
        return b + (c - b) * np.clip(depth - i, 0, 1)

    profile = np.stack([at(y + t * scale) for t in range(-14, 15)], -1).astype("f")
    r = ndi.gaussian_filter(profile, (3.0, 3.0, 0))[32, 32, 8:-8]
    q = r - r.mean()
    q /= np.maximum(np.linalg.norm(q), 1e-6)
    patch = np.lib.stride_tricks.sliding_window_view(profile, 13, axis=-1)[..., 2:15, :]
    u = patch.mean(-1)
    match = patch @ q / np.sqrt(np.mean((patch - u[..., None]) ** 2, -1) + 25.0) * 0.35
    sign = 1 if r[-4:].mean() > r[:4].mean() else -1
    m = np.arange(-6, 7)
    edge = (profile[..., 14 + m + sign * 2] - profile[..., 14 + m - sign * 4]) / 32.0
    agree = ndi.gaussian_filter(match, (4.0, 4.0, 0.6))
    focus = ndi.gaussian_filter(edge, (4.0, 4.0, 0.6))
    logit = (focus * 0.5 + agree * 0.5) * 3.0 - 0.5 * (m / 2.5) ** 2
    p = np.exp(logit - logit.max(axis=-1, keepdims=True))
    pull = (p @ m) / p.sum(-1)
    f = np.indices(y.shape, dtype="f") - 32
    return y + scale * pull * (1.0 - np.exp(-(f * f).sum(0) / 12))


def bounded(y):
    """Average two slope-limited envelopes, preserving the central height exactly."""

    def lower(q):
        for a in (0, 1):
            t = np.arange(y.shape[a], dtype="f") * 2.22
            if a == 0:
                t = t[:, None]
            q = np.minimum.accumulate(q - t, axis=a) + t
            q = np.flip(np.minimum.accumulate(np.flip(q + t, axis=a), axis=a), axis=a) - t
        return q

    def lim(n):
        return np.abs(np.arange(n, dtype="f") - n // 2) * 2.22

    cone = lim(y.shape[0])[:, None] + lim(y.shape[1])
    q = np.clip(y - 72, -cone, cone)
    return (72 + (lower(q) - lower(-q)) * 0.5).clip(0, 144)


def patch(raw):
    """Local ZYX coordinates on a projected 65×65 grid with two-voxel pitch."""
    if raw.shape != (145,) * 3 or raw.dtype != np.uint8:
        raise ValueError("Expected 145 cubed uint8")
    v, axes, stride = orient(raw)
    a, b = (np.indices((65, 65), dtype="f") - 32) * 2
    y = integrate(72 + a * stride[0] + b * stride[1], slopes(v))
    y = bounded(refine(v, y))
    grid = np.stack([a + 72, y, b + 72], -1)[..., np.argsort(axes)]
    return grid, axes


def extract(volume, xyz):
    if len(volume.shape) != 3 or volume.dtype != np.uint8:
        raise ValueError("Use a uint8 array in ZYX")
    xyz = np.asarray(xyz)
    if xyz.shape != (3,) or not np.isfinite(xyz).all() or not np.all(xyz == np.rint(xyz)):
        raise ValueError("One integer XYZ seed is required")
    center = xyz[::-1].astype(int)
    if (center < 72).any() or (center >= np.asarray(volume.shape) - 72).any():
        raise ValueError("The center needs a margin of 72 voxels on every side")
    raw = np.asarray(volume[tuple(slice(c - 72, c + 73) for c in center)])
    if not np.ptp(raw):
        raise ValueError("No intensity variation")
    pts, axes = patch(raw)
    grid = pts[::2, ::2, ::-1] + (xyz - 72)
    return grid.astype("f"), "zyx"[axes[1]]


def main():
    from . import folio

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scan", type=Path, help="Local uint8 ZYX array, NPY or level-zero Zarr")
    p.add_argument("output", type=Path, help="New TIFXYZ folder")
    start = p.add_mutually_exclusive_group(required=True)
    start.add_argument("--xyz", nargs=3, type=int, metavar=("X", "Y", "Z"))
    start.add_argument("--vc-point", type=Path, help="VC3D export containing one point")
    p.add_argument("--point-scale", type=float, help="Stored units per native voxel for --vc-point")
    p.add_argument("--volume-id")
    a = p.parse_args()
    if a.output.exists():
        p.error("Use a new folder")
    mark = None
    if a.vc_point is not None:
        from .point_io import point_in_scan

        try:
            a.xyz, a.volume_id, mark = point_in_scan(
                a.vc_point, a.scan, a.volume_id, a.point_scale
            )
        except (ValueError, OverflowError) as e:
            p.error(str(e))
    elif a.point_scale is not None:
        p.error("--point-scale applies only to --vc-point")
    if a.scan.suffix == ".npy":
        volume = np.load(a.scan, mmap_mode="r", allow_pickle=False)
    else:
        import zarr

        volume = zarr.open(str(a.scan), mode="r")
        if isinstance(volume, zarr.Group):
            volume = volume["0"]
    grid, depth = extract(volume, a.xyz)
    report = folio.inspect(grid)
    report.update(
        seed_xyz=a.xyz, axis=depth, seed_error=float(np.linalg.norm(grid[16, 16] - a.xyz))
    )
    if mark is not None:
        report["point_import"] = mark
    folio.export(a.output, grid, a.volume_id, report)
    print(json.dumps(report, allow_nan=False))


if __name__ == "__main__":
    main()
