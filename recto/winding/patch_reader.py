# SPDX-License-Identifier: MIT
"""Render one CT patch from a center and two tangent directions, in native ZYX."""

from pathlib import Path
import numpy as np
from scipy import ndimage as ndi

from . import axes_patch


def positions(shape, extent):
    """Pixel centers relative to the center of the marked patch."""
    return ((np.moveaxis(np.indices(shape), 0, -1) + 0.5) / shape - 0.5) * extent


def flat_normal(row, col):
    # In ZYX order, down crossed with right points away from the written side
    # under the display convention of the six test canvases.
    n = np.cross(row, col)
    length = np.linalg.norm(n)
    if not np.isfinite(length) or length < 1e-8:
        raise ValueError("Check tangent directions")
    return -n / length


def frame(mark):
    c = np.asarray(mark["center"], dtype=float)
    a, b = np.asarray(mark["axes"], dtype=float)
    size = np.asarray(mark["size"], dtype=float)
    if c.shape != (3,) or a.shape != (3,) or b.shape != (3,) or size.shape != (2,):
        raise ValueError("Expected one center, two axes and physical dimensions")
    if not np.isfinite([c, a, b]).all() or not np.all((size >= 1) & (size <= 880)):
        raise ValueError("Expected finite coordinates and sides in [1,880] voxels")
    full = 32 * np.ceil((size + 96) / 32).astype(int)
    shape = np.maximum(1, np.rint(size * 128 / size.max()).astype(int))
    return c, a, b, size, full, shape


def grid(mark, sample, method):
    """Return coarse native coordinates covering the viewing context plus an edge margin."""
    c, a, b, size, full, shape = frame(mark)
    if method not in ("plane", "curved", "minus4", "plus4"):
        raise ValueError("Unknown reconstruction")
    shift = {"minus4": -4, "plus4": 4}.get(method, 0)
    args = (c + shift * flat_normal(a, b), a, b, *(full + 16))
    if method == "plane":
        p, d = axes_patch.plane(*args)
    else:
        p, d = axes_patch.patch(sample, *args)
    if not np.isfinite(p).all() or not np.isfinite(d).all():
        raise ValueError("No finite surface")
    return p, -d


def interpolate(a, uv, extent):
    ij = (uv / extent + 0.5) * a.shape[:2] - 0.5
    if np.min(ij) < -1e-5 or (ij > np.array(a.shape[:2]) - 1 + 1e-5).any():
        raise ValueError("Check context")
    ij = np.moveaxis(ij, -1, 0)
    return np.stack([ndi.map_coordinates(v, ij, order=1, mode="nearest")
                     for v in np.moveaxis(a, -1, 0)], -1)


def native(mark, sample, read, method="curved"):
    """Read both directions on the estimated patch. Never see the originating canvas."""
    _, _, _, _, full, _ = frame(mark)
    p, d = grid(mark, sample, method)
    raw = np.empty((*full, 18), dtype="f4")
    offsets = np.arange(8.5, -9, -1)
    uv = positions(full, full)
    for y in range(0, full[0], 80):
        for x in range(0, full[1], 80):
            part = np.s_[y:y+80, x:x+80]
            at = interpolate(p, uv[part], full+16)
            n = interpolate(d, uv[part], full+16)
            n /= np.maximum(1e-12, np.linalg.norm(n, axis=-1, keepdims=True))
            points = at[..., None, :] + offsets[:, None] * n[..., None, :]
            raw[part] = sample(points.reshape(-1, 3)).reshape(*at.shape[:2], 18)
    f = read(np.ascontiguousarray(raw[..., 1:]))
    g = read(np.ascontiguousarray(raw[:, ::-1, 16::-1]))
    value = 0.5 * (f + g[:, ::-1])
    if value.shape != tuple(full) or not np.isfinite(value).all():
        raise ValueError("Check reader output")
    return value, raw, p


def render(mark, sample, read, method="curved"):
    """Read the fixed-size view used for the sign comparisons."""
    _, _, _, size, full, shape = frame(mark)
    value, _, p = native(mark, sample, read, method)
    view = positions(shape, size)
    ij = np.moveaxis(view + 0.5 * (full - 1), -1, 0)
    return ndi.map_coordinates(value, ij, order=1), interpolate(p, view, full+16)


def produce(marks, folder, sample, read, methods):
    """Write private views and native coordinates. Use a new folder for each run."""
    folder = Path(folder)
    folder.mkdir(exist_ok=True, parents=True)
    for i, rec in enumerate(marks):
        for method in methods:
            if method not in ("plane", "curved", "minus4", "plus4"):
                raise ValueError("Check method")
            path = folder / f"{i:02d}-{method}.npz"
            if path.exists():
                continue
            failed = False
            try:
                score, p = render(rec, sample, read, method)
            except (ValueError, FloatingPointError, np.linalg.LinAlgError) as err:
                print(i, method, "failed", err, flush=True)
                shape = frame(rec)[-1]
                score = np.zeros(shape, dtype="f4")
                p = np.full((*shape, 3), np.nan)
                failed = True
            tmp = path.with_suffix(".wip")
            with tmp.open("wb") as stream:
                np.savez(stream, score=score, zyx=p.astype("f4"), failed=failed)
            tmp.replace(path)
        print(i, len(marks), flush=True)
