"""Write and read VC3D surfaces."""

import json
from pathlib import Path

import numpy as np
import tifffile


def cells(grid):
    ok = np.isfinite(grid).all(-1)
    ok = ok[:-1, :-1] & ok[1:, :-1] & ok[:-1, 1:] & ok[1:, 1:]
    return ok, [grid[:-1, :-1][ok], grid[1:, :-1][ok], grid[:-1, 1:][ok], grid[1:, 1:][ok]]


def area(grid):
    """Surface area in square voxels, two triangles per cell."""
    _, (a, b, c, d) = cells(grid)
    half = [np.linalg.norm(np.cross(q - p, r - p), axis=1).sum() / 2 for p, q, r in ((a, b, c), (d, b, c))]
    return float(sum(half))


def write(folder, grid, quality, step, **facts):
    """`grid` is z, y, x with NaN outside the sheet. Quality goes to a separate image, 0 to 1."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    ok = np.isfinite(grid).all(-1)
    for i, name in ((2, "x"), (1, "y"), (0, "z")):
        tifffile.imwrite(folder / f"{name}.tif", np.where(ok, grid[..., i], -1).astype(np.float32))
    tifffile.imwrite(folder / "quality.tif", np.where(ok, quality, 0).astype(np.float32))
    points = grid[ok][:, ::-1]
    meta = {
        "uuid": folder.name.removesuffix(".tifxyz"),
        "type": "seg",
        "format": "tifxyz",
        "scale": [1 / step, 1 / step],
        "bbox": [points.min(0).tolist(), points.max(0).tolist()],
        **facts,
    }
    (folder / "meta.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")


def read(folder):
    """Grid in z, y, x with NaN outside the sheet."""
    grid = np.stack([tifffile.imread(Path(folder) / f"{c}.tif") for c in "zyx"], -1).astype(np.float64)
    grid[~(np.isfinite(grid) & (grid > 0)).all(-1)] = np.nan
    return grid


def dense(grid, parts):
    """Points on every cell, `parts` by `parts` by bilinear interpolation."""
    _, (a, b, c, d) = cells(grid)
    t = np.arange(parts) / parts
    return np.concatenate([a * (1 - i) * (1 - j) + b * i * (1 - j) + c * (1 - i) * j + d * i * j for i in t for j in t])
