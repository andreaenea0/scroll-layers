"""Mark where surfaces have evidence of their own: python -m recto.axisfree.support SURFACES TILE.npz [TILE.npz ...]

Writes support.tif into every *.tifxyz of the folder SURFACES: distance from the vertex to the nearest
crest voxel at or above --level, 0 to 4 voxels of the tiles, and -1 where there is none within 4 voxels or no vertex. The coordinates are not
touched. It looks only at the coordinates, so it treats the output of every tracer alike."""

import argparse
from pathlib import Path

import numpy as np
import tifffile

from .field import Field
from .tifxyz import read

REACH, SLAB = 4, 192


def _ball():
    r = np.arange(-REACH, REACH + 1)
    at = np.stack(np.meshgrid(r, r, r, indexing="ij"), -1).reshape(-1, 3)
    far = np.linalg.norm(at, axis=1)
    order = np.argsort(far, kind="stable")
    return at[order][far[order] <= REACH], far[order][far[order] <= REACH]


def distances(field, points, level=0.4):
    """Distance from every point (z, y, x) to the nearest crest voxel within REACH, -1 beyond."""
    out = np.full(len(points), -1.0, np.float32)
    voxel = np.rint(points).astype(np.int64)
    for z0 in range(field.low[0], field.high[0], SLAB):
        todo = np.flatnonzero((voxel[:, 0] >= z0) & (voxel[:, 0] < z0 + SLAB))
        volumes = field.read(z0 - REACH, z0 + SLAB + REACH) if len(todo) else None
        if volumes is None:
            continue
        crest, _, origin = volumes
        for offset, far in zip(*_ball()):
            at = voxel[todo] + offset - origin
            inside = ((at >= 0) & (at < crest.shape)).all(1)
            hit = np.zeros(len(todo), bool)
            hit[inside] = crest[tuple(at[inside].T)] >= level * 255
            out[todo[hit]] = far
            todo = todo[~hit]
    return out


def main():
    a = argparse.ArgumentParser(prog="python -m recto.axisfree.support", description=__doc__)
    a.add_argument("surfaces", type=Path)
    a.add_argument("tiles", nargs="+")
    a.add_argument("--level", type=float, default=0.4)
    a = a.parse_args()
    folders = sorted(a.surfaces.glob("*.tifxyz"))
    if not folders:
        raise SystemExit(f"No .tifxyz in {a.surfaces}")
    grids = [read(f) for f in folders]
    known = [np.isfinite(g).all(-1) for g in grids]
    field = Field(a.tiles)
    points = field.tile_voxels(np.concatenate([g[k] for g, k in zip(grids, known)]))
    found = distances(field, points, a.level)
    for folder, k, part in zip(folders, known, np.split(found, np.cumsum([k.sum() for k in known])[:-1])):
        image = np.full(k.shape, -1, np.float32)
        image[k] = part
        tifffile.imwrite(folder / "support.tif", image)
    print(
        f"{len(folders)} surfaces, {len(found)} vertices, {(found < 0).mean():.1%} without a crest within {REACH} voxels"
    )


if __name__ == "__main__":
    main()
