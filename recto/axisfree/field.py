"""Network evidence on disk: overlapping tiles of the recto crest and of the distance to the recto face."""

import warnings
from pathlib import Path

import numpy as np


class Field:
    """Tiles are .npz files with origin_zyx, crest (probability * 255) and s_recto ((value - 128) / 25 voxels).

    An optional array ct4 holds the CT averaged over 4 x 4 x 4 voxels, from the same origin. Tiles from a coarser level
    of the scan say so in `scale`, the side of their voxels in level-zero voxels. The solver works in voxels of the
    tiles; everything written goes through `level_zero`.
    """

    def __init__(self, paths):
        self.tiles, scales, unknown = [], set(), []
        for path in sorted(map(Path, paths)):
            with np.load(path) as f:
                low = f["origin_zyx"].astype(int)
                if "scale" not in f:
                    unknown.append(path.name)
                scales.add(float(f["scale"]) if "scale" in f else 1.0)
                self.tiles.append((path, low, low + _shape(f, "crest")))
        if not self.tiles:
            raise ValueError("No field tiles")
        if len(scales) > 1:
            raise ValueError(f"Tiles from different levels of the scan: voxel sides {sorted(scales)}")
        if unknown:
            warnings.warn(f"{len(unknown)} tiles do not say their scale, so level zero is assumed", stacklevel=2)
        self.scale = scales.pop()
        self.low = np.min([t[1] for t in self.tiles], 0)
        self.high = np.max([t[2] for t in self.tiles], 0)

    def level_zero(self, points):
        """Positions in voxels of the full scan. A plain product, as in VC3D and the spiral fit, without half voxels."""
        return np.asarray(points) * self.scale

    def tile_voxels(self, points):
        """The way back from `level_zero`."""
        return np.asarray(points) / self.scale

    def read(self, z0, z1):
        """Both volumes for z0 <= z < z1 over the y, x extent of the tiles there, and their origin.
        Where tiles overlap, the tile whose border is farther away wins."""
        tiles = [t for t in self.tiles if t[1][0] < z1 and z0 < t[2][0]]
        if not tiles:
            return None
        origin = np.array([z0, *np.min([t[1][1:] for t in tiles], 0)])
        shape = (z1 - z0, *(np.max([t[2][1:] for t in tiles], 0) - origin[1:]))
        crest, recto = np.zeros(shape, np.uint8), np.full(shape, 128, np.uint8)
        readers = [
            [_slices(path, name, max(z0 - low[0], 0)) for name in ("crest", "s_recto")] for path, low, _ in tiles
        ]
        for z in range(z0, z1):
            depth = np.zeros(shape[1:], np.int32)
            for (_, low, high), pair in zip(tiles, readers):
                if not low[0] <= z < high[0]:
                    continue
                here = tuple(slice(p, q) for p, q in zip(low[1:] - origin[1:], high[1:] - origin[1:]))
                rows, cols = (np.minimum(np.arange(n), np.arange(n)[::-1]) + 1 for n in (high - low)[1:])
                mine = np.minimum(np.minimum.outer(rows, cols), min(z - low[0], high[0] - 1 - z) + 1)
                better = mine > depth[here]
                for out, reader in zip((crest, recto), pair):
                    np.copyto(out[z - z0][here], next(reader), where=better)
                np.copyto(depth[here], mine, where=better, casting="unsafe")
        return crest, recto, origin

    def without_ct(self):
        """Names of the tiles that hold no ct4."""
        names = []
        for path, _, _ in self.tiles:
            with np.load(path) as f:
                if "ct4" not in f:
                    names.append(path.name)
        return names

    def brightness(self, points):
        """CT at every point and the level between air and papyrus (Otsu). None if a tile has no ct4, or if there is no air:
        the darker part must be on average at most 0.7 times as bright as the rest (0.4 to 0.5 on real scans)."""
        value, count = np.full(len(points), np.nan), np.zeros(256)
        for path, low, high in self.tiles:
            with np.load(path) as f:
                if "ct4" not in f:
                    return None
                ct = f["ct4"]
            count += np.bincount(ct.ravel(), minlength=256)
            here = ((points >= low) & (points < high)).all(1)
            cell = np.minimum(((points[here] - low) // 4).astype(int), np.array(ct.shape) - 1)
            value[here] = ct[tuple(cell.T)]
        count[0] = 0  # outside the scan
        level = np.arange(256)
        below, mass = np.cumsum(count), np.cumsum(count * level)
        both = below * (below[-1] - below)
        if not both.any():
            return None
        split = (mass[-1] * below - mass * below[-1]) ** 2 / np.maximum(both, 1)
        air = int(split.argmax())
        if mass[air] * (below[-1] - below[air]) > 0.7 * (mass[-1] - mass[air]) * below[air]:
            return None
        return value, air

    def in_air(self, sheets):
        """Which sheets lie in air on average, and the CT level used. None if that cannot be told."""
        light = self.brightness(sheets.patches.point)
        if light is None:
            return None
        value, air = light
        known = np.isfinite(value)  # a patch at the corner of a missing tile can lie outside every tile
        label, weight = sheets.label[known], sheets.patches.size[known]
        count = sheets.label.max() + 1
        total, seen = np.bincount(label, weight * value[known], count), np.bincount(label, weight, count)
        return (seen > 0) & (total <= air * seen), air


def _header(f):
    version = np.lib.format.read_magic(f)
    read = np.lib.format.read_array_header_1_0 if version == (1, 0) else np.lib.format.read_array_header_2_0
    shape, fortran, dtype = read(f)
    if fortran or dtype != np.uint8:
        raise ValueError(f"Expected uint8 arrays in C order, got {dtype}")
    return shape


def _shape(archive, name):
    """Shape of an array inside an .npz without reading it."""
    with archive.zip.open(name + ".npy") as f:
        return np.array(_header(f))


def _slices(path, name, start):
    """Slices of an array inside an .npz from z = start on, one by one."""
    with np.load(path) as archive, archive.zip.open(name + ".npy") as f:
        nz, ny, nx = _header(f)
        for _ in range(start):
            f.read(ny * nx)
        for _ in range(start, nz):
            yield np.frombuffer(f.read(ny * nx), np.uint8).reshape(ny, nx)
