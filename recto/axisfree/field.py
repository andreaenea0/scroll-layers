"""Network evidence on disk: overlapping tiles of the recto crest and of the distance to the recto face."""

from pathlib import Path

import numpy as np


class Field:
    """Tiles are .npz files with origin_zyx, crest (probability * 255) and s_recto ((value - 128) / 25 voxels).

    An optional array ct4 holds the CT averaged over 4 x 4 x 4 voxels, from the same origin.
    """

    def __init__(self, paths):
        self.tiles = []
        for path in sorted(map(Path, paths)):
            with np.load(path) as f:
                low = f["origin_zyx"].astype(int)
                self.tiles.append((path, low, low + _shape(f, "crest")))
        if not self.tiles:
            raise ValueError("No field tiles")
        self.low = np.min([t[1] for t in self.tiles], 0)
        self.high = np.max([t[2] for t in self.tiles], 0)

    def read(self, z0, z1):
        """Both volumes for z0 <= z < z1 over the whole y, x extent. Where tiles overlap, the tile
        whose border is farther away wins."""
        shape = (z1 - z0, *(self.high - self.low)[1:])
        crest, recto = np.zeros(shape, np.uint8), np.full(shape, 128, np.uint8)
        depth = np.zeros(shape, np.int16)
        for path, low, high in self.tiles:
            a, b = max(z0, low[0]), min(z1, high[0])
            if a >= b:
                continue
            here = (
                slice(a - z0, b - z0),
                *(slice(p, q) for p, q in zip(low[1:] - self.low[1:], high[1:] - self.low[1:])),
            )
            rows = slice(a - low[0], b - low[0])
            inside = [np.minimum(np.arange(n), np.arange(n)[::-1]) + 1 for n in high - low]
            mine = np.minimum(np.minimum.outer(inside[0][rows], inside[1])[:, :, None], inside[2]).astype(np.int16)
            better = mine > depth[here]
            with np.load(path) as f:
                for out, name in ((crest, "crest"), (recto, "s_recto")):
                    np.copyto(out[here], _slices(f, name, rows.start, rows.stop), where=better)
            depth[here] = np.maximum(depth[here], mine)
        return crest, recto

    def brightness(self, points):
        """CT at every point and the level between air and papyrus (Otsu), or None if a tile has no ct4."""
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
        with np.errstate(divide="ignore", invalid="ignore"):
            split = (mass[-1] * below - mass * below[-1]) ** 2 / (below * (below[-1] - below))
        return value, int(np.nanargmax(split))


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


def _slices(archive, name, start, stop):
    """Slices start <= z < stop of an array inside an .npz, without holding the rest in memory."""
    with archive.zip.open(name + ".npy") as f:
        _, ny, nx = _header(f)
        for _ in range(start):
            f.read(ny * nx)
        return np.frombuffer(f.read((stop - start) * ny * nx), np.uint8).reshape(-1, ny, nx)
