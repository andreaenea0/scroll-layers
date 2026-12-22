"""Network evidence on disk: overlapping tiles of the recto crest and of the distance to the recto face."""

from pathlib import Path

import numpy as np


class Field:
    """Tiles are .npz files with origin_zyx, crest (probability * 255) and s_recto ((value - 128) / 25 voxels)."""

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
                crest[here] = np.where(better, f["crest"][rows], crest[here])
                recto[here] = np.where(better, f["s_recto"][rows], recto[here])
            depth[here] = np.maximum(depth[here], mine)
        return crest, recto


def _shape(archive, name):
    """Shape of an array inside an .npz without reading it."""
    with archive.zip.open(name + ".npy") as f:
        version = np.lib.format.read_magic(f)
        read = np.lib.format.read_array_header_1_0 if version == (1, 0) else np.lib.format.read_array_header_2_0
        return np.array(read(f)[0])
