"""Sample 18 aligned CT planes on a TIFXYZ for both reading directions."""

import argparse
from pathlib import Path
import json
import numpy as np
from scipy import ndimage as ndi
import tifffile


def unit(q):
    return q / np.maximum(np.linalg.norm(q, axis=-1, keepdims=True), 1.0e-12)


class Patch:
    """HercuLabels canvas convention. Pixel (i,j) maps to (i*sy,j*sx) on the mesh."""

    def __init__(self, path, center):
        meta = json.loads((path / "meta.json").read_bytes())
        sx, sy = meta["scale"]
        if not (0 < sx <= 1 and 0 < sy <= 1):
            raise ValueError("Check scale")
        self.sy, self.sx = sy, sx
        self.xyz = np.stack([tifffile.imread(path / (k + ".tif")) for k in "xyz"], -1).astype("f8")
        valid = np.isfinite(self.xyz).all(-1) & (self.xyz >= 0).all(-1)
        if valid.ndim != 2 or min(valid.shape) < 2:
            raise ValueError("Expected 2D coordinate images")
        n = unit(np.cross(np.gradient(self.xyz, axis=1), np.gradient(self.xyz, axis=0)))
        self.mask = ndi.binary_erosion(valid, ndi.generate_binary_structure(2, 1), border_value=1)
        self.mask &= np.linalg.norm(n, axis=-1) > 0.5
        if not self.mask.any():
            raise ValueError("No valid normals")
        outward = np.sum((self.xyz[:, :, :2] - np.array(center)) * n[:, :, :2], axis=2) > 0
        self.reverse = bool(outward[self.mask].mean() < 0.5)
        self.agreement = float(np.mean(outward[self.mask] != self.reverse))
        self.n = -n if self.reverse else n
        self.shape = tuple(
            (np.floor((np.array(valid.shape) - 1) / [sy, sx] + 1.0e-8).astype(int) + 1).tolist()
        )

    def xyz_at(self, yx):
        v = np.asarray(yx, dtype="f8") * np.array([self.sy, self.sx])
        coords = np.moveaxis(v, -1, 0)
        return np.stack(
            [
                ndi.map_coordinates(p, coords, order=1, mode="nearest")
                for p in np.moveaxis(self.xyz, -1, 0)
            ],
            -1,
        )

    def geometry(self, window):
        i, j, h, w = window
        y = np.arange(i, i + h) * self.sy
        x = np.arange(j, j + w) * self.sx
        y0 = np.minimum(np.floor(y).astype(int), self.mask.shape[0] - 2)[:, None]
        x0 = np.minimum(np.floor(x).astype(int), self.mask.shape[1] - 2)[None, :]
        ok = (
            self.mask[y0, x0]
            & self.mask[y0 + 1, x0]
            & self.mask[y0, x0 + 1]
            & self.mask[y0 + 1, x0 + 1]
        )
        if not ok.any():
            return None
        a, b = np.where(ok)
        r, c = y0[a, 0], x0[0, b]
        t = (y[a] - r)[:, None]
        u = (x[b] - c)[:, None]

        def eval_at(im):
            return (1 - t) * ((1 - u) * im[r, c] + u * im[r, c + 1]) + t * (
                (1 - u) * im[r + 1, c] + u * im[r + 1, c + 1]
            )

        pt = eval_at(self.xyz)
        return (a, b), pt, unit(eval_at(self.n))

    def windows(self, size=96):
        h, w = self.shape
        for i in range(0, h, size):
            for j in range(0, w, size):
                yield (i, j, min(size, h - i), min(size, w - j))


def span(x, n):
    radius = 8.5 * np.abs(n)
    start = np.floor((x - radius).min(0)).astype(int)
    end = np.floor((x + radius).max(0)).astype(int) + 2
    if np.max(end - start) > 384:
        raise ValueError("Surface jumps in one window")
    return start[::-1], end[::-1]


def cells(lo, hi):
    a = lo // 128
    b = (hi + 127) // 128
    for ix in np.ndindex(tuple(b - a)):
        yield tuple((a + ix).tolist())


def sample(g, scan):
    ij, x, n = g
    lo, hi = span(x, n)
    if np.any(lo < 0) or np.any(hi > scan.shape):
        raise ValueError("CT margin too small")
    vol = np.asarray(scan[tuple(map(slice, lo, hi))])
    if vol.dtype != np.uint8 or vol.shape != tuple(hi - lo):
        raise ValueError("Expected uint8 ZYX")
    offsets = np.arange(8.5, -9, -1)
    q = (x - lo[::-1])[:, None] + n[:, None] * offsets[None, :, None]
    return ij, ndi.map_coordinates(vol, q[:, :, ::-1].transpose(2, 0, 1), order=1)


def order(patch):
    records = []
    for win in patch.windows():
        g = patch.geometry(win)
        if g is not None:
            _, x, n = g
            lo, hi = span(x, n)
            iz, iy, ix = (lo + hi) // 256
            k = sum(
                ((int(a) >> b) & 1) << (3 * b + j)
                for j, a in enumerate((ix, iy, iz))
                for b in range(16)
            )
            records.append((k, win, list(cells(lo, hi))))
    return [(win, keys) for _, win, keys in sorted(records)]


def render(patch, scan, path):
    """Render a fresh NPY of shape H,W,18. The first offset is +8.5 outward."""
    jobs = order(patch)
    if path.exists():
        raise FileExistsError(path)
    out = np.lib.format.open_memmap(path, mode="w+", dtype=np.uint8, shape=(*patch.shape, 18))
    for window, keys in jobs:
        i, j, h, w = window
        (y, x), data = sample(patch.geometry(window), scan)
        out[i + y, j + x] = data
    out.flush()


def main():
    from .ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scan", type=Path)
    p.add_argument("surface", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--axis-xy", nargs=2, type=float)
    args = p.parse_args()
    ct = source(args.scan)
    center = args.axis_xy or [x * 0.5 for x in ct.shape[:0:-1]]
    item = Patch(args.surface, center)
    print(
        "image", item.shape, "outward agreement", item.agreement, "flip", item.reverse, flush=True
    )
    render(item, ct, args.output)


if __name__ == "__main__":
    main()
