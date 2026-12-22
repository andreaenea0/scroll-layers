# SPDX-License-Identifier: MIT
"""Reproduce the older VC3D surface sampling convention on an interior TIFXYZ crop.

Scale 1, step 1, linear interpolation, native coordinates. Defaults correspond
to 28 slices with --flip-normals. Uses the original CT, never an ink map.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
from itertools import product
import json
from pathlib import Path
import numpy as np
from scipy import ndimage as ndi
import tifffile


def mesh(source):
    metadata = json.loads((source / "meta.json").read_bytes())
    scale = np.array(metadata["scale"], dtype="f")
    if (
        scale.shape != (2,)
        or not np.isfinite(scale).all()
        or not (scale > 0).all()
        or scale[0] != scale[1]
    ):
        raise ValueError("Check square TIFXYZ scale")
    if (source / "mask.tif").exists():
        raise ValueError("Apply the segment mask to a copy of the XYZ arrays first")
    a = np.stack([tifffile.imread(source / (c + ".tif")) for c in "xyz"], -1).astype("f")
    if a.ndim != 3 or min(a.shape[:2]) < 5:
        raise ValueError("Invalid TIFXYZ map")
    return a, scale[0]


def surface(xyz, scale, y, x, h, w, *, allow_holes=False):
    """Bilinear position and a unit normal at the nearest grid knot."""
    if min(x, y) < 0 or min(h, w) < 1:
        raise ValueError("Invalid crop")
    yy, xx = np.indices((h, w), dtype="f")
    row = (yy + y + np.float32(0.5)) / np.float32(1.0 / scale)
    col = (xx + x + np.float32(0.5)) / np.float32(1.0 / scale)
    i, j = row.astype(int), col.astype(int)
    a, b = np.rint(row).astype(int), np.rint(col).astype(int)
    ok = (
        (i + 1 < len(xyz))
        & (j + 1 < xyz.shape[1])
        & (a >= 1)
        & (b >= 1)
        & (a + 1 < len(xyz))
        & (b + 1 < xyz.shape[1])
    )
    if not ok.all():
        if not allow_holes:
            raise ValueError("Move the crop inside the mesh, including normal neighbors")
        for idx in (i, j, a, b):
            idx[~ok] = 1
    u, v = (row - i).astype("f")[..., None], (col - j).astype("f")[..., None]
    p, q, r, s = xyz[i, j], xyz[i, j + 1], xyz[i + 1, j], xyz[i + 1, j + 1]
    left, right, up, down = xyz[a, b - 1], xyz[a, b + 1], xyz[a - 1, b], xyz[a + 1, b]
    for knot in (p, q, r, s, left, right, up, down):
        ok &= np.all((knot >= 0) & np.isfinite(knot), axis=-1)
    if not allow_holes and not ok.all():
        raise ValueError("This interior crop includes an invalid knot")
    pts = ((1 - v) * p + v * q) * (1 - u) + ((1 - v) * r + v * s) * u
    n = np.cross(right - left, down - up)
    mag = np.linalg.norm(n, axis=-1, keepdims=True)
    if allow_holes:
        ok &= (mag[..., 0] > 1.0e-6) & np.isfinite(mag[..., 0]) & np.isfinite(pts).all(-1)
        return pts, np.divide(n, mag, where=ok[..., None], out=np.zeros_like(n)), ok
    if not (mag > 1.0e-6).all():
        raise ValueError("Degenerate surface normal")
    return pts, n / mag


class Source:
    """Read either cached public CT or a local 128-cubed Zarr v2 native array."""

    def __init__(self, source, cache=None, fetch=False, workers=4):
        from scroll_layers.scan import NativeScan, layout, decode

        self.workers = workers
        self.hashes = {}
        self.decode = decode
        if str(source).startswith("https://"):
            if cache is None:
                raise ValueError("Provide --cache for a Vesuvius URL")
            self.scan = NativeScan(source, cache, fetch=fetch, workers=workers)
            self.shape = self.scan.shape
        else:
            if fetch:
                raise ValueError("Remove --fetch with local arrays")
            self.scan = None
            self.path = Path(source)
            if (self.path / "0/.zarray").is_file():
                self.path /= "0"
            header = json.loads((self.path / ".zarray").read_bytes())
            self.sep = header.get("dimension_separator", ".")
            if self.sep not in ("/", "."):
                raise ValueError("Unexpected dimension separator")
            header["dimension_separator"] = "/"
            self.shape, self.compressed = layout(json.dumps(header))

    def block(self, key):
        if self.scan is not None:
            self.scan._ensure(key)
            buf = self.scan._path(key).read_bytes()
        else:
            path = self.path / self.sep.join(map(str, key))
            if not path.is_file():
                raise FileNotFoundError(f"Missing native block {key}")
            buf = path.read_bytes()
            if self.compressed:
                buf = self.decode(buf)
        if len(buf) != 128**3:
            raise IOError(f"Incomplete block {key}")
        self.hashes["/".join(map(str, key))] = hashlib.sha256(buf).hexdigest()
        return np.frombuffer(buf, dtype="u1").reshape((128,) * 3)

    def cut(self, points, normals, depth):
        bound = np.abs(normals) * np.float32((depth - 1) / 2)
        lo = np.floor((points - bound).min((0, 1))).astype(int)
        hi = np.floor((points + bound).max((0, 1))).astype(int) + 2
        if (lo < 0).any() or (hi > self.shape).any():
            raise ValueError("Outside CT")
        if np.prod(hi - lo) > 96 * 1024**2:
            raise ValueError("Use a smaller tile")
        keys = list(product(*(range(a // 128, (b - 1) // 128 + 1) for a, b in zip(lo, hi))))
        raw = np.empty(hi - lo, dtype="u1")

        def copy(key):
            block = self.block(key)
            origin = 128 * np.asarray(key)
            a, b = np.maximum(origin, lo), np.minimum(origin + 128, hi)

            def sl(c):
                return tuple(slice(x, y) for x, y in zip(a - c, b - c))

            raw[sl(lo)] = block[sl(origin)]

        with ThreadPoolExecutor(self.workers) as pool:
            list(pool.map(copy, keys))
        return raw, lo


def render(source, xyz, scale, y, x, h, w, depth=28, flip=True):
    """ZYX uint8. Offset zero is the midpoint between two planes at even depth."""
    if not 1 <= depth <= 128 or max(h, w) > 256:
        raise ValueError("Check tile and depth")
    p, n = surface(xyz, scale, y, x, h, w)
    return sample(source, p, n, depth, flip)


def sample(source, p, n, depth, flip):
    p, n = p[..., ::-1], n[..., ::-1]
    h, w = p.shape[:2]
    raw, origin = source.cut(p, n, depth)
    image = np.empty((depth, h, w), "u1")
    for k in range(depth):
        d = np.float32((k - (depth - 1) / 2) * (-1 if flip else 1))
        q = p + d * n
        value = ndi.map_coordinates(
            raw, np.moveaxis(q - origin, -1, 0), order=1, output="f", mode="constant", cval=np.nan
        )
        if not np.isfinite(value).all():
            raise ValueError("Incomplete trilinear support")
        image[k] = value.astype("u1")
    return image


def write(source, segment, output, crop, depth, flip):
    """Tile to disk and publish the completed file only after all tiles pass."""
    x, y, width, height = crop
    if output.suffix != ".npy" or min(x, y) < 0 or min(width, height) < 1 or not 1 <= depth <= 128:
        raise ValueError("Check output, crop and depth")
    info = output.with_suffix(".json")
    partial = output.with_suffix(".partial")
    if any(p.exists() for p in (output, info, partial)):
        raise FileExistsError(output)
    a, scale = mesh(segment)
    arr = np.lib.format.open_memmap(partial, mode="w+", dtype="u1", shape=(depth, height, width))
    for j in range(0, height, 128):
        for i in range(0, width, 128):
            h, w = min(height - j, 128), min(width - i, 128)
            arr[:, j : j + h, i : i + w] = render(source, a, scale, y + j, x + i, h, w, depth, flip)
    arr.flush()
    del arr
    with partial.open("rb") as f:
        sha = hashlib.file_digest(f, "sha256").hexdigest()
    stats = dict(
        sha256=sha,
        ct_sha256=source.hashes,
        crop_xywh=crop,
        slices=depth,
        flip_normals=flip,
        scale=float(scale),
        xyz_sha256=hashlib.sha256(a.tobytes()).hexdigest(),
    )
    with info.open("x") as f:
        json.dump(stats, f, indent=2, sort_keys=True)
    partial.replace(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("volume", help="Local level 0 or public Vesuvius group")
    parser.add_argument("segment", type=Path)
    parser.add_argument("output", type=Path, help="New ZYX .npy")
    parser.add_argument("--crop", type=int, nargs=4, required=True, metavar=("X", "Y", "WIDTH", "HEIGHT"))
    parser.add_argument("--depth", type=int, default=28)
    parser.add_argument("--no-flip", action="store_true")
    parser.add_argument("--cache", type=Path)
    parser.add_argument("--fetch", action="store_true")
    a = parser.parse_args()
    src = Source(a.volume, a.cache, a.fetch)
    write(src, a.segment, a.output, a.crop, a.depth, not a.no_flip)


if __name__ == "__main__":
    main()
