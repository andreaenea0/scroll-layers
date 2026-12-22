# SPDX-License-Identifier: MIT
"""Open a curved ink view around a single native CT point and export its grid."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import json
from pathlib import Path
import sys
import time

import numpy as np
from scipy import ndimage as ndi

from scroll_layers.scan import NativeScan
from . import ink_focus, patch_reader
from .patch_point import square


class Sampler:
    """Load only CT blocks visited by the fit and the reader. Each is decoded once."""

    def __init__(self, scan, pool, limit=None):
        self.scan, self.pool, self.limit = scan, pool, limit
        self.shape = np.array(scan.shape)
        self.seen = set()
        self.missing = 0
        self.read = lru_cache(maxsize=32)(self.read)

    def prepare(self, lo, size):
        new = [k for k in ink_focus.keys(lo, size) if k not in self.seen]
        self.missing += sum(not self.scan._path(k).is_file() for k in new)
        if self.limit is not None and 2*self.missing > self.limit:
            raise ValueError("CT exceeds --max-mib. Reduce --side or raise the limit")
        list(self.pool.map(self.scan._ensure, new))
        self.seen.update(new)

    def read(self, key):
        data = np.fromfile(self.scan._path(key), dtype=np.uint8)
        return data.reshape((128,)*3)

    def __call__(self, points):
        if not len(points):
            return np.empty(0, "f4")
        if not np.isfinite(points).all():
            raise ValueError("Nonfinite CT query")
        lo = np.floor(points.min(0)).astype(int)
        hi = np.floor(points.max(0)).astype(int) + 2
        if np.any(lo < 0) or np.any(hi > self.shape):
            raise ValueError("Move the focus away from the boundary or reduce --side")
        size = hi - lo
        if np.prod(size) > 16 * 128**3:
            return np.concatenate([self(q) for q in np.array_split(points, 2)])
        self.prepare(lo, size)
        volume = np.empty(tuple(size), dtype="u1")
        for key in ink_focus.keys(lo, size):
            base = 128 * np.array(key)
            a, b = np.maximum(base, lo), np.minimum(base+128, hi)
            dst = tuple(slice(i, j) for i, j in zip(a-lo, b-lo))
            src = tuple(slice(i, j) for i, j in zip(a-base, b-base))
            volume[dst] = self.read(key)[src]
        return ndi.map_coordinates(volume, (points-lo).T, order=1, output="f4")


def loupe(sample, read, point, shape, *, side=448, down_z=-1, inward=True):
    """Native ZYX in. Returns a grid in XYZ and registered views in page order."""
    from . import folio

    if side % 8 or not 64 <= side <= 800:
        raise ValueError("Use a multiple of eight between 64 and 800")
    mark, confidence = square(sample, point, shape, side, down_z, inward)
    value, raw, surface = patch_reader.native(mark, sample, read)
    full = np.asarray(value.shape)
    low = (full-side)//2
    roi = tuple(slice(a, a+side) for a in low)
    basis = np.moveaxis(np.indices((side//4+1,)*2), 0, -1) * 4 - side/2
    xyz = patch_reader.interpolate(surface, basis, full+16)[..., ::-1].copy()
    if not np.isfinite(xyz).all() or np.any(xyz < 0) or np.any(xyz >= np.asarray(shape)[::-1]):
        raise ValueError("Surface outside CT")
    center = np.array(mark["center"])[::-1]
    error = float(np.linalg.norm(xyz[side//8, side//8] - center))
    info = folio.inspect(xyz)
    if info["opposing_triangles"] or info["opposing_neighbors"]:
        raise ValueError("Grid folds, reduce --side and inspect the CT")
    view = patch_reader.positions(np.array([128, 128]), np.array([side, side]))
    ij = np.moveaxis(view + 0.5 * (full - 1), -1, 0)
    small = ndi.map_coordinates(value, ij, order=1)
    info.update(center_interpolation_error=error, local_anisotropy=confidence,
                mark_zyx=mark["center"], down_right_zyx=mark["axes"],
                down_z=down_z, inward=inward, grid_pitch=4, side=side)
    return value[roi], raw[roi], small, xyz, info


def write(folder, uid, result):
    from PIL import Image
    import tifffile
    from . import folio

    value, raw, small, xyz, info = result
    if not np.isfinite(raw).all() or not np.isfinite(value).all() or value.min() < 0 or value.max() > 1:
        raise ValueError("Invalid reader result")
    folder.mkdir(parents=True, exist_ok=False)
    folio.export(folder / "patch.tifxyz", xyz, uid, info)
    tifffile.imwrite(folder / "ink.tif", value.astype("<f4"), metadata=None)
    tifffile.imwrite(folder / "stack.tif", np.moveaxis(raw, -1, 0).astype("<f4"),
                     photometric="minisblack", metadata={"axes": "ZYX"})
    Image.fromarray(np.rint(value*255).astype("u1")).save(folder / "ink.png")
    np.save(folder / "view128.npy", small.astype("<f4"), allow_pickle=False)


def run(args):
    from . import ink_setup

    started = time.monotonic()
    url, uid, pitch, declared = ink_focus.source(args.url)
    xyz, level = ink_focus.focus(args.xyz, args.level, declared)
    center = np.rint(xyz)
    cache, out = args.cache.resolve(), args.output.resolve()
    ct = args.ct_cache.resolve() if args.ct_cache else cache
    if (out.exists() or out.is_relative_to(ct/"volumes") or ct.is_relative_to(out)
            or cache.is_relative_to(out) or args.threads < 1):
        raise ValueError("Use positive threads and a new output folder outside the scan tree")
    scan = NativeScan(url, ct, fetch=args.fetch)
    tree = cache / "villa-reader"
    if not args.fetch and any(not (tree / k).is_file() for k in ink_setup.FILES):
        raise ValueError("Missing Villa reader sources. Use --fetch to fill the cache.")
    ink_setup.install(tree)
    sys.path.insert(0, str(tree.resolve()))
    from .ink_argus import reader

    read = reader(cache / "argus-v3.pth", fetch=args.fetch, threads=args.threads, fp32=args.fp32)
    with ThreadPoolExecutor(scan.workers) as pool:
        sample = Sampler(scan, pool, args.max_mib)
        result = loupe(sample, read, center[::-1], scan.shape, side=args.side,
                       down_z=args.down_z, inward=not args.outward)
    write(out, uid, result)
    needed = sorted(sample.seen)
    base = np.min(needed, axis=0)*128
    end = np.minimum((np.max(needed, axis=0)+1)*128, scan.shape)
    spec = dict(mode="mark", source=url, volume=uid, shape_zyx=list(scan.shape),
                origin_zyx=base.tolist(), size_zyx=(end-base).tolist(), voxel_um=pitch,
                working_level=level, input_xyz=xyz.tolist(), focus_xyz=center.tolist(),
                sheet="patch.tifxyz", blocks=len(needed), new_decoded_mib=2*sample.missing,
                fp32=args.fp32, detector="argus-v3", project=args.project, **result[-1])
    if args.project:
        spec["blocks_sha256"] = ink_focus.materialize(scan, needed, out/"ct.zarr", uid, pitch)
    spec["seconds"] = round(time.monotonic()-started, 2)
    ink_focus.save(out / ("focus.json" if args.project else "loupe.json"), spec)
    print(json.dumps({k: v for k, v in spec.items() if k != "blocks_sha256"}, allow_nan=False))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("url", help="Public CT URL from VC3D")
    p.add_argument("output", type=Path)
    p.add_argument("--xyz", required=True, help="VC3D Focus on one face, e.g. '3584, 4160, 14336'")
    p.add_argument("--level", type=int, help="VC3D working level, default 0")
    p.add_argument("--side", type=int, default=448, help="Square width in native voxels")
    p.add_argument("--down-z", type=int, choices=(-1, 1), default=-1)
    p.add_argument("--outward", action="store_true", help="Flip the assumed face to the outside")
    p.add_argument("--cache", type=Path, default=Path("cache"))
    p.add_argument("--ct-cache", type=Path, help="Separate decoded scan cache")
    p.add_argument("--project", action="store_true", help="Copy visited CT blocks for ink_focus_view")
    p.add_argument("--max-mib", type=int, help="Limit new decoded CT blocks, excluding output")
    p.add_argument("--threads", type=int, default=2)
    p.add_argument("--fp32", action="store_true")
    p.add_argument("--fetch", action="store_true")
    run(p.parse_args(argv))


if __name__ == "__main__":
    main()
