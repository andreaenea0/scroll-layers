"""Extract a connected two-voxel review disk from one XYZ point in a public M7 volume."""

import argparse
import hashlib
import itertools
import json
import re
import uuid
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import tifffile

from recto.flow.volume import TILE, Volumes, decode

from .data import read_xyz, sha
from .disk import grid, predict
from .front import build
from .polar import quads
from .restore import inputs

KEY = re.compile(
    r"(PHerc[A-Za-z0-9]+)/representations/predictions/surfaces/(\d{14})-surface-\d{14}-surface-m7-L0-th[0-9.]+\.zarr/0"
)


def cube(v, seed):
    """Get the M7 cube in native ZYX order, covering the closed XYZ interval seed ± 150."""
    v.shape = tuple(json.loads(v.read("m7", ".zarray"))["shape"])
    v.validate("m7")
    if len(v.shape) != 3 or seed.shape != (3,) or not np.isfinite(seed).all():
        raise ValueError("Check seed or Zarr metadata")
    if np.min(seed) < 150 or np.any(seed + 150 > np.asarray(v.shape[::-1]) - 1):
        raise ValueError("This solver needs 150 voxels on every side of the seed")
    lo = np.floor(seed[::-1] - 150).astype(int)
    hi = np.ceil(seed[::-1] + 150).astype(int) + 1
    result = np.zeros(hi - lo, "u1")
    n = TILE["m7"]
    slabs = [range(a // n, 1 + (b - 1) // n) for a, b in zip(lo, hi)]

    def one(index):
        data = v.read("m7", "/".join(map(str, index)))
        if data is None:
            return
        p = n * np.array(index)
        clip = np.maximum(p, lo)
        end = np.minimum(p + n, hi)

        def at(origin):
            return tuple(map(slice, clip - origin, end - origin))

        result[at(lo)] = decode(data, n)[at(p)]

    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(one, itertools.product(*slabs)))
    return result, lo[::-1]


def export(out, xyz, volume):
    valid = xyz[..., 0] >= 0
    if not quads(valid).any() or not np.isfinite(xyz).all():
        raise ValueError("No complete review cells or invalid coordinates")
    out.mkdir()
    digest = sha(xyz)
    for k, t in enumerate("xyz"):
        tifffile.imwrite(out / (t + ".tif"), xyz[..., k].astype("<f4"), metadata=None)
    bounds = [fn(xyz[valid], axis=0).tolist() for fn in (np.min, np.max)]
    meta = dict(
        format="tifxyz",
        type="seg",
        scale=[0.5, 0.5],
        volume=volume,
        uuid=str(uuid.uuid5(uuid.NAMESPACE_URL, "scroll-layers/" + digest)),
        bbox=bounds,
    )
    (out / "meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    if sha(read_xyz(out)) != digest:
        raise IOError("Round trip failed")
    return digest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--surface", required=True, help="Public M7 key ending in .zarr/0")
    parser.add_argument("--xyz", nargs=3, metavar=("X", "Y", "Z"), type=float, required=True)
    parser.add_argument("--build", action="store_true")
    parser.add_argument(
        "--layers",
        action="store_true",
        help="Sample 17 planes on the disk from the corresponding CT",
    )
    parser.add_argument(
        "--raw", help="Override acquisition's public masked raw CT key ending in .zarr/0"
    )
    inputs(parser)
    args = parser.parse_args()
    if args.raw and not args.layers:
        parser.error("--raw requires --layers")
    match = KEY.fullmatch(args.surface)
    if not match:
        parser.error("Use a level-zero Vesuvius open M7 bucket key")
    if args.out.exists():
        parser.error("Use a new output directory")
    if args.build:
        build()
    v = Volumes(args.fetch or args.offline, online=args.fetch is not None, m7=args.m7)
    v.keys = {"m7": args.surface[:-2]}
    seed = np.array(args.xyz)
    block, origin = cube(v, seed)
    axes, z, ok, tracked, support = predict(block, seed - origin)
    if not ok.any():
        parser.error("No connected patch near seed")
    xyz = grid(seed, axes, z, ok)
    if args.layers:
        from . import disk_ct

        ct = disk_ct.volume(
            match.group(1),
            match.group(2),
            args.fetch or args.offline,
            args.fetch is not None,
            args.raw,
        )
        if ct.shape != v.shape:
            parser.error("Mismatched CT and M7 volumes")
        data = disk_ct.render(ct, xyz, seed, axes)
        if not data[1].any():
            parser.error("No valid CT samples")
    args.out.mkdir(parents=True)
    digest = export(args.out / "review.tifxyz", xyz, match.group(2))
    np.savez_compressed(
        args.out / "support.npz",
        tangent=axes,
        valid=ok,
        trace_code=support,
        trace_distance=np.where(ok, np.abs(z - tracked), np.nan),
    )
    record = dict(
        surface=args.surface,
        seed=seed.tolist(),
        vertices=int(ok.sum()),
        cells=int(quads(ok).sum()),
        m7_sha256=hashlib.sha256(block).hexdigest(),
        xyz_sha256=digest,
        carried_before_integration=int(((support > 1) & ok).sum()),
        trace_disagreement_over_5=int(((abs(z - tracked) > 5) & ok).sum()),
    )
    if args.layers:
        disk_ct.save(args.out, data)
        record.update(valid_pixels=int(data[1].sum()), raw=ct.keys["raw"] + "/0")
    result = json.dumps(record, indent=2, allow_nan=False)
    (args.out / "result.json").write_text(result + "\n")
    print(result)


if __name__ == "__main__":
    main()
