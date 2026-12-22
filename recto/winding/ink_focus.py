# SPDX-License-Identifier: MIT
"""Open a small native CT region from the VC3D volume URL and a Focus or point collection."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
from itertools import product
import json
from pathlib import Path
import re
import sys
import time

import numpy as np

from scroll_layers.scan import NativeScan
from scroll_layers.volume import _HOST, _SCAN

from . import ink_tie


def source(text):
    """Recognize the public bucket only. Keep the acquisition identity and level explicit."""
    value = text.strip()
    suffix = re.search(r"#vc-base-scale=([0-9]+)$", value)
    if suffix:
        value = value[:suffix.start()]
    prefix = "s3://vesuvius-challenge-open-data/"
    if value.startswith(prefix):
        value = f"https://{_HOST}/" + value[len(prefix):]
    m = _SCAN.fullmatch(value)
    if m is None or ".." in m[2]:
        raise ValueError("Paste the public CT .zarr URL from VC3D, without a query string")
    info = re.fullmatch(r"(\d{14})-([0-9]+(?:\.[0-9]+)?)um-[a-zA-Z0-9._-]+\.zarr", m[2])
    if not info or not 0 < float(info[2]) < np.inf:
        raise ValueError("Expected the native scan ID and voxel pitch in the CT URL")
    level = int(suffix[1]) if suffix else None
    if level is not None and not 0 <= level <= 12:
        raise ValueError("Check VC3D working level")
    return f"https://{_HOST}/{m[1]}/volumes/{m[2]}", info[1], float(info[2]), level


def focus(text, level, declared):
    values = text.strip().split(",")
    if len(values) != 3 or any(not v.strip() for v in values):
        raise ValueError("Use Copy coordinates in VC3D, e.g. '3584, 4160, 14336'")
    if level is not None and declared is not None and level != declared:
        raise ValueError("The URL and --level disagree")
    lev = level if level is not None else (declared or 0)
    if not 0 <= lev <= 12:
        raise ValueError("Check the working level")
    xyz = np.array([float(v) for v in values]) * (2**lev)
    if not np.isfinite(xyz).all() or np.any(xyz < 0):
        raise ValueError("Invalid Focus point")
    return xyz, lev


def crop(shape, xyz, aligned=False):
    """A full 256 cube. Optionally snap its origin to minimize block fetches."""
    pos, shape = np.asarray(xyz)[::-1], np.asarray(shape)
    if (pos.shape != (3,) or not np.isfinite(pos).all() or np.any(pos < 0)
            or np.any(pos >= shape) or np.any(shape < 256)):
        raise ValueError("The point must lie in a scan at least 256 along each axis")
    low = np.floor(pos).astype(int) - 128
    if aligned:
        low = 128 * ((low + 64) // 128)
        low = low.clip(0, 128 * ((shape - 256) // 128))
    else:
        low = low.clip(0, shape - 256)
    if np.any(pos < low) or np.any(pos >= low + 256):
        raise ValueError("Point in partial edge block. Omit --aligned")
    return low


def keys(start, size):
    return list(product(*(range(int(a // 128), int((b - 1) // 128) + 1)
                          for a, b in zip(start, start + size, strict=True))))


def plan(scan, args, uid, declared):
    shape = np.asarray(scan.shape)
    if args.collection is not None:
        if args.on_sheet or args.aligned or args.level is not None:
            raise ValueError("Collections use stored coordinates. Omit --aligned, --on-sheet and --level")
        pts, _ = ink_tie.collection(args.collection, scan.path.parent, uid, args.point_scale)
        start, counts = ink_tie.cover(shape, pts[:, ::-1], args.margin)
        size = 256 + 192 * (counts - 1)
        spec = dict(mode="collection", marks=len(pts), tiles=int(counts.prod()))
    else:
        if args.slope or args.point_scale is not None:
            raise ValueError("Use --slope and --point-scale with --collection")
        pt, level = focus(args.xyz, args.level, declared)
        if args.on_sheet:
            if args.aligned or np.any(pt != np.rint(pt)):
                raise ValueError("Point Patch needs an integer native mark and no --aligned")
            if np.any(pt < 72) or np.any(pt[::-1] >= shape - 72):
                raise ValueError("The mark needs 72 voxels on every side")
            start = pt[::-1].astype(int) - 72
            size = np.full(3, 145)
        else:
            start = crop(shape, pt, args.aligned)
            size = np.full(3, 256)
        spec = dict(mode="mark" if args.on_sheet else "focus", focus_xyz=pt.tolist(),
                    working_level=level, tiles=1)
    if spec["mode"] == "focus":
        spec.update(detector="reader-v3" if args.reader_v3 else "argus-v3",
                    direction="face" if args.face else "both")
    elif args.fp32 or args.reader_v3 or args.face:
        raise ValueError("--fp32, --reader-v3 and --face apply only to the automatic ink search")
    needed = keys(start, size)
    missing = sum(not scan._path(k).is_file() for k in needed)
    spec.update(volume=uid, shape_zyx=shape.tolist(), origin_zyx=start.tolist(),
                size_zyx=size.tolist(), blocks=len(needed), missing=missing,
                new_decoded_mib=2*missing, output_ct_mib=2*len(needed),
                maximum_ct_bytes=missing*(128**3 + (16 if scan.compressed else 0)))
    return spec, needed


def save(path, data):
    with path.open("x") as f:
        json.dump(data, f, indent=2, allow_nan=False)
        f.write("\n")


def materialize(scan, needed, where, uid, pitch):
    """A separate sparse local Zarr in the native frame. No links to cache files."""
    with ThreadPoolExecutor(scan.workers) as pool:
        list(pool.map(scan._ensure, needed))
    shape = list(scan.shape)
    where.mkdir()
    level = where / "0"
    level.mkdir()
    save(where / ".zgroup", dict(zarr_format=2))
    save(level / ".zarray", dict(zarr_format=2, shape=shape, chunks=[128]*3, dtype="|u1",
                                 fill_value=0, order="C", filters=None, compressor=None,
                                 dimension_separator="/"))
    save(where / "meta.json",
         dict(uuid=uid, name="Partial CT " + uid, type="vol", format="zarr", width=shape[2],
              height=shape[1], slices=shape[0], voxelsize=pitch, min=0, max=255))
    hashes = {}
    for key in needed:
        data = scan._path(key).read_bytes()
        if len(data) != 128**3:
            raise ValueError(f"Bad CT block {key}")
        name = "/".join(map(str, key))
        path = level / name
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as f:
            f.write(data)
        hashes[name] = hashlib.sha256(data).hexdigest()
    save(where / ".zattrs", dict(scroll_layers=dict(
        partial=True, outside="unfetched blocks read as zero", source=scan.base,
        blocks_sha256=hashes)))
    return hashes


def predict(cache, output, scan, spec, args):
    from . import ink_setup, ink_hunt, ink_volume, ink_overlay
    from .ink_cube import InkCube
    from .ink_region import source as array

    start = np.asarray(spec["origin_zyx"])
    raw = np.ascontiguousarray(array(output / "ct.zarr")[
        tuple(slice(i, i + 256) for i in start)])
    if raw.shape != (256,)*3 or raw.min() == raw.max():
        raise ValueError("Move the Focus onto papyrus")
    tree = cache / "villa-reader"
    if not args.fetch and any(not (tree / k).is_file() for k in ink_setup.FILES):
        raise ValueError("Missing Villa reader sources. Use --fetch to fill the cache.")
    ink_setup.install(tree)
    sys.path.insert(0, str(tree.resolve()))
    if args.reader_v3:
        from .ink_reader_v3 import reader
    else:
        from .ink_argus import reader

    net = reader(cache / (spec["detector"] + ".pth"), fetch=args.fetch,
                 threads=args.threads, fp32=args.fp32)
    field = InkCube(raw, None, net, face=args.face)
    votes, levels = ink_hunt.sample(field)
    proposals = ink_hunt.propose(field.leaves, votes, levels, limit=3)
    report = ink_hunt.write(output / "surfaces", proposals, start, spec["volume"], raw)
    scores = field.dense()
    ink_overlay.write_overlay(output / "ink.zarr", scores, start, scan.shape)
    peaks = ink_volume.highlight(scores)
    ink_volume.write_points(output, peaks, start)
    if peaks:
        file = output / "review.json"
        doc = json.loads(file.read_bytes())
        doc["coordinates"] = dict(volume_uuid=spec["volume"], scale_factor=1.0)
        file.write_text(json.dumps(doc, indent=2, allow_nan=False) + "\n")
    return dict(raw_sha256=report["raw_sha256"], proposals=report["proposals"],
                review_points=len(peaks), reader_calls=int(field.calls), fp32=args.fp32)


def patch(ct, out, spec):
    from . import point_patch, folio
    from scroll_layers.volume import local_array

    xyz = spec["focus_xyz"]
    grid, depth = point_patch.extract(local_array(ct), xyz)
    report = folio.inspect(grid)
    report.update(seed_xyz=xyz, axis=depth, seed_error=float(np.linalg.norm(grid[16, 16] - xyz)))
    folio.export(out / "patch.tifxyz", grid, spec["volume"], report)
    return dict(sheet="patch.tifxyz", **report)


def run(args):
    started = time.monotonic()
    url, uid, pitch, declared = source(args.url)
    cache, out = args.cache.resolve(), args.output.resolve()
    if args.threads < 1:
        raise ValueError("Use a positive thread count")
    if not args.plan and (out.exists() or cache.is_relative_to(out)
                          or out.is_relative_to(cache / "volumes")):
        raise ValueError("Use a new folder separate from the CT cache")
    scan = NativeScan(url, cache, fetch=args.fetch)
    spec, needed = plan(scan, args, uid, declared)
    spec.update(source=url, voxel_um=pitch)
    print(json.dumps(spec), flush=True)
    if args.plan:
        return
    if args.max_mib is not None and spec["new_decoded_mib"] > args.max_mib:
        raise ValueError("Missing decoded CT exceeds --max-mib. Reduce the region or raise the limit")
    out.mkdir(parents=True)
    ct = out / "ct.zarr"
    hashes = materialize(scan, needed, ct, uid, pitch)
    if args.on_sheet:
        result = patch(ct, out, spec)
    elif args.collection is not None:
        argv = [str(ct), str(out / "guided"), "--collection", str(args.collection),
                "--volume-id", uid, "--margin", str(args.margin)]
        if args.point_scale is not None:
            argv += ["--point-scale", str(args.point_scale)]
        if args.slope:
            argv.append("--slope")
        ink_tie.main(argv)
        sheet = json.loads((out / "guided/sheet.json").read_bytes())
        result = dict(sheet="guided/sheet.tifxyz", quads=sheet["quads"],
                      max_mark_error=sheet["max_mark_error"])
    else:
        result = predict(cache, out, scan, spec, args)
    result["seconds"] = round(time.monotonic() - started, 2)
    save(out / "focus.json", dict(**spec, **result, blocks_sha256=hashes))
    print(json.dumps(result), flush=True)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("url", help="Public Vesuvius CT .zarr URL from Copy URL in VC3D")
    p.add_argument("output", type=Path)
    p.add_argument("--cache", type=Path, default=Path("cache"))
    choice = p.add_mutually_exclusive_group(required=True)
    choice.add_argument("--xyz", help="Focus as one quoted string, e.g. '3584, 4160, 14336'")
    choice.add_argument("--collection", type=Path, help="VC3D marks on one face")
    p.add_argument("--on-sheet", action="store_true", help="Single mark on a face, no ink search")
    p.add_argument("--fp32", action="store_true", help="Use float32 on older CPUs")
    p.add_argument("--reader-v3", action="store_true", help="Select Reader V3 in place of Argus")
    p.add_argument("--face", action="store_true", help="Experimental automatic direction selection")
    p.add_argument("--level", type=int, help="Working level of the Focus, default L=0")
    p.add_argument("--aligned", action="store_true", help="Snap crop to eight blocks")
    p.add_argument("--point-scale", type=float, help="Stored units per native voxel")
    p.add_argument("--margin", type=int, default=64)
    p.add_argument("--slope", action="store_true", help="Refine the surface between marks")
    p.add_argument("--plan", action="store_true", help="Read metadata, count blocks, stop")
    p.add_argument("--max-mib", type=int, help="Limit new decoded CT, excluding model and outputs")
    p.add_argument("--fetch", action="store_true", help="Download missing public inputs")
    p.add_argument("--threads", type=int, default=2)
    run(p.parse_args(argv))


if __name__ == "__main__":
    main()
