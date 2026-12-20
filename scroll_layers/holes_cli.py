"""CLI for proposing changes in bounded holes of an existing surface."""
import hashlib
import json
from pathlib import Path
import time

import numpy as np

from ._geometry import quadrilaterals
from .holes import repair_holes
from .points import _output
from .review import markers
from .tifxyz import read_tifxyz, write_tifxyz
from .scan import NativeScan as PublicScan
from .volume import local_array


def _queue(report, xyz, added):
    queue = []
    for row in report:
        if row["status"] != "proposed":
            continue
        (a, b), (c, d) = row["bbox_rc"]
        y, x = np.where(added[a:b, c:d])
        r, s = y+a, x+c
        j = np.argmin((2*r-a-b+1)**2+(2*s-c-d+1)**2)
        queue.append(dict(id=row["id"], xyz=xyz[r[j], s[j]].tolist(),
                          risk=row["risk"], row=int(r[j]), col=int(s[j])))
    return sorted(queue, key=lambda x: -x["risk"])


def _paths(args):
    src = args.surface.resolve()
    paths = [p for p in (args.out, args.review_points) if p]
    for path in paths:
        if path.exists() or path.is_symlink():
            raise FileExistsError(path)
        if path.resolve().is_relative_to(src):
            raise ValueError("Keep outputs outside the original surface")
    if args.review_points:
        if args.out.resolve() == args.review_points.resolve():
            raise ValueError("Choose distinct output names")
        if not args.review_points.parent.is_dir():
            raise ValueError("Create the review file's parent first")
    if args.cache and args.cache.resolve().is_relative_to(src):
        raise ValueError("Keep CT cache outside the original surface")


def _holes(args):
    from .cli import _spacing
    _paths(args)
    xyz, valid, source = read_tifxyz(args.surface)
    if not np.allclose(source["scale"], (.05, .05), rtol=0., atol=1e-7):
        raise ValueError("This solver requires pitch 20 along both axes")
    if not valid.any():
        raise ValueError("No measured vertices in this surface")
    url = None
    if "://" in args.volume:
        if not args.cache:
            raise ValueError("Supply --cache for a public volume")
        scan = PublicScan(args.volume, args.cache, fetch=args.fetch, workers=args.workers)
        url = scan.base
    else:
        if args.fetch:
            raise ValueError("--fetch is only for a public volume")
        scan = local_array(args.volume)
    spacing = _spacing(url or "", args.voxel_um)
    if "voxel_size_um" in source:
        previous = _spacing("", float(source["voxel_size_um"]))
        if spacing is not None and not np.isclose(previous, spacing, rtol=0., atol=1e-5):
            raise ValueError("Surface and volume voxel sizes differ")
        spacing = previous
    outside = int(np.any(xyz[valid] > np.asarray(scan.shape[::-1])-1, axis=1).sum())
    if outside and not args.preserve_outside:
        raise ValueError(f"{outside} original vertices exceed this scan. Verify registration. "
                         "Use --preserve-outside only for a known transform with clipped extent.")
    started = time.monotonic()
    updated, keep, report = repair_holes(scan, xyz, valid, level=args.screen,
                                         max_vertices=args.max_vertices)
    added = keep & ~valid
    if not np.array_equal(updated[valid], xyz[valid]) or not keep[valid].all():
        raise ArithmeticError("Original measured geometry changed")
    record = dict(outside_kept=outside, proposed_vertices=int(added.sum()), original_vertices=int(valid.sum()),
                  additional_faces=int(quadrilaterals(keep).sum()-quadrilaterals(valid).sum()),
                  seconds=time.monotonic()-started, components=report, surface=None)
    if added.any():
        queue = _queue(report, updated, added)
        details = dict(source_xyz_sha256=hashlib.sha256(xyz.astype("<f4").tobytes()).hexdigest(),
                       operation="bounded CT repair", outside_kept=outside,
                       screen=args.screen, max_vertices=args.max_vertices,
                       components=report, added=int(added.sum()), review=queue)
        if url:
            details["level0_url"] = url
        write_tifxyz(args.out, updated, keep, pitch=(20., 20.), voxel_um=spacing,
                     metadata={"proposal": details})
        record.update(surface=str(args.out), review=queue)
        if args.review_points:
            doc = markers(queue, 100)
            doc["collections"]["1"]["name"] = "Review proposed gap repairs"
            _output(args.review_points, doc)
            record["review_points"] = str(args.review_points)
    print(json.dumps(record, indent=2, allow_nan=False))
    return 0 if added.any() else 3


def add_holes(subs):
    job = subs.add_parser("holes", help="propose repairs to bounded holes at pitch 20")
    job.add_argument("--surface", type=Path, required=True, help="existing TIFXYZ")
    job.add_argument("--volume", required=True, help="local Zarr, ZYX uint8 .npy or public CT URL")
    job.add_argument("--cache", type=Path, help="CT cache directory")
    job.add_argument("--fetch", action="store_true", help="permit public CT downloads")
    job.add_argument("--workers", type=int, default=4, help="HTTP reader threads")
    job.add_argument("--voxel-um", type=float, help="native micrometers per voxel")
    job.add_argument("--max-vertices", type=int, default=500, help="per connected gap, 1 to 500")
    job.add_argument("--preserve-outside", action="store_true",
                     help="preserve known points outside the CT extent, skip their local collars")
    job.add_argument("--screen", choices=("strict", "standard", "wide"), default="standard")
    job.add_argument("--review-points", type=Path, help="new VC3D JSON, one marker per proposal")
    job.add_argument("--out", type=Path, required=True, help="new surface, outside the input")
    job.set_defaults(fn=_holes)
