"""CLI commands for sparse cross-sections and multi-curve continuation."""

import json
from pathlib import Path
import time

import numpy as np

from .span import Guides, extract_guides, span
from .scan import NativeScan as PublicScan
from .volume import local_array
from .frames import native_frame
from .points import _unique


def _guides(args):
    if args.start < 0 or args.stop <= args.start or args.stop-args.start > 2049:
        raise ValueError("Select 7 to 2049 contiguous columns, with --stop exclusive")
    step = args.stride if args.stride is not None else (12 if args.lattice else 3)
    if not args.lattice and step > 3:
        raise ValueError("Use stride 1 to 3 or supply --lattice")
    cols = list(range(args.start, args.stop, step))
    if cols[-1] != args.stop-1:
        cols.append(args.stop-1)
    if args.lattice:
        from .lattice import extract_lattice
        g = extract_lattice(args.rim, args.rows, cols)
    else:
        g = extract_guides(args.rim, args.rows, cols)
    info = json.loads((args.rim/"meta.json").read_bytes(), object_pairs_hook=_unique)
    source = native_frame(info, args.volume_id)
    with args.out.open("x", encoding="utf-8") as file:
        json.dump(dict(g.record(), **source), file, allow_nan=False, indent=2)
        file.write("\n")
    print(json.dumps({"anchors": str(args.out), "points": int(g.xyz.size//3),
                      "grid": g.shape, "guides_sha256": g.digest()}))
    return 0


def _span(args):
    from .cli import _spacing
    if args.out.exists() or args.out.is_symlink():
        raise FileExistsError(args.out)
    if args.review_points:
        if (args.review_points.exists() or args.review_points.is_symlink()
                or args.review_points.resolve() == args.out.resolve()):
            raise FileExistsError(args.review_points)
        if not args.review_points.parent.is_dir():
            raise ValueError("Create the parent folder of --review-points first")
    if args.review_percent is not None and (not args.review_points or not 1 <= args.review_percent <= 100):
        raise ValueError("Use --review-percent between 1 and 100 with --review-points")
    doc = json.loads(args.anchors.read_bytes(), object_pairs_hook=_unique)
    if not isinstance(doc, dict):
        raise ValueError("Expected one JSON object with rows, cols and xyz")
    frame = native_frame(doc, args.volume_id)
    kind = Guides
    if args.fit == "lattice":
        from .lattice import Lattice, lattice
        kind = Lattice
    g = kind(doc["rows"], doc["cols"], doc["xyz"])
    original = doc.get("volume_url")
    volume = args.volume or original
    if not isinstance(volume, str) or not volume:
        raise ValueError("Supply --volume or a guide file with volume_url")
    if "://" in volume:
        if not args.cache:
            raise ValueError("Supply --cache for a public volume")
        scan = PublicScan(volume, args.cache, fetch=args.fetch, workers=args.workers)
        if original and PublicScan(original, args.cache).base != scan.base:
            raise ValueError("Selected CT differs from the guide acquisition")
        url = scan.base
    else:
        if args.fetch:
            raise ValueError("--fetch is only for a public volume")
        scan = local_array(volume)
        url = None
    um = _spacing(url or "", args.voxel_um)
    start = time.perf_counter()
    if args.fit == "lattice":
        result = lattice(scan, g, max_risk=args.max_risk)
    else:
        result = span(scan, g, max_risk=args.max_risk, fit=args.fit)
    count = int(result.faces.sum())
    record = dict(grid=g.shape, anchors=int(g.xyz.size//3), guides_sha256=g.digest(),
                  windows=len(result.windows), elapsed_seconds=round(time.perf_counter()-start, 3),
                  faces=count, vertices=int(result.valid.sum()), max_risk=args.max_risk,
                  fit=args.fit, surface=None)
    if count:
        meta = {"risk_limit": args.max_risk, "fit": args.fit, **frame}
        if url:
            meta["level0_url"] = url
        saved = result.save(args.out, voxel_um=um, metadata=meta)
        record.update(surface=str(args.out), area_vx2=saved["area_vx2"])
        if um:
            record.update(voxel_size_um=um, area_cm2=saved["area_cm2"])
        # Point reviewers at a few well-spaced sites on the accepted surface.
        remaining = np.where(result.valid, result.risk, -np.inf)
        review = []
        for _ in range(5):
            r, c = np.unravel_index(remaining.argmax(), remaining.shape)
            if not np.isfinite(remaining[r, c]):
                break
            review.append(dict(row=int(r), col=int(c), xyz=result.xyz[r, c].round(2).tolist(),
                               risk=round(float(result.risk[r, c]), 3)))
            remaining[max(0, r-5):r+6, max(0, c-5):c+6] = -np.inf
        record["review"] = review
        if args.review_points:
            from .points import _output
            from .review import markers, rank
            queue = rank(result.xyz, result.valid, result.risk)
            document = markers(queue, args.review_percent or 20)
            document.update(frame)
            _output(args.review_points, document)
            n = len(document["collections"]["1"]["points"])
            record["review_file"] = str(args.review_points)
            record["review_tiles"] = len(queue)
            record["marked"] = queue[:n]
    else:
        record.update(reason="No complete faces passed the checks")
    print(json.dumps(record, indent=2, allow_nan=False))
    return 0 if count else 3


def add_span(subs):
    guides = subs.add_parser("guides", help="detach selected landmarks from a pitch-20 TIFXYZ")
    guides.add_argument("--rim", type=Path, required=True, help="existing TIFXYZ directory")
    guides.add_argument("--rows", type=int, nargs="+", required=True, help="two or more row numbers")
    guides.add_argument("--start", type=int, default=0, help="first column")
    guides.add_argument("--stop", type=int, required=True, help="last column, exclusive")
    guides.add_argument("--stride", type=int, choices=range(1, 13),
                        help="cells between positions, 1 to 3 normally or 3 to 12 with --lattice")
    guides.add_argument("--lattice", action="store_true", help="detach a sparse lattice (stride 12)")
    guides.add_argument("--out", type=Path, required=True, help="new guide JSON")
    guides.add_argument("--volume-id", help="confirm the level-zero metadata.json id")
    guides.set_defaults(fn=_guides)

    job = subs.add_parser("span", help="trace between two or more curves on one sheet")
    job.add_argument("--anchors", type=Path, required=True, help="guide JSON with rows, cols, xyz")
    job.add_argument("--volume", help="local Zarr, uint8 ZYX .npy or public Vesuvius Zarr URL")
    job.add_argument("--cache", type=Path, help="public CT cache directory")
    job.add_argument("--workers", type=int, default=4, help="HTTP reader threads")
    job.add_argument("--fetch", action="store_true", help="permit public CT downloads")
    job.add_argument("--voxel-um", type=float, help="isotropic micrometers per voxel")
    job.add_argument("--fit", choices=("full", "auto", "register", "none", "lattice"), default="full",
                     help="CT solver, use lattice for sparse matched grid points")
    job.add_argument("--max-risk", type=float, help="optional disagreement ceiling")
    job.add_argument("--out", type=Path, required=True, help="new TIFXYZ directory")
    job.add_argument("--review-points", type=Path,
                     help="new VC3D JSON with one point per prioritized 3 x 3 tile")
    job.add_argument("--review-percent", type=int,
                     help="percent of nonempty tiles to mark, rounded up (default 20)")
    job.add_argument("--volume-id", help="confirm the level-zero metadata.json id")
    job.set_defaults(fn=_span)
