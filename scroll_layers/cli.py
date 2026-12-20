"""Command-line entry point for tracing a papyrus surface on a CPU."""

import argparse
import json
from pathlib import Path
import re
import sys
import time

import numpy as np

from .edge import read_edge
from .trace import DEFAULT_LIMIT, trace, validate
from .scan import NativeScan as PublicScan
from .acquisition import add_copy_option, prompt_url, rim_frame, select
from .frames import native_frame
from .points import _unique
from .volume import window


def add_edge(cli):
    cli.add_argument("--side", choices=["top", "bottom", "left", "right"], default="bottom",
                     help="direction of growth in the source grid")
    cli.add_argument("--index", type=int, help="seed row or column (zero based)")
    cli.add_argument("--start", type=int, default=0, help="first index along the edge")
    cli.add_argument("--stop", type=int, help="end index along the edge, exclusive")
    cli.add_argument("--offset", type=float, default=0., help="skip this many voxels along the rim")


def edge_args(args):
    return {"side": args.side, "index": args.index, "start": args.start, "stop": args.stop}


def _prompt(args):
    if args.rim is not None:
        p, v = read_edge(args.rim, **edge_args(args)).prompt(args.offset)
        context = rim_frame(args.rim, args.volume_id)
        return p, v, context.pop("volume_url", None), context
    if (args.index is not None or args.offset or args.start or args.stop is not None
            or args.side != "bottom"):
        raise ValueError("Edge controls require --rim")
    record = json.loads(args.prompt.read_bytes(), object_pairs_hook=_unique)
    if not isinstance(record, dict):
        raise ValueError("Expected one JSON prompt")
    if "seed" in record and "advance" in record:
        p, v = validate(record["seed"], record["advance"])
    elif "points" in record and "direction" in record:
        p, v = validate(record["points"], record["direction"])
    else:
        raise ValueError("Provide seed and advance, each containing seven XYZ triples")
    return p, v, prompt_url(record), native_frame(record, args.volume_id)


def _spacing(url, spacing):
    # For named native acquisitions only. Never assign a generic scan size.
    match = re.search(r"/volumes/\d+-(\d+(?:\.\d+)?)um-", url)
    if match:
        inferred = float(match[1])
        if spacing is not None and not np.isclose(inferred, spacing, rtol=0., atol=1e-6):
            raise ValueError(f"Volume name indicates {inferred:g} micrometers per voxel")
        spacing = inferred
    if spacing is not None and (not np.isfinite(spacing) or spacing <= 0):
        raise ValueError("Provide the native voxel size in micrometers")
    return spacing


def _window(args, url, p, v):
    scan, source, binding = select(args, url)
    win = scan.window(p, v) if isinstance(scan, PublicScan) else window(scan, p, v)
    return win, source, binding


def _trace(args):
    dest = args.out
    if dest.exists() or dest.is_symlink():
        raise FileExistsError(f"Choose a new output directory. {dest} already exists")
    p, v, url, frame = _prompt(args)
    start = time.perf_counter()
    win, source, binding = _window(args, url, p, v)
    spacing = _spacing(source or "", args.voxel_um)
    ready = time.perf_counter()
    result = trace(win.image, p, v, origin=win.origin, limit=args.limit)
    if args.fiber_check:
        from .fiber import filter_fibers
        result = filter_fibers(win.image, result, origin=win.origin)
    elapsed = time.perf_counter()-ready
    face_count = int(result.faces.sum())
    record = dict(faces=face_count, vertices=int(result.valid.sum()),
                  ct_sha256=win.sha256, blocks=len(win.blocks),
                  load_seconds=round(ready-start, 3), trace_seconds=round(elapsed, 3))
    if args.fiber_check:
        record.update(filter="fiber-check")
    if binding:
        record["local_ct_check"] = binding
    if face_count:
        provenance = dict(method="scroll-layers", limit=result.limit,
                          ct_sha256=win.sha256, seed_xyz=p.tolist(), advance_xyz=v.tolist())
        if args.fiber_check:
            provenance.update(filter="fiber-check", initial_limit=DEFAULT_LIMIT)
        if source:
            provenance["level0_url"] = source
        if binding:
            provenance["local_ct_check"] = binding
        meta = result.save(dest, voxel_um=spacing, metadata={"trace": provenance, **frame})
        record.update(surface=str(dest), area_vx2=meta["area_vx2"])
        if spacing is not None:
            record.update(voxel_size_um=spacing, area_cm2=meta["area_cm2"])
    else:
        record.update(surface=None, reason="No complete faces passed the checks")
    print(json.dumps(record, indent=2, allow_nan=False))
    return 0 if face_count else 3


def _seed(args):
    edge = read_edge(args.rim, **edge_args(args))
    p, v = edge.prompt(args.offset)
    record = dict(seed=p.tolist(), advance=v.tolist(), **rim_frame(args.rim, args.volume_id))
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(record, f, indent=2, allow_nan=False)
        f.write("\n")
    print(json.dumps({"prompt": str(args.out), "rim_voxels": float(edge.arc[-1])}))
    return 0


def main(argv=None):
    cli = argparse.ArgumentParser(prog="scroll-layers", description=__doc__)
    subs = cli.add_subparsers(dest="action", required=True)
    seed = subs.add_parser("seed", help="extract a seven-point prompt from a TIFXYZ rim")
    seed.add_argument("--rim", type=Path, required=True, help="existing TIFXYZ directory")
    add_edge(seed)
    seed.add_argument("--volume-id", help="confirm the level-zero metadata.json id")
    seed.add_argument("--out", type=Path, required=True, help="new prompt JSON file")
    seed.set_defaults(fn=_seed)

    single = subs.add_parser("trace", help="trace and write a verified TIFXYZ")
    source = single.add_mutually_exclusive_group(required=True)
    source.add_argument("--prompt", type=Path, help="JSON file with seed and advance")
    source.add_argument("--rim", type=Path, help="existing TIFXYZ directory")
    add_edge(single)
    single.add_argument("--volume-id", help="confirm the level-zero metadata.json id")
    add_copy_option(single)
    single.add_argument("--volume", help="local Zarr, ZYX uint8 .npy or public Vesuvius Zarr URL")
    single.add_argument("--cache", type=Path, help="cache directory for public CT")
    single.add_argument("--workers", type=int, default=4, help="HTTP reader threads")
    single.add_argument("--fetch", action="store_true", help="permit public CT downloads")
    single.add_argument("--voxel-um", type=float, help="isotropic micrometers per native voxel")
    acceptance = single.add_mutually_exclusive_group()
    acceptance.add_argument("--limit", type=float, default=DEFAULT_LIMIT,
                            help=f"maximum disagreement (default {DEFAULT_LIMIT:g})")
    acceptance.add_argument("--fiber-check", action="store_true",
                            help="tighten the default mask using native CT fiber contrast")
    single.add_argument("--out", type=Path, required=True, help="new TIFXYZ directory")
    single.set_defaults(fn=_trace)
    from .span_cli import add_span
    add_span(subs)
    from .holes_cli import add_holes
    add_holes(subs)
    from .overlap_cli import add_transfer
    add_transfer(subs)
    from .balance_cli import add_weighted_refit
    add_weighted_refit(subs)
    from .draft_cli import add_draft
    add_draft(subs)
    from .store_cli import add_store
    add_store(subs)
    from .points import add_points
    add_points(subs)
    from .proposals import add_proposals
    add_proposals(subs)
    from .spot_cli import add_spot
    add_spot(subs)
    args = cli.parse_args(argv)
    try:
        return args.fn(args)
    except (OSError, KeyError, ValueError, ImportError, ArithmeticError, TypeError) as exc:
        cli.error(str(exc))


if __name__ == "__main__":
    sys.exit(main())
