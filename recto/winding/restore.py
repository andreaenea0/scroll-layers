"""Propose one sheet between two PHerc. 139 windings."""

import argparse
import json
from pathlib import Path
import time

from recto.flow.volume import Volumes
from .data import PLAN, measure, save
from .solver import restore


def inputs(parser):
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "--fetch", type=Path, metavar="CACHE", help="Fetch missing public data and cache it"
    )
    mode.add_argument("--offline", type=Path, metavar="CACHE", help="Require local cache hits")
    parser.add_argument(
        "--m7",
        type=Path,
        help="Complete sparse surface prediction Zarr root. Missing chunks count as zero.",
    )


def dataset(args):
    return Volumes(args.fetch or args.offline, online=args.fetch is not None, m7=args.m7)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    keys = sorted(map(int, PLAN["meshes"]))
    for key in ("inner", "outer"):
        parser.add_argument(key, type=int, choices=keys, metavar=key.upper())
    parser.add_argument("out", type=Path, help="New output directory")
    inputs(parser)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Use a new output directory")
    v = dataset(args)
    start = time.monotonic()
    f, scale = measure(args.inner, args.outer, v)
    review, supported, report = restore(f)
    args.out.mkdir(parents=True)
    for key, q in (("review", review), ("supported", supported)):
        report[key]["xyz_sha256"] = save(args.out / (key + ".tifxyz"), q, scale)
    report.update(
        inner=args.inner,
        outer=args.outer,
        m7_chunks=len(v.used.get("m7", set())),
        seconds=round(time.monotonic() - start, 2),
    )
    text = json.dumps(report, indent=2, allow_nan=False)
    (args.out / "report.json").write_text(text + "\n", encoding="utf-8")
    print(text)


if __name__ == "__main__":
    main()
