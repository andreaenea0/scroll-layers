# SPDX-License-Identifier: MIT
"""Fixed 910-crop budget comparison on PHerc. 172 w088. 2024 scan only."""
import argparse
import json
from pathlib import Path
import cv2
import numpy as np
from . import ink_line172 as line
from .line_lattice import interlaced

SHIFTS = ((48, 144, 48), (144, 48, 144))
KEEP = 188


def candidates(p, n, shift):
    if line.STRIDE != 192:
        raise ValueError("Check stride")
    q = np.asarray(shift, dtype="i4")
    for base, ix in line.plan(p.astype(float) - q, n):
        yield base + q, ix


def extra(p, n, folder):
    """Rank by geometric tent weight on the undisplaced center points.

    No CT intensities, predicted scores, labels or reference ink enter this
    ranking. The mesh determines the workload, as in the two-lattice test.
    """
    for shift in SHIFTS:
        options = []
        for base, ix in candidates(p, n, shift):
            loc = p[ix].astype(float) - base
            loc = loc[((loc >= 0) & (loc < 256)).all(-1)]
            if not len(loc):
                continue
            weight = float(line.tent(loc).sum(dtype=np.float64))
            options.append((-weight, tuple(base), ix))
        chosen = sorted(options, key=lambda item: item[:2])[:KEEP]
        if len(chosen) != KEEP:
            raise ValueError("Too few nonempty crops for this budget")
        for weight, coord, ix in sorted(chosen, key=lambda item: item[1]):
            path = folder / ("-".join(map(str, coord)) + ".npz")
            yield path, np.asarray(coord, "i4"), ix


def all_tiles(p, n, folder):
    yield from interlaced(p, n, folder)
    yield from extra(p, n, folder)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--scan", type=int, required=True, choices=[0])
    parser.add_argument("--volume", type=Path)
    parser.add_argument("--weights", type=Path, default=Path("reader-v3.pth"))
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--limit", type=int)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--plan", action="store_true")
    mode.add_argument("--score", action="store_true")
    args = parser.parse_args()
    args.face = True
    cv2.setNumThreads(1)
    g = line.mesh(args.root, args.scan, args.fetch)
    p, n, valid = line.strip(g)
    folder = args.root / f"face-v3-{args.scan}"
    if args.plan:
        count = np.zeros(len(p) * 7, dtype="u1")
        crops = [0, 0]
        for j, gen in enumerate((interlaced, extra)):
            for path, base, ix in gen(p, n, folder):
                idx, loc = line.queries(p, n, base, ix)
                count[idx] += 1
                crops[j] += int(bool(len(idx)))
        print(
            json.dumps(dict(crops=crops, probes=int(count.sum()), histogram=np.bincount(count).tolist()))
        )
    elif args.score:
        y, stats = line.assemble(p, n, folder, args.scan, face=True, iterator=all_tiles)
        images = line.project(y, valid)
        refs = [line.reference(args.root, args.scan, j, args.fetch) for j in (0, 1)]
        results = line.evaluate(images, valid, refs)
        line.save(args.root / f"w088-910-v3-{args.scan}.npz", valid=valid, **images)
        print(json.dumps(dict(scan=args.scan, stats=stats, results=results, face=True), allow_nan=False))
    else:
        if not (args.fetch or args.volume):
            parser.error("Use --fetch or supply --volume")
        if args.limit is not None and args.limit < 1:
            parser.error("Use a positive tile count")
        line.infer(p, n, folder, args, iterator=extra)


if __name__ == "__main__":
    main()
