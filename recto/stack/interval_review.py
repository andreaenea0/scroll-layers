"""Generate review patches in the original Scroll Between coordinate frame."""

from argparse import ArgumentParser
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from .interval_study import sample
from .intervals import estimate


def main():
    import between
    import reproduce
    import scroll_data as io

    p = ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--layers", type=int, choices=(1, 2, 3), required=True)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "--public",
        nargs=3,
        metavar=("SCROLL", "LO", "HI"),
        help="Known public windings from the paired study",
    )
    mode.add_argument(
        "--local",
        nargs=3,
        type=Path,
        metavar=("LOWER", "UPPER", "M7"),
        help="Two TIFXYZ directories and one Zarr level containing .zarray",
    )
    p.add_argument("--cache", type=Path, default=Path("cache"))
    args = p.parse_args()
    if args.out.exists():
        p.error("Choose an unused output path")
    if args.public:
        scroll, lo, hi = args.public
        lower, upper = (io.mesh_dir(args.cache, scroll, int(w)) for w in (lo, hi))
        root, key = args.cache, io.m7_key(scroll)
    else:
        lower, upper, root = args.local
        key = None
    a, b, u, v = sample(lower, upper, root, key)
    answer, delta = estimate(a, b, u, v, args.layers)
    # Conservatively keep only sites supported in both methods.
    shared = between.confirm(between.solve(a, u, args.layers), between.solve(b, v, args.layers))
    shared &= np.abs(delta) < 3.0
    result = SimpleNamespace(rays=a, estimate=answer)
    args.out.mkdir(parents=True)
    for slot in range(args.layers):
        if not reproduce.clean(a, answer[:, slot], shared[:, slot]).any():
            print(f"Slot {slot + 1}: no connected review patch")
            continue
        name = args.out / f"intervals-{slot + 1}.tifxyz"
        _, keep = reproduce.export(name, result, slot, shared[:, slot], lower)
        print(name, int(keep.sum()), "vertices", int(reproduce.quads(keep).sum()), "cells")


if __name__ == "__main__":
    main()
