# SPDX-License-Identifier: MIT
"""Open a 448 cube at a coarse address in any of the three public scans.

Receives integer indices of a 64-voxel cell in native ZYX. No exact mark,
target mesh, annotation, tangent or list of boxes is needed.
"""
import argparse, json, sys
from pathlib import Path
import numpy as np


def corners(cell, shape):
    u = np.asarray(cell)
    if u.shape != (3,) or u.dtype.kind not in "iu" or np.any(u < 3) or np.any(u >= np.array(shape) // 64):
        raise ValueError("Check cell in Z,Y,X and 192-voxel low-side margin")
    low = u.astype(int) * 64 - 192
    if np.any(low + 448 > np.array(shape)):
        raise ValueError("Crop crosses upper scan boundary")
    return low + 192 * np.array(list(np.ndindex(2, 2, 2)))


def inputs(name, cell, cache, fetch, *, m7_cache=None):
    from . import ink_window as w, ink_phase_testbed as bench

    vol = bench.trial.scan(cache, name, fetch)
    starts = corners(cell, vol.shape)
    native = {tuple(o): bench.trial.readcube(vol, o) for o in starts}

    def get(o):
        return native[tuple(o)]

    obj, tensor = w.features(starts, get)
    m7 = bench.m7_reader(name, m7_cache or cache, fetch) if name in bench.ACQUISITIONS else None
    return obj, tensor, get, m7


def run(name, cell, cache, fetch, out, threads=1):
    from . import ink_window as w, read_one, ink_phase_testbed as bench

    if out.exists():
        raise FileExistsError(out)
    print("CT address (64-voxel cells, ZYX)", name, *cell, flush=True)
    obj, tensor, get, m7 = inputs(name, cell, cache, fetch)
    model = read_one.load_reader("v3", cache, fetch, threads)
    out.mkdir(parents=True, exist_ok=False)
    (out / "boxes.json").write_text(json.dumps(obj.origins.tolist()) + "\n")
    for d in w.OFFSETS:
        v = w.build(obj, tensor, get, m7, model, out, d)
        print(d, v.get("rank_score", v.get("failure")), flush=True)
    return w.report(out, obj, bench.trial.PANEL[name][0][:14])


def main():
    from . import ink_setup

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("name", choices=("PHerc0841", "PHerc0009B", "PHerc0500P2"))
    p.add_argument("out", type=Path)
    address = p.add_mutually_exclusive_group(required=True)
    address.add_argument("--cell", nargs=3, type=int, metavar=("Z", "Y", "X"))
    address.add_argument(
        "--xyz", help="Native X,Y,Z. Only floor of each coordinate divided by 64 is used."
    )
    p.add_argument("--cache", type=Path, required=True)
    p.add_argument(
        "--fetch",
        action="store_true",
        help="Download the pinned dependencies, weights and missing scan blocks",
    )
    p.add_argument("--threads", type=int, default=1)
    a = p.parse_args()
    if a.threads < 1 or a.out.exists() or a.out.resolve().is_relative_to(a.cache.resolve()):
        p.error("Use positive threads and a new output directory outside the cache")
    cell = a.cell
    if cell is None:
        try:
            point = np.asarray([float(s) for s in a.xyz.split(",")])[::-1]
        except ValueError:
            p.error("Expected X,Y,Z")
        if point.shape != (3,) or not np.isfinite(point).all():
            p.error("Provide a finite triple")
        cell = np.floor(point / 64).astype(int).tolist()
    src = a.cache / "villa-reader"
    if not a.fetch and not all((src / k).is_file() for k in ink_setup.FILES):
        p.error("Run once with --fetch to install reader files")
    ink_setup.install(src)
    sys.path.insert(0, str(src.resolve()))
    result = run(a.name, cell, a.cache, a.fetch, a.out, a.threads)
    print("Selected levels", result["shortlist"])


if __name__ == "__main__":
    main()
