"""Compare the rectangular face fit and stock libigl SLIM on identical triangulations."""

import argparse
import json
from pathlib import Path
from time import perf_counter

import igl
import numpy as np

from . import paper, relax
from .data import read_xyz, sha


def symmetric(p, initial, iterations):
    h, w = p.shape[:2]
    ids = np.arange(h * w, dtype=np.int32).reshape(h, w)
    a = ids[:-1, :-1].ravel()
    f = np.vstack([np.column_stack([a, a + 1, a + w + 1]), np.column_stack([a, a + w + 1, a + w])])
    v = np.asfortranarray(p.reshape(-1, 3), dtype=np.float64)
    uv = np.asfortranarray(initial.reshape(-1, 2), dtype=np.float64)
    f = np.asfortranarray(f, dtype=np.int32)
    boundary = igl.boundary_loop(f)
    data = igl.slim_precompute(
        v, f, uv, igl.SYMMETRIC_DIRICHLET, boundary, np.asfortranarray(uv[boundary]), 0.0
    )
    return igl.slim_solve(data, iterations).reshape(h, w, 2)


def center(p, side):
    if side == 0:
        return p
    h, w = p.shape[:2]
    if side < 2 or side > min(h, w):
        raise ValueError("Check crop size")
    i, j = (h - side) // 2, (w - side) // 2
    return np.ascontiguousarray(p[i : i + side, j : j + side])


def compare(p, scale, steps=50):
    h, w = p.shape[:2]
    paper.normals(p)
    start = perf_counter()
    x = paper.affine(p)
    initial, n = paper.face_fit(p, x)
    uv, energy = relax.relax(p, initial)
    elapsed = perf_counter() - start
    result = dict(
        shape=[h, w],
        digest=sha(p),
        fit_steps=n,
        refine=len(energy) - 1,
        slim_steps=steps,
        affine=paper.strain(p, x),
        fit=paper.strain(p, uv),
        fit_s=elapsed,
    )
    start = perf_counter()
    initial = np.stack(np.indices((h, w), dtype=float)[::-1], axis=2) / scale
    other = symmetric(p, initial, steps)
    result["slim_s"] = perf_counter() - start
    result["slim"] = paper.strain(p, other)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("segments", nargs="+", type=Path)
    parser.add_argument(
        "--side",
        type=int,
        default=80,
        help="Centered square in grid vertices or 0 for entire input",
    )
    parser.add_argument("--steps", type=int, default=50)
    args = parser.parse_args()
    for path in args.segments:
        p = center(read_xyz(path), args.side)
        scale = np.asarray(json.loads((path / "meta.json").read_text())["scale"])
        print(json.dumps(dict(segment=path.name, **compare(p, scale, args.steps))), flush=True)


if __name__ == "__main__":
    main()
