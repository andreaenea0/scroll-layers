"""Extract solid rectangles from a local PHerc. 139 sweep, with no reference mesh."""

import argparse
import ctypes as C
import json
import subprocess
from pathlib import Path

import numpy as np

from recto.stack.input import Scan

from .polar import quads
from .restore import inputs
from .seams import STEP, edges, index, join, overlap, part
from .sweep import CENTER, compile_sweep, tile
from .unroll import area_cosine, export, measure, screen

LIB = Path(__file__).with_name("rectangles_kernel.so")
PITCH = 9.362e-4


def build():
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-ffp-contract=off",
            "-fPIC",
            "-shared",
            str(LIB.with_name("rectangles.cpp")),
            "-o",
            str(LIB),
        ],
        check=True,
    )


def rectangles(x):
    """Best area, best area with both nominal sides at least 107 voxels, and largest shorter side."""
    if x.ndim != 2 or x.dtype != np.int16 or not x.flags.c_contiguous:
        raise ValueError("Check radius grid")
    fn = C.CDLL(str(LIB.resolve())).rectangles
    fn.argtypes = [C.c_int, C.c_int, C.c_void_p, C.c_void_p]
    fn.restype = C.c_int
    answer = np.zeros((3, 6))
    code = fn(*x.shape, x.ctypes.data, answer.ctypes.data)
    if code:
        raise ValueError(f"Rectangle search failed ({code})")
    return answer


def join_mask(root, book, group, links):
    """Allow only existing faces and supported strips on a selected border."""
    z0 = min(z for z, k, dc in group)
    start = min(book[z, k]["start"] + dc for z, k, dc in group)
    z1 = max(z for z, k, dc in group) + STEP
    end = max(book[z, k]["start"] + dc + book[z, k]["shape"][1] for z, k, dc in group)
    if ((z1 - z0) // 2) * (end - start) > 100_000_000:
        raise ValueError("Choose a shorter study region")
    grid = np.full(((z1 - z0) // 2, end - start), -1, dtype="<i2")
    allowed = np.zeros((len(grid) - 1, grid.shape[1] - 1), bool)
    sides = {}
    for z, k, d in group:
        m = book[z, k]
        i = (z - z0) // 2 + m["row"]
        j = m["start"] + d - start
        x = part(root, z, k, m)
        h, w = x.shape
        y = grid[i : i + h, j : j + w]
        if ((x > 0) & (y > 0)).any():
            raise ValueError("Repeated vertex")
        np.maximum(y, x, out=y)
        allowed[i : i + h - 1, j : j + w - 1] |= quads(x > 0)
        if m["row"] == 0:
            sides[z, k, 0] = (j, x[:2].copy())
        if m["row"] + h == STEP // 2:
            sides[z, k, 1] = (j, x[-2:].copy())
    for z, k, d in group:
        for t in links.get((z, k), ()):
            a, b = (z, k, 1), (z + STEP, t["below"], 0)
            if a not in sides or b not in sides:
                raise ValueError("Broken connection")
            col, g, h = overlap(sides[a], sides[b], 0)
            if g is None:
                raise ValueError("Unaligned seam")
            pair = np.stack([g[-1], h[0]])
            v = (pair > 0).all(0) & (abs(pair[0] - pair[1]) <= 4)
            cells = (
                quads(g > 0)[0]
                & quads(h > 0)[0]
                & v[:-1]
                & v[1:]
                & (area_cosine(pair)[1][0] >= 0.1)
            )
            row = (z + STEP - z0) // 2 - 1
            if int(cells.sum()) != t["bridges"]:
                raise ValueError("Check seam")
            allowed[row, col : col + len(cells)] |= cells
    extra = quads(grid > 0) & ~allowed
    grid[:-1, :-1][extra] = -1
    grid[~screen(grid, {})] = -1
    if (quads(grid > 0) & ~allowed).any():
        raise ValueError("Unexpected face")
    return z0, start, grid


def candidates(root, zs, minimum=0.1, mode=1, lines=None):
    if not (minimum > 0 and np.isfinite(minimum)) or mode not in (0, 1, 2):
        raise ValueError("Check search parameters")
    if len(zs) < 1 or any(b != a + STEP for a, b in zip(zs, zs[1:])):
        raise ValueError("Check blocks")
    book = index(root, zs)
    paths, info, chosen = join(root, book, edges(root, zs) if lines is None else lines)
    links = {}
    for t in chosen:
        links.setdefault((t["z"], t["above"]), []).append(t)
    for group in paths:
        # The complete rectangle cannot have more area than the pieces plus all connecting faces.
        bound = sum(
            book[z, k]["area"] + sum(t["area"] for t in links.get((z, k), [])) for z, k, _ in group
        )
        if bound + 1e-4 < minimum:
            continue
        z, c, x = join_mask(root, book, group, links)
        key, area, i, j, h, w = rectangles(x)[mode]
        if area * PITCH**2 < minimum:
            continue
        i, j, h, w = map(int, (i, j, h, w))
        r = x[i : i + h + 1, j : j + w + 1].copy()
        if (r <= 0).any():
            raise ValueError("Hole in output")
        sampled, cos = measure(r, np.ones((h, w), bool))
        if abs(sampled - area * PITCH**2) > 1e-4 or cos < 0.09999:
            raise ValueError("Check area or winding")
        row = dict(
            z0=z + 2 * i,
            start=c + j,
            shape=list(r.shape),
            area_cm2=float(area * PITCH**2),
            cells=h * w,
            min_cosine=cos,
            blocks=len(set(g[0] for g in group)),
            rank_value=float(key),
        )
        yield row, r


def best(root, zs, minimum=0.1, mode=1, n=3, lines=None):
    picks = []
    count, total = 0, 0.0
    for meta, r in candidates(root, zs, minimum, mode, lines):
        count += 1
        total += meta["area_cm2"]
        picks.append((meta, r))
        picks.sort(key=lambda t: (-t[0]["rank_value"], t[0]["z0"], t[0]["start"]))
        del picks[n:]
    return picks, dict(candidates=count, sum_cm2=total)


def write(out, picks, report, tifxyz=True):
    out.mkdir(parents=True)
    rows = []
    for i, (meta, x) in enumerate(picks):
        name = f"window-{i:02d}"
        np.savez_compressed(
            out / (name + ".npz"),
            radius2=x,
            z0=meta["z0"],
            start=meta["start"],
            ctr=np.asarray(CENTER),
        )
        if tifxyz:
            digest = export(
                out / (name + ".tifxyz"), x, meta["z0"], meta["start"], np.asarray(CENTER)
            )
            meta = dict(**meta, xyz_sha256=digest)
        rows.append(dict(name=name, **meta))
    result = dict(**report, windows=rows)
    (out / "report.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument(
        "--survey", type=Path, required=True, help="Reusable M7 sweep directory for the same scan"
    )
    parser.add_argument("--start", type=int, required=True)
    parser.add_argument("--blocks", type=int, default=3)
    parser.add_argument("--count", type=int, default=3)
    parser.add_argument(
        "--min-area", type=float, default=0.1, help="Minimum area in square centimeters"
    )
    parser.add_argument("--mode", choices=["area", "wide", "square"], default="wide")
    parser.add_argument("--build", action="store_true")
    inputs(parser)
    args = parser.parse_args()
    v = Scan(139, args.fetch or args.offline, online=args.fetch is not None, m7=args.m7)
    if (
        args.start % STEP
        or args.start < 0
        or args.blocks < 1
        or args.start + args.blocks * STEP > v.shape[0]
        or args.count < 1
        or args.out.exists()
    ):
        parser.error("Choose valid 192-slice blocks, a positive count and a new destination")
    if args.build:
        compile_sweep()
        build()
    root = args.survey
    root.mkdir(exist_ok=True, parents=True)
    zs = list(range(args.start, args.start + STEP * args.blocks, STEP))
    for z in zs:
        if not (root / f"slab{z:05d}.json").exists():
            print(json.dumps(tile(v, root, z)), flush=True)
    picks, report = best(
        root, zs, args.min_area, ["area", "wide", "square"].index(args.mode), args.count
    )
    if not picks:
        parser.error("No solid rectangle cleared the requested threshold")
    print(json.dumps(write(args.out, picks, report), indent=2))


if __name__ == "__main__":
    main()
