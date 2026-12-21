"""Conservative distances from an unrolled chart to registered public triangles."""

import argparse
import ctypes as C
import json
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from recto.stack.atlas_eval import patches
from recto.stack.input import Scan

from .polar import directions
from .regional_scan import meshes
from .solver import faces
from .unroll import blocks, largest, measure

LIB = Path(__file__).with_name("distance_kernel.so")


def build():
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-ffp-contract=off",
            "-fPIC",
            "-shared",
            "-fopenmp",
            str(LIB.with_name("clearance.cpp")),
            "-o",
            str(LIB),
        ],
        check=True,
    )


def catalog(v, cache):
    for _, _, meta, q in patches(cache, v, v.online):
        if not meta["scan"].endswith(v.keys["raw"] + "/0"):
            raise ValueError("ATLAS registration mismatch")
        yield q


def partition(root, data, tag, blocks, cap=24):
    lengths = dict.fromkeys(blocks, 0)
    for b in blocks:
        (root / f"{tag}-{b}.part").write_bytes(b"")
    count = 0
    for q in data:
        count += 1
        ends = q[..., 2]
        valid = faces(q)
        lo = np.minimum(
            np.minimum(ends[1:, 1:], ends[:-1, :-1]), np.minimum(ends[:-1, 1:], ends[1:, :-1])
        )
        hi = np.maximum(
            np.maximum(ends[1:, 1:], ends[:-1, :-1]), np.maximum(ends[:-1, 1:], ends[1:, :-1])
        )
        mn = lo[valid].min(initial=1e6)
        mx = hi[valid].max(initial=-1)
        for b in blocks:
            if b + 192 + cap < mn or b - cap > mx:
                continue
            r, c = np.where(valid & (lo <= b + 192 + cap) & (hi >= b - cap))
            if len(r):
                u = np.stack(
                    [q[r + i, c + j] for i, j in [(0, 0), (1, 0), (1, 1), (0, 1)]], axis=1
                ).astype("f4")
                if not np.isfinite(u).all():
                    raise ValueError("Nonfinite mesh")
                with (root / f"{tag}-{b}.part").open("ab") as fp:
                    u.tofile(fp)
                lengths[b] += len(u)
    for b in blocks:
        raw = root / f"{tag}-{b}.part"
        q = np.fromfile(raw, dtype="f4").reshape((lengths[b], 4, 3))
        f = root / f"{tag}-{b}.npy"
        tmp = f.with_suffix(".tmp.npy")
        np.save(tmp, q)
        tmp.replace(f)
        raw.unlink()
    return count


def library():
    lib = C.CDLL(str(LIB.resolve()))
    fn = lib.capped_distance
    n, p = C.c_int, C.c_void_p
    fn.argtypes = [n, p, p, n, C.c_double, p]
    fn.restype = n
    return fn


def distance(fn, points, Q, cap=24):
    tr = np.empty((len(Q) * 2, 3, 3), np.float64)
    tr[0::2] = Q[:, [0, 1, 2]]
    tr[1::2] = Q[:, [0, 2, 3]]
    p = np.ascontiguousarray(points, dtype=np.float64)
    if not np.isfinite(p).all():
        raise ValueError("Nonfinite query")
    ans = np.empty(len(p), "f8")
    if fn(len(p), p.ctypes.data, tr.ctypes.data, len(tr), cap, ans.ctypes.data):
        raise RuntimeError("distance")
    return ans


def distances(root, x, z0, start, ctr):
    fn = library()
    D = directions(4096)
    d = np.zeros(x.shape, "u2")
    for row in range(0, len(x), 96):
        b = z0 + row * 2
        y = x[row : row + 96]
        i, j = np.where(y > 0)
        if not len(i):
            continue
        pos = np.column_stack([ctr + y[i, j, None] * 0.5 * D[(start + j) % 4096], b + i * 2])
        best = np.full(len(pos), 24.0, dtype=float)
        for tag in ["known", "atlas"]:
            Q = np.load(root / f"{tag}-{b}.npy", allow_pickle=False)
            best = np.minimum(best, distance(fn, pos, Q))
        d[row + i, j] = np.floor(best * 1024).astype("u2")
        print(f"z={b}  tested {len(pos)} vertices", flush=True)
    return d


def cell_bound(x, d):
    values = np.zeros((x.shape[0] - 1, x.shape[1] - 1), "u2")
    # A point on a triangle lies within D/sqrt(3) of one vertex for maximum edge length D.
    k = 4 * np.sin(np.pi / 4096) ** 2
    for i, j in blocks(len(x)):
        y = x[i : j + 1].astype(float) * 0.5
        a, b, c, h = y[:-1, :-1], y[:-1, 1:], y[1:, 1:], y[1:, :-1]
        sq = lambda a, b: (a - b) ** 2 + k * a * b
        l = np.maximum.reduce(
            [sq(a, b), sq(h, c), (a - h) ** 2 + 4, (b - c) ** 2 + 4, sq(a, c) + 4]
        )
        z = d[i : j + 1]
        minimum = np.minimum.reduce([z[:-1, :-1], z[:-1, 1:], z[1:, 1:], z[1:, :-1]]) / 1024.0
        values[i:j] = np.maximum(0, (minimum - np.sqrt(l / 3.0) - 0.00001) * 1024).astype("u2")
    return values


def summary(x, lower, thresholds=(4, 6, 8, 12)):
    rows = []
    for t in thresholds:
        q = lower > t * 1024
        if not q.any():
            rows.append(
                dict(threshold=t, cells=0, area=0.0, components=0, largest=0, largest_area=0.0)
            )
            continue
        main, n = largest(q)
        all_area, _ = measure(x, q)
        area, _ = measure(x, main)
        rows.append(
            dict(
                threshold=t,
                cells=int(q.sum()),
                area=all_area,
                components=int(n),
                largest=int(main.sum()),
                largest_area=area,
            )
        )
        del q, main
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chart", type=Path, help="chart.npz from unroll")
    parser.add_argument("out", type=Path, help="New directory for clearance results")
    parser.add_argument(
        "--fetch", type=Path, required=True, help="Cache for registered Vesuvius surfaces"
    )
    parser.add_argument(
        "--atlas", type=Path, required=True, help="Cache for ATLAS-15k shards 0 to 4"
    )
    parser.add_argument("--build", action="store_true", help="Compile clearance.cpp in place")
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Use a new directory")
    if args.build:
        build()
    v = Scan(139, args.fetch, online=True)
    with np.load(args.chart, allow_pickle=False) as row:
        x = row["radius2"]
        z0 = int(row["z0"])
        start = int(row["start"])
        ctr = row["ctr"]
    if x.ndim != 2 or len(x) % 96 or z0 % 192 or ctr.shape != (2,):
        raise ValueError("Unexpected chart")
    steps = range(z0, z0 + len(x) * 2, 192)
    result = {}
    args.out.mkdir(parents=True)
    with TemporaryDirectory(dir=args.out) as folder:
        root = Path(folder)
        result["registered"] = partition(root, (q for q, _ in meshes(v)), "known", steps)
        result["atlas"] = partition(root, catalog(v, args.atlas), "atlas", steps)
        print(result, flush=True)
        d = distances(root, x, z0, start, ctr)
    lower = cell_bound(x, d)
    del d
    np.save(args.out / "bound.npy", lower)
    result["cm2"] = summary(x, lower)
    report = json.dumps(result, indent=2, allow_nan=False)
    (args.out / "report.json").write_text(report + "\n", encoding="utf-8")
    print(report)


if __name__ == "__main__":
    main()
