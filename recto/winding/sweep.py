"""Trace multiple sheets of PHerc. 139 directly from the public M7 field, one block at a time."""

import argparse
import ctypes as C
import hashlib
import json
import subprocess
import time
from pathlib import Path

import numpy as np
from numcodecs import blosc
from scipy.ndimage import find_objects, label

from recto.stack.input import Scan

from .polar import Polar, build, motion, quads
from .restore import inputs
from .solver import incident
from .unroll import area_cosine, export

LIB = Path(__file__).with_name("ring_kernel.so")
SAMPLE = np.dtype([("c", "i4"), ("z", "i2"), ("r", "i2")])
WIDTH = 4096
CENTER = (3100, 3450)
LEFT = 240
RIGHT = 2320
MIN_RUNS = 384


def clusters(x, prior, minimum=MIN_RUNS, hand=-1):
    if x.dtype != np.uint8 or x.ndim != 3 or not x.flags.c_contiguous:
        raise ValueError("Check input")
    raw = None
    bins = 0
    if prior is not None:
        prior = np.ascontiguousarray(prior, dtype=np.float32)
        if prior.ndim != 2 or len(prior) != x.shape[1] or not np.isfinite(prior).all():
            raise ValueError("Check motion")
        raw = prior.ctypes.data
        bins = prior.shape[1]
    fn = C.CDLL(str(LIB.resolve())).clusters
    p, n = C.c_void_p, C.c_int
    fn.argtypes = [n, n, n, p, p, n, n, n, n, C.POINTER(p), C.POINTER(p), C.POINTER(n)]
    fn.restype = n
    data, offset, count = p(), p(), n()
    k = fn(
        *x.shape,
        x.ctypes.data,
        raw,
        bins,
        40,
        hand,
        minimum,
        C.byref(data),
        C.byref(offset),
        C.byref(count),
    )
    if k < 0:
        raise ValueError(f"Bad run graph ({k})")
    if k == 0:
        return count.value, np.zeros(1, "i4"), np.empty(0, SAMPLE)
    starts = np.ctypeslib.as_array(C.cast(offset, C.POINTER(n)), shape=(k + 1,)).copy()
    a = np.ctypeslib.as_array(C.cast(data, C.POINTER(n)), shape=(int(starts[-1]) * 2,)).copy()
    return count.value, starts, a.view(SAMPLE)


def material(v, start):
    a = Polar(CENTER, (LEFT + RIGHT) // 2, (RIGHT - LEFT) // 2, m=WIDTH)
    return a.material(v, start)[0]


def estimate(x):
    # Cross-correlation with enough cyclic context for the truncated Gaussian.
    pieces = []
    for i in range(0, WIDTH, 256):
        angle = np.arange(i - 32, i + 256 + 32) % WIDTH
        sub = x[:, angle]
        pieces.append(motion(sub)[32:-32].copy())
    return np.vstack(pieces)


def make_grid(data, depth):
    j0 = int(data["c"].min())
    a = int(data["c"].max()) - j0 + 1
    x = np.full((depth, a), -1, "i2")
    x[data["z"], data["c"] - j0] = data["r"] + 2 * LEFT
    return j0, x


def support(x, prior, start):
    ok = x > 0
    v = ok[1:] & ok[:-1] & (abs(x[1:] - x[:-1]) > 4)
    h = ok[:, 1:] & ok[:, :-1] & (abs(x[:, 1:] - x[:, :-1]) > 8)
    if prior is not None:
        i, j = np.where(ok[:, 1:] & ok[:, :-1])
        a, b = x[i, j], x[i, j + 1]
        k = np.minimum(prior.shape[1] - 1, (a + b - 4 * LEFT) // 160)
        h[i, j] |= abs((b - a) * 0.5 - prior[(j + start) % WIDTH, k]) > 2.25
    ok[1:] &= ~v
    ok[:-1] &= ~v
    ok[:, 1:] &= ~h
    ok[:, :-1] &= ~h
    bad = (area_cosine(x)[1] < 0.1) & quads(ok)
    ok &= ~incident(bad)
    return ok


def split(x, j0, i0=0, threshold=384):
    # A vertex mask can accidentally recreate a face from another component
    # if adjacent pieces touch at corners. Drop such cells before saving.
    f = quads(x > 0)
    ids, n = label(f)
    if n == 0:
        return
    sizes = np.bincount(ids.ravel())
    bounds = find_objects(ids)
    for k in np.flatnonzero(sizes[1:] >= threshold) + 1:
        row, col = bounds[k - 1]
        a = ids[row, col] == k
        keep = incident(a)
        r = x[row.start : row.stop + 1, col.start : col.stop + 1].copy()
        r[~keep] = -1
        extra = quads(keep) & ~a
        z, c = i0 + row.start, j0 + col.start
        if extra.any():
            r[:-1, :-1][extra] = -1
            yield from split(r, c, z, threshold)
        else:
            yield z, c, r, a


def local(x, nodes, ptr, prior):
    for g, (start, stop) in enumerate(zip(ptr, ptr[1:])):
        j, r = make_grid(nodes[start:stop], x)
        r[~support(r, prior, j)] = -1
        yield from split(r, j)


def write(out, z, depth, ptr, data, prior):
    folder = out / f"z{z:05d}"
    folder.mkdir(exist_ok=True, parents=True)
    table = []
    for i, (r, c, x, f) in enumerate(local(depth, data, ptr, prior)):
        ar, ca = area_cosine(x)
        assert np.min(ca[f]) >= 0.1
        packed = blosc.compress(
            np.ascontiguousarray(x, dtype="<i2"), cname=b"zstd", clevel=3, shuffle=blosc.BITSHUFFLE
        )
        fn = folder / f"{i:04d}.blosc"
        fn.write_bytes(packed)
        table.append(
            dict(
                row=int(r),
                start=int(c),
                shape=list(x.shape),
                vertices=int((x > 0).sum()),
                cells=int(f.sum()),
                area=float(ar[f].sum(dtype="f8") * 0.0009362**2),
                min_cosine=round(float(ca[f].min()), 5),
                radius_sha256=hashlib.sha256(x).hexdigest(),
            )
        )
    return table


def tile(v, out, z):
    t = time.monotonic()
    x = material(v, z)
    prior = estimate(x)
    total, ptr, data = clusters(x, prior)
    count = len(x)
    del x
    table = write(out, z, count, ptr, data, prior)
    meta = dict(
        z=z,
        graph_nodes=total,
        retained=len(data),
        graphs=len(ptr) - 1,
        count=len(table),
        cells=sum(a["cells"] for a in table),
        vertices=sum(a["vertices"] for a in table),
        area=sum(a["area"] for a in table),
        seconds=round(time.monotonic() - t, 3),
    )
    tmp = out / f"slab{z:05d}.tmp"
    tmp.write_text(json.dumps(dict(**meta, items=table), allow_nan=False) + "\n")
    tmp.replace(tmp.with_suffix(".json"))
    return meta


def read(path, info):
    a = blosc.decompress(path.read_bytes())
    if hashlib.sha256(a).hexdigest() != info["radius_sha256"]:
        raise ValueError("Check geometry")
    return np.frombuffer(a, dtype="<i2").reshape(info["shape"])


def compile_sweep():
    build()
    subprocess.run(
        [
            "c++",
            "-O3",
            "-std=c++17",
            "-ffp-contract=off",
            "-fPIC",
            "-shared",
            str(LIB.with_name("rings.cpp")),
            "-o",
            str(LIB),
        ],
        check=True,
    )


def pieces(root, z):
    table = json.loads((root / f"slab{z:05d}.json").read_text())
    if table["z"] != z or len(table["items"]) != table["count"]:
        raise ValueError("Check block height or count")
    for i, rec in enumerate(table["items"]):
        yield int(i), rec, root / f"z{z:05d}" / f"{i:04d}.blosc"


def save_largest(out, z, number):
    eligible = sorted(pieces(out, z), key=lambda t: -t[1]["area"])
    path = out / f"example-{z:05d}"
    path.mkdir()
    result = []
    for i, meta, src in eligible[:number]:
        x = read(src, meta)
        dest = path / f"surface-{i:04d}.tifxyz"
        digest = export(dest, x, z + 2 * meta["row"], meta["start"], np.asarray(CENTER))
        result.append(dict(segment=dest.name, area_cm2=meta["area"], xyz_sha256=digest))
    (path / "table.json").write_text(json.dumps(result, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    inputs(parser)
    parser.add_argument("--build", action="store_true")
    parser.add_argument("--start", type=int, default=4992)
    parser.add_argument("--blocks", type=int, default=1)
    parser.add_argument(
        "--export", type=int, default=0, help="Also emit this many local TIFXYZ examples per block"
    )
    args = parser.parse_args()
    v = Scan(139, args.fetch or args.offline, online=args.fetch is not None, m7=args.m7)
    if (
        args.start % 192
        or args.start < 0
        or args.blocks < 1
        or args.start + 192 * args.blocks > v.shape[0]
        or args.export < 0
    ):
        parser.error(
            "Use complete 192-slice blocks aligned with the scan and a nonnegative export count"
        )
    if args.build:
        compile_sweep()
    args.out.mkdir(exist_ok=True, parents=True)
    for z in range(args.start, args.start + 192 * args.blocks, 192):
        f = args.out / f"slab{z:05d}.json"
        if not f.exists():
            meta = tile(v, args.out, z)
        else:
            meta = json.loads(f.read_text())
            del meta["items"]
        print(json.dumps(meta, allow_nan=False), flush=True)
        if args.export:
            save_largest(args.out, z, args.export)


if __name__ == "__main__":
    main()
