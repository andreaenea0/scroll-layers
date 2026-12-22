# SPDX-License-Identifier: MIT
"""Plan, fetch and read the complete measured CT field of a flattened chart."""
import argparse, sys, json, time, hashlib
from pathlib import Path
from itertools import product
from functools import lru_cache
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from . import ribbon_scan as native, ribbon_graph as flow, ribbon_flat as flat, ribbon_read as reader

Z0 = 6016
X0 = 1664
SIZE = (1280, 4096)


def footprint(grid):
    # Mark required integer corners in native CT coordinates. Keep the entire
    # y interval so a sample is never interpolated across absent material.
    first = np.full(SIZE, 32767, dtype="i2")
    end = np.zeros(SIZE, dtype="i2")
    count = 0
    start = time.monotonic()
    for i in range(0, grid.shape[0], 32):
        ij = np.moveaxis(np.indices((min(32, grid.shape[0] - i), grid.shape[1])), 0, -1)
        p, n, ok = grid.at(ij + np.array((i, 0)))
        v = p[ok]
        d = n[ok]
        count += len(v)
        for k in range(0, len(v), 12288):
            delta = np.arange(-20.5, 21)
            loc = v[k : k + 12288, None, :] + d[k : k + 12288, None, :] * delta[:, None]
            q = np.floor(loc.reshape(-1, 3)).astype("i4")
            iy = q[:, 1].astype("i2")
            z, x = q[:, 0] - Z0, q[:, 2] - X0
            if (z < 0).any() or (z + 1 >= SIZE[0]).any() or (x < 0).any() or (x + 1 >= SIZE[1]).any():
                raise ValueError([int(z.min()), int(z.max()), int(x.min()), int(x.max())])
            at = z * SIZE[1] + x
            np.minimum.at(first.ravel(), at, iy)
            np.maximum.at(end.ravel(), at, iy + 2)
        if i % 256 == 0:
            print("chart", i, count, round(time.monotonic() - start, 2), flush=True)
    # A query with floor coordinates z and x sees the four z,x corners.
    for a, op in [(first, np.minimum), (end, np.maximum)]:
        a[1:] = op(a[1:], a[:-1])
        a[:, 1:] = op(a[:, 1:], a[:, :-1])
    first[end == 0] = 0
    print(
        "sites",
        count,
        "columns",
        np.sum(end > 0),
        "samples",
        int((end - first).sum()),
        "depth",
        np.max(end - first),
    )
    return first, end


class Extent:
    def __init__(self, src, extent):
        self.src = src
        with np.load(extent) as f:
            self.lo, self.hi = f["lo"], f["hi"]
        if self.lo.shape != SIZE or self.hi.shape != SIZE:
            raise ValueError("Check extent")
        self.base = np.full(SIZE, 20000, dtype="i2")
        self.digest = {}
        if src is None:
            return
        self.base[native.Z0 - Z0 : native.Z1 - Z0, native.X0 - X0 : native.X1 - X0] = np.load(
            src / "y0.npy"
        )
        self.digest = {}
        for i, j, group, keys in native.chunks(
            self.base[native.Z0 - Z0 : native.Z1 - Z0, native.X0 - X0 : native.X1 - X0]
        ):
            with np.load(src / f"{i}-{j}.npz") as f:
                if len(f["sha256"]) != len(keys):
                    raise ValueError("bad catalog")
                for k, sha in zip(keys, f["sha256"]):
                    self.digest[i, k, j] = str(sha)
        if len(self.digest) != 486:
            raise ValueError("Check original cache")

    def tile(self, i, j):
        a, b = i * 128 - Z0, j * 128 - X0
        box = np.s_[a : a + 128, b : b + 128]
        lo, hi, base = self.lo[box], self.hi[box], self.base[box]
        width = int((hi - lo).max())
        y = lo[..., None] + np.arange(width, dtype="i2")
        mask = y < hi[..., None]
        valid = mask & (y >= base[..., None]) & (y < base[..., None] + 2 * native.RADIUS)
        return y, valid, mask & ~valid, base

    def tasks(self):
        for i, j in product(
            range(Z0 // 128, (Z0 + SIZE[0]) // 128), range(X0 // 128, (X0 + SIZE[1]) // 128)
        ):
            y, _, extra, _ = self.tile(i, j)
            for k, n in zip(*np.unique(y[extra] // 128, return_counts=True)):
                yield i, int(k), j, int(n)


def grab(src, dest, extent_file, fetch):
    x = Extent(src, extent_file)
    t = list(x.tasks())
    print(
        "supplement",
        len(t),
        "old blocks",
        sum((i, k, j) in x.digest for i, k, j, n in t),
        "samples",
        sum(n for *_, n in t),
        flush=True,
    )
    if not fetch:
        return
    dest.mkdir(exist_ok=True, parents=True)

    def one(task):
        i, k, j, n = task
        path = dest / f"{i}-{k}-{j}.npz"
        if path.exists():
            with np.load(path) as f:
                if f["values"].shape != (n,):
                    raise ValueError("Check partial")
            return
        d = native.get((i, k, j))
        sha = hashlib.sha256(d).hexdigest()
        if (i, k, j) in x.digest and sha != x.digest[i, k, j]:
            raise ValueError("native source changed")
        raw = np.frombuffer(d, "u1").reshape((128,) * 3)
        y, _, extra, _ = x.tile(i, j)
        a, b, c = np.nonzero(extra & (y // 128 == k))
        v = raw[a, y[a, b, c] % 128, b]
        if len(v) != n:
            raise ValueError("coverage")
        with path.with_suffix(".partial").open("wb") as stream:
            np.savez_compressed(stream, values=v, sha256=sha)
        path.with_suffix(".partial").replace(path)

    with ThreadPoolExecutor(4) as pool:
        for i, _ in enumerate(pool.map(one, t)):
            if (i + 1) % 25 == 0 or i + 1 == len(t):
                print("fetched", i + 1, len(t), time.strftime("%H:%M:%S"), flush=True)


class CompleteBand:
    def __init__(self, src, extra, extent):
        self.x = Extent(src, extent)
        self.extra = extra
        self.sha = dict(self.x.digest)
        self.keys = {}
        for i, k, j, n in self.x.tasks():
            self.keys.setdefault((i, j), []).append(k)
            with np.load(extra / f"{i}-{k}-{j}.npz") as f:
                h = str(f["sha256"])
                if (i, k, j) in self.sha and h != self.sha[(i, k, j)]:
                    raise ValueError("Check hash")
                self.sha[(i, k, j)] = h
                if f["values"].shape != (n,):
                    raise ValueError("Check count")

    @lru_cache(maxsize=20)
    def block(self, i, j):
        y, valid, extra, base = self.x.tile(i, j)
        raw = np.zeros(y.shape, "u1")
        if valid.any():
            a, b, c = np.nonzero(valid)
            with np.load(self.x.src / f"{i}-{j}.npz") as f:
                raw[a, b, c] = f["raw"][a, b, y[a, b, c] - base[a, b]]
        for k in self.keys.get((i, j), []):
            matches = extra & (y // 128 == k)
            with np.load(self.extra / f"{i}-{k}-{j}.npz") as f:
                raw[matches] = f["values"]
            extra[matches] = False
        if extra.any():
            raise ValueError("Missing CT")
        return raw

    def profiles(self, p, n, d):
        low, high = np.min(p, axis=(0, 1)), np.max(p, axis=(0, 1))
        z0 = max(Z0 // 128, int(np.floor((low[0] - 23) / 128)))
        z1 = min((Z0 + SIZE[0]) // 128, int(np.ceil((high[0] + 23) / 128)))
        x0 = max(X0 // 128, int(np.floor((low[2] - 23) / 128)))
        x1 = min((X0 + SIZE[1]) // 128, int(np.ceil((high[2] + 23) / 128)))
        vol = object.__new__(CheckedBand)
        vol.z = z0 * 128
        vol.x = x0 * 128
        box = np.s_[vol.z - Z0 : z1 * 128 - Z0, vol.x - X0 : x1 * 128 - X0]
        vol.y0 = self.x.lo[box]
        vol.y1 = self.x.hi[box]
        width = int((vol.y1 - vol.y0).max())
        if width < 2:
            raise ValueError("Empty region")
        vol.grid = np.zeros((*vol.y0.shape, width), "u1")
        for z in range(z0, z1):
            for x in range(x0, x1):
                i, j = (z - z0) * 128, (x - x0) * 128
                raw = self.block(z, x)
                vol.grid[i : i + 128, j : j + 128, : raw.shape[2]] = raw
        return vol.profiles(p, n, d)


class CheckedBand(reader.Band):
    def _values(self, q):
        z = q[:, 0] - self.z
        y = q[:, 1]
        x = q[:, 2] - self.x
        a, b, c = self.grid.shape
        ok = (z >= 0) & (z <= a - 1) & (x >= 0) & (x <= b - 1) & np.isfinite(y)
        zi = np.clip(np.floor(z).astype("i4"), 0, a - 2)
        xi = np.clip(np.floor(x).astype("i4"), 0, b - 2)
        yi = np.floor(y).astype("i4")
        zf = np.asarray(z - zi, "f")
        xf = np.asarray(x - xi, "f")
        yf = np.asarray(y - yi, "f")
        result = np.zeros(len(q), "f")
        for i, k in ((0, 1 - zf), (1, zf)):
            for j, l in ((0, 1 - xf), (1, xf)):
                w = k * l
                I = zi + i
                J = xi + j
                t = yi - self.y0[I, J]
                stop = self.y1[I, J] - self.y0[I, J]
                ok &= (w == 0) | ((t >= 0) & ((t < stop - 1) | ((t == stop - 1) & (yf == 0))))
                np.clip(t, 0, c - 1, out=t)
                h = self.grid[I, J, t]
                m = self.grid[I, J, np.minimum(t + 1, c - 1)]
                result += w * ((1 - yf) * h + yf * m)
        result[~ok] = np.nan
        return result


def run(src, extra, weights, output, extent_file, graph, cfg, check_only=False):
    if output.exists():
        raise FileExistsError(output)
    start = time.monotonic()
    grid = flat.Map(flow.Frame(cfg, 4), graph)
    quality = grid.audit()
    band = CompleteBand(src, extra, extent_file)
    digest = hashlib.sha256("".join(band.sha[k] for k in sorted(band.sha)).encode()).hexdigest()
    print("CT checks", len(band.sha), digest, "shape", grid.shape, flush=True)
    if check_only:
        original = reader.LocalBand(src) if src is not None else None

        def model(x):
            return np.ones(x.shape[:2], "f")

    else:
        model = reader.load_model(weights)

    def progress(k, calls):
        if k % 10 == 0:
            print("tile", k, calls, round(time.monotonic() - start, 1), flush=True)

    if check_only and original is not None:
        ij = np.moveaxis(np.indices((256, 256)), 0, -1)
        for i, j in [(0, 0), (480, 1280), (grid.shape[0] - 256, grid.shape[1] - 256)]:
            p, n, ok = grid.at(ij + np.array((i, j)))
            x = original.profiles(p, n, reader.DEPTHS)
            y = band.profiles(p, n, reader.DEPTHS)
            m = np.isfinite(x) & ok[..., None]
            if not np.array_equal(x[m], y[m]):
                raise ValueError("Original voxels changed")
            print("trilinear samples matched", int(m.sum()), flush=True)
        del original, x, y
    values, summary = reader.read(band, grid, model, progress)
    if summary["valid"] != summary["sites"]:
        raise ValueError("Missing native support " + str(summary))
    summary.update(
        flat=quality,
        blocks=len(band.sha),
        block_digest=digest,
        seconds=time.monotonic() - start,
        graph=hashlib.sha256(graph.tobytes()).hexdigest(),
    )
    print(json.dumps(summary, allow_nan=False), flush=True)
    if not check_only:
        with output.with_suffix(".partial").open("xb") as f:
            np.savez_compressed(
                f,
                values=values,
                shifts=reader.SHIFTS,
                graph=graph,
                summary=json.dumps(summary, allow_nan=False),
            )
        output.with_suffix(".partial").replace(output)


def main():
    global Z0, X0, SIZE
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, help="Directory containing mid5.json")
    parser.add_argument("graph", type=Path)
    parser.add_argument("cache", type=Path, help="Separate directory for each graph and base cache")
    parser.add_argument(
        "--base", type=Path, help="Optional existing 56-sample native band of the upper rectangle"
    )
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--weights", type=Path)
    parser.add_argument("--check-only", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    cfg = json.loads((args.work / "mid5.json").read_text())
    if cfg["center"] == [4352, 3328, 3584]:
        if args.base is not None:
            raise ValueError("Upper base cache only")
        Z0, X0, SIZE = 3712, 2048, (1280, 3072)
    elif cfg["center"] != [6656, 3072, 3584]:
        raise ValueError("Expected upper or lower chart")
    if args.output is not None and not (args.check_only or args.weights):
        parser.error("Supply weights for inference")
    if args.check_only and args.output is None:
        parser.error("Supply a temporary output name for the support test")
    args.cache.mkdir(exist_ok=True, parents=True)
    graph = np.load(args.graph)
    frame = flow.Frame(cfg, 4)
    if graph.shape != frame.shape or not np.isfinite(graph).all():
        raise ValueError("Check graph")
    h = hashlib.sha256(graph.tobytes() + json.dumps(cfg, sort_keys=True).encode()).hexdigest()
    if args.base is not None:
        origin = np.load(args.base / "y0.npy")
        expected = native.origin(np.load(args.work / "envelope.npy"), cfg)
        if not np.array_equal(origin, expected):
            raise ValueError("Incompatible band")
        h += hashlib.sha256(origin.tobytes()).hexdigest()
    lock = args.cache / "input.sha256"
    if lock.exists():
        if lock.read_text() != h:
            raise ValueError("Use a separate cache for each graph and base band")
    else:
        if any(args.cache.iterdir()):
            raise ValueError("Start with an empty cache")
        lock.write_text(h)
    extent_file = args.cache / "extent.npz"
    if not extent_file.exists():
        grid = flat.Map(frame, graph)
        a, b = footprint(grid)
        with extent_file.with_suffix(".partial").open("wb") as f:
            np.savez_compressed(f, lo=a, hi=b)
        extent_file.with_suffix(".partial").replace(extent_file)
        del a, b, grid
    grab(args.base, args.cache, extent_file, args.fetch)
    if args.output is not None:
        run(args.base, args.cache, args.weights, args.output, extent_file, graph, cfg, args.check_only)


if __name__ == "__main__":
    main()
