# SPDX-License-Identifier: MIT
"""Query the released PHerc. 846B surface scores. No labels or mesh in this step."""
from pathlib import Path
import numpy as np
from numcodecs import blosc
import hashlib, sys, json, urllib.request, urllib.error, http.client, time, shutil
import concurrent.futures as cf
from . import ribbon_scan as native, ribbon_graph as flow, ribbon_read as sample

KEY = "PHerc0846B/representations/predictions/surfaces/20250804142305-surface-20260413222639-surface-m7-L0-th0.2.zarr/0/"
BASE = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/"
W = 192
B = 80


def cube(address):
    path = KEY + "/".join(map(str, address))
    for j in range(150):
        try:
            with urllib.request.urlopen(BASE + path, timeout=50) as f:
                if f.status != 200:
                    raise ValueError(f.status)
                b = f.read(W**3 + 4096)
            if int.from_bytes(b[4:8], "little") == W**3:
                raw = blosc.decompress(b)
                if len(raw) == W**3:
                    return raw
        except urllib.error.HTTPError as e:
            if e.code == 404:
                msg = e.read(2048)
                if b"<Code>NoSuchKey</Code>" in msg and ("<Key>" + path + "</Key>").encode() in msg:
                    return bytes(W**3)
            if e.code in (400, 401, 403):
                raise
        except (OSError, http.client.IncompleteRead):
            pass
        if j in (20, 70, 100):
            print("retry", address, j, flush=True)
        time.sleep(min(38, 3 * 2 ** min(4, j)))
    raise RuntimeError(address)


def check():
    with urllib.request.urlopen(BASE + KEY + ".zarray", timeout=50) as f:
        meta = f.read(4096)
    if (
        hashlib.sha256(meta).hexdigest()
        != "8850ce260ba796387c8493ecd0bd43b490d9ad42328b46d86248471526d93d87"
    ):
        raise ValueError("Check published M7 metadata")


def lower_jobs(f, h):
    z, y, x = np.moveaxis(f.mesh(h), -1, 0)
    if not np.all(f.axes[2] == [0, 1, 0]) or np.any(z % 2 != 0) or np.any(x % 2 != 0):
        raise ValueError("Expected lower chart aligned to native Z and X")
    z, x = z.astype(int), x.astype(int)
    for i in np.unique(z // W):
        for k in np.unique(x // W):
            rows = np.flatnonzero(z[:, 0] // W == i)
            cols = np.flatnonzero(x[0] // W == k)
            loc = np.ix_(rows, cols)
            yield (i, k), loc, z[loc] % W, y[loc], x[loc] % W


def lower(cache, f, h, d):
    jobs = list(lower_jobs(f, h))
    out = np.empty(h.shape + (len(d),), "u1")
    hashes = {}
    key = hashlib.sha256(h.tobytes() + f.center.tobytes() + f.axes.tobytes() + f.uv.tobytes()).hexdigest()

    def one(job):
        (i, k), loc, z, y, x = job
        path = cache / f"lower-{i}-{k}.npz"
        if path.exists():
            with np.load(path) as a:
                if str(a["chart"]) != key:
                    raise ValueError("Check cache geometry")
                return (i, k), loc, a["scores"], a["first"].item(), a["hashes"]
        yy = y[..., None] + d
        j0 = int(np.floor(yy.min()) // W)
        j1 = int((np.floor(yy.max()) + 1) // W)
        hashes = []
        scores = np.zeros(yy.shape, "f4")
        b = np.floor(yy).astype(int)
        frac = (yy - b).astype("f4")
        for j in range(j0, j1 + 1):
            raw = cube((i, j, k))
            hashes.append(hashlib.sha256(raw).hexdigest())
            arr = np.frombuffer(raw, "u1").reshape((W,) * 3)
            for q, w in ((b - j * W, 1 - frac), (b - j * W + 1, frac)):
                r, c, l = np.where((q >= 0) & (q < W))
                scores[r, c, l] += w[r, c, l] * arr[z[r, c], q[r, c, l], x[r, c]]
            del arr, raw
        a = np.rint(scores).astype("u1")
        with path.with_suffix(".partial").open("wb") as fd:
            np.savez_compressed(fd, chart=key, scores=a, first=j0, hashes=hashes)
        path.with_suffix(".partial").replace(path)
        return (i, k), loc, a, j0, hashes

    with cf.ThreadPoolExecutor(3) as pool:
        for index, ((i, k), loc, scores, j, hh) in enumerate(pool.map(one, jobs), 1):
            out[loc] = scores
            for row, sha in enumerate(hh):
                hashes[(i, j + row, k)] = str(sha)
            if index % 10 == 0 or index == len(jobs):
                print(index, len(jobs), len(hashes), flush=True)
    return out, hashes


def start(work, cfg):
    src = np.load(work / "envelope.npy")
    a = native.origin(src, cfg) + native.RADIUS
    low = 1728
    high = 5568
    return np.pad(a, ((0, 0), (native.X0 - low, high - native.X1)), mode="edge")[::2, ::2].copy() - B


def blocks(y0):
    for i, j in np.ndindex(6, 20):
        a, b = i + 32, j + 9
        z = y0[96 * i : 96 * i + 96, 96 * j : 96 * j + 96]
        yield a, b, z, range(z.min() // W, (z.max() + 2 * B - 1) // W + 1)


def prepare(out, y0):
    jobs = list(blocks(y0))
    print("ZXY shape", y0.shape, len(jobs), sum(len(t[-1]) for t in jobs), flush=True)

    a = out / "y0.npy"
    if a.exists():
        assert np.array_equal(np.load(a), y0)
    else:
        np.save(a, y0)

    def take(item):
        i, k, y, indices = item
        f = out / f"{i}-{k}.npz"
        if f.exists():
            return False
        if shutil.disk_usage(out).free < 40 * 2**20:
            raise RuntimeError("Insufficient reserve")
        z, x = np.indices(y.shape)
        yi = y[..., None] + np.arange(2 * B, dtype="i2")
        scores = np.zeros(yi.shape, "u1")
        hashes = []
        for j in indices:
            b = cube((i, j, k))
            hashes.append(hashlib.sha256(b).hexdigest())
            zt = np.frombuffer(b, "u1").reshape((W,) * 3)
            q = yi - j * W
            ok = (q >= 0) & (q < W)
            t = np.where(ok)
            scores[t] = zt[t[0] * 2, q[t], t[1] * 2]
            del t, b, zt
        tmp = f.with_suffix(".partial")
        with tmp.open("wb") as fd:
            np.savez_compressed(fd, scores=scores, hashes=hashes, first=indices[0])
        tmp.replace(f)
        return True

    with cf.ThreadPoolExecutor(3) as pool:
        for i, k in enumerate(pool.map(take, jobs)):
            if (i + 1) % 10 == 0 or i == 0:
                print("done", i + 1, time.strftime("%H:%M:%S"), flush=True)


class Scores(sample.Band):
    def __init__(self, src):
        self.z = 6144 / 2
        self.x = 1728 / 2
        self.y0 = np.load(src / "y0.npy")
        self.grid = np.empty(self.y0.shape + (160,), dtype="u1")
        self.hashes = {}
        for i, k, y, indices in blocks(self.y0):
            with np.load(src / f"{i}-{k}.npz") as f:
                a = (i - 32) * 96
                b = (k - 9) * 96
                self.grid[a : a + 96, b : b + 96] = f["scores"]
                assert indices[0] == f["first"] and len(f["hashes"]) == len(indices)
                for j, h in zip(indices, f["hashes"]):
                    self.hashes[(i, j, k)] = str(h)

    def __call__(self, p):
        return super().__call__(p * np.array([0.5, 1.0, 0.5]))


def upper(cache, f, h, d, work):
    cfg = json.loads((work / "mid5.json").read_text())
    y0 = start(work, cfg)
    prepare(cache, y0)
    ss = Scores(cache)
    a = ss.profiles(f.mesh(h), f.axes[2], d)
    print("available", float(np.isfinite(a).mean()), flush=True)
    return np.rint(np.nan_to_num(a)).astype("u1"), ss.hashes, np.isfinite(a)


def run(work, cache, is_lower):
    if (work / "mchart.npz").exists():
        raise FileExistsError(work / "mchart.npz")
    blosc.set_nthreads(1)
    cache.mkdir(parents=True, exist_ok=True)
    cfg = json.loads((work / "mid5.json").read_text())
    f = flow.Frame(cfg, 4)
    h = np.load(work / "graph.npy")
    if h.shape != f.shape:
        raise ValueError("Check graph")
    d = np.arange(-64, 65, 2)
    if is_lower:
        a, hs = lower(cache, f, h, d)
        available = np.ones(a.shape, dtype=bool)
    else:
        a, hs, available = upper(cache, f, h, d, work)
    digest = hashlib.sha256("".join(hs[k] for k in sorted(hs)).encode()).hexdigest()
    # A missing Zarr key with fill value zero and an explicitly stored all-zero
    # block have the same decoded digest. Flag both for any support analysis.
    zero_digest = hashlib.sha256(bytes(W**3)).hexdigest()
    zero_blocks = np.asarray([k for k in sorted(hs) if hs[k] == zero_digest], dtype="i4").reshape(-1, 3)
    print(
        "complete profiles",
        int(available.all(axis=-1).sum()),
        available.shape[:2],
        "zero source blocks",
        len(zero_blocks),
        flush=True,
    )
    with (work / "mchart.npz").open("xb") as file:
        np.savez_compressed(
            file, p=a, d=d, graph=h, source=digest, in_band=available, zero_blocks_zyx=zero_blocks
        )
    print("M7", len(hs), digest, hashlib.sha256(a.tobytes()).hexdigest(), flush=True)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--lower", action="store_true")
    args = parser.parse_args()
    check()
    run(args.work, args.cache, args.lower)
