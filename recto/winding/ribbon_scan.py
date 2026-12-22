# SPDX-License-Identifier: MIT
"""Fit a five-mark chart on PHerc. 846B and cache the native CT near it."""
from pathlib import Path
import numpy as np, sys, json, time, os, urllib.request, urllib.error, http.client, hashlib, shutil
import concurrent.futures as cf
from itertools import product
from . import ribbon_graph as flow
from concurrent.futures import ThreadPoolExecutor

URL = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0846B/volumes/20250804142305-9.362um-1.2m-113keV-masked.zarr/"
# ZYX aligned to 512-voxel slabs
BOX = {"top": ((6144, 2048, 1536), (7680, 4096, 5632))}


def read(key, limit):
    for j in range(160):
        try:
            with urllib.request.urlopen(URL + key, timeout=50) as r:
                if r.status != 200:
                    raise ValueError(r.status)
                b = r.read(limit + 1)
                if len(b) <= limit:
                    return b
                raise ValueError([key, "oversize"])
        except urllib.error.HTTPError as e:
            if e.code == 404 and ".z" not in key:
                err = e.read(2500)
                literal = "<Key>" + (URL + key).split(".com/")[-1] + "</Key>"
                if b"<Code>NoSuchKey</Code>" in err and literal.encode() in err:
                    return None
            if e.code in [400, 401, 403, 404]:
                raise
            if j in [0, 6, 20, 40, 90]:
                print(key, e.code, time.strftime("%H:%M:%S"), flush=True)
        except (OSError, http.client.IncompleteRead):
            pass
        time.sleep(min(38, 3 * 2 ** min(4, j)))
    raise RuntimeError(key)


def loadmeta(root, level):
    path = root / ("level" + str(level) + "-meta.json")
    if not path.exists():
        a = read(str(level) + "/.zarray", 24576)
        if (
            hashlib.sha256(a).hexdigest()
            != "2368b8fcb42c01e70daff029489218e38dc7d864052f842ab140af501d4aaef3"
        ):
            raise ValueError("Check L2 metadata")
        path.write_bytes(a)
    raw = path.read_bytes()
    if (
        hashlib.sha256(raw).hexdigest()
        != "2368b8fcb42c01e70daff029489218e38dc7d864052f842ab140af501d4aaef3"
    ):
        raise ValueError("Check L2 metadata")
    return json.loads(raw)


def init(root, name, level=2):
    if name not in BOX:
        raise ValueError(name)
    d = loadmeta(root, level)
    shape = np.array(d["chunks"])
    assert (
        d["dtype"] == "|u1"
        and d["order"] == "C"
        and not d.get("filters")
        and d.get("fill_value") in (0, None)
    )
    assert d["dimension_separator"] in [".", "/"] and np.prod(shape) <= 256**3
    scale = 2**level
    lo, hi = np.array(BOX[name]) // scale
    tasks = list(product(*(range(a // k, (b - 1) // k + 1) for a, b, k in zip(lo, hi, shape))))
    folder = root / "coarse"
    folder.mkdir(exist_ok=True)
    print("CT", name, lo, hi, shape, len(tasks), flush=True)

    def fetch(ind):
        k = d["dimension_separator"].join(map(str, ind))
        f = folder / (str(level) + "-" + "-".join(map(str, ind)) + ".raw")
        exp = int(np.prod(shape))
        if f.exists():
            if f.stat().st_size != exp:
                raise ValueError(str(f))
            return ind
        if shutil.disk_usage(folder).free < exp + (65 << 20):
            raise MemoryError("reserve")
        a = read(str(level) + "/" + k, exp + 100000)
        if a is None:
            a = bytes(exp)
        elif d.get("compressor") is not None:
            import numcodecs

            a = numcodecs.get_codec(d["compressor"]).decode(a)
        if len(a) != exp:
            raise ValueError([len(a), exp])
        f.with_suffix(".partial").write_bytes(a)
        f.with_suffix(".partial").replace(f)
        return ind

    with cf.ThreadPoolExecutor(3) as pool:
        for i, k in enumerate(pool.map(fetch, tasks)):
            if (i + 1) % 10 == 0 or i == len(tasks) - 1:
                print(i + 1, k, flush=True)


def load(root, name, level=2):
    d = loadmeta(root, level)
    shape = np.array(d["chunks"])
    scale = 2**level
    lo, hi = np.array(BOX[name]) // scale
    array = np.empty(hi - lo, "u1")
    for ind in product(*(range(a // k, (b - 1) // k + 1) for a, b, k in zip(lo, hi, shape))):
        f = root / "coarse" / (str(level) + "-" + "-".join(map(str, ind)) + ".raw")
        loc = np.array(ind) * shape
        a = np.maximum(loc, lo)
        b = np.minimum(loc + shape, hi)

        def sl(o):
            return tuple(slice(x, y) for x, y in zip(a - o, b - o))

        array[sl(lo)] = np.memmap(f, "u1", "r", shape=tuple(shape))[sl(loc)]
    return array, lo * scale + (scale - 1) / 2, scale


Z0, Z1 = 6144, 7296
X0, X1 = 1792, 5504
RADIUS = 28


def origin(h, cfg):
    frame = flow.Frame(cfg, 4)
    p = frame.mesh(h)
    x = np.arange(X0, X1)
    y = []
    for row in p[:, ::-1]:
        assert np.min(np.diff(row[:, 2])) > 0.1
        y.append(np.interp(x, row[:, 2], row[:, 1]))
    a = np.stack(y)
    z = np.arange(Z0, Z1)
    ix = (frame.center[0] - z - frame.lo[0]) / 4
    f = np.clip(ix, 0, len(a) - 1)
    i = np.minimum(np.floor(f).astype(int), len(a) - 2)
    return np.rint(a[i] + (a[i + 1] - a[i]) * (f - i)[:, None]).astype("i2") - RADIUS


def chunks(band):
    for i in range(0, len(band), 128):
        for j in range(0, band.shape[1], 128):
            y = band[i : i + 128, j : j + 128]
            a, b = (i + Z0) // 128, (j + X0) // 128
            yield a, b, y, range(int(y.min()) // 128, (int(y.max()) + 2 * RADIUS - 1) // 128 + 1)


def get(triplet):
    key = "0/" + "/".join(map(str, triplet))
    for j in range(150):
        try:
            with urllib.request.urlopen(URL + key, timeout=45) as f:
                if f.status != 200:
                    raise ValueError(f.status)
                b = f.read(128**3 + 1)
            if len(b) == 128**3:
                return b
        except urllib.error.HTTPError as e:
            if e.code == 404:
                error = e.read(2048)
                literal = "<Key>" + (URL + key).split(".com/")[-1] + "</Key>"
                if b"<Code>NoSuchKey</Code>" in error and literal.encode() in error:
                    return bytes(128**3)
            if e.code in (400, 401, 403, 404):
                raise
        except (OSError, http.client.IncompleteRead):
            pass
        if j in (20, 70, 100):
            print("retry", triplet, j, flush=True)
        time.sleep(min(38, 2 ** min(6, j + 1)))
    raise RuntimeError(triplet)


def collect(work, out):
    cfg = json.loads((work / "mid5.json").read_text())
    band = origin(np.load(work / "envelope.npy"), cfg)
    tasks = list(chunks(band))
    print(
        "band",
        band.shape,
        int(band.min()),
        int(band.max()),
        len(tasks),
        "blocks",
        sum(len(t[-1]) for t in tasks),
        flush=True,
    )
    if out is None:
        return
    out.mkdir(exist_ok=True)
    idx = out / "y0.npy"
    if idx.exists():
        assert np.array_equal(np.load(idx), band)
    else:
        np.save(idx, band)

    def one(task):
        a, b, y, rows = task
        dest = out / f"{a}-{b}.npz"
        if dest.exists():
            return False
        if shutil.disk_usage(out).free < 80 * 2**20:
            raise RuntimeError("reserve")
        raw = []
        digest = []
        for r in rows:
            d = get((a, r, b))
            raw.append(np.frombuffer(d, "u1").reshape((128,) * 3))
            digest.append(hashlib.sha256(d).hexdigest())
        vol = np.concatenate(raw, axis=1)
        z, x = np.indices(y.shape)
        yi = y[..., None] - int(rows[0]) * 128 + np.arange(2 * RADIUS, dtype="i2")
        ar = vol[z[..., None], yi, x[..., None]]
        with dest.with_suffix(".partial").open("wb") as f:
            np.savez_compressed(f, raw=ar, first=int(rows[0]), sha256=digest)
        dest.with_suffix(".partial").replace(dest)
        return True

    with ThreadPoolExecutor(4) as pool:
        for i, k in enumerate(pool.map(one, tasks)):
            if i % 10 == 0 or i == len(tasks) - 1:
                print(i + 1, time.strftime("%H:%M:%S"), flush=True)


def fit(work, cache):
    cfg = json.loads((work / "mid5.json").read_text())
    target = work / "graph.npy"
    if target.exists():
        raise FileExistsError(target)
    cache.mkdir(parents=True, exist_ok=True)
    init(cache, "top")
    ct, o, s = load(cache, "top")
    result = flow.fit(ct, o, s, cfg)
    for name in ("initial", "profile", "envelope", "graph"):
        a = result[name]
        with (work / (name + ".npy")).open("xb") as f:
            np.save(f, a)
        print(name, a.shape, hashlib.sha256(a.tobytes()).hexdigest())


def main():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, help="Directory containing mid5.json only for the fit step")
    parser.add_argument(
        "cache", type=Path, help="Path for the public quarter-resolution cache or native band"
    )
    parser.add_argument("--native", action="store_true", help="Fetch the native band after fitting")
    args = parser.parse_args()
    if args.native:
        collect(args.work, args.cache)
    else:
        fit(args.work, args.cache)


if __name__ == "__main__":
    main()
