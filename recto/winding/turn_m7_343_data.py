# SPDX-License-Identifier: MIT
"""Download the public, fixed CT and M7 blocks for one PHerc. 343 test region."""
import concurrent.futures as cf
import hashlib, http.client, time
from itertools import product
from pathlib import Path
import urllib.request, urllib.error
import numpy as np
from numcodecs import blosc

base = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/"
vol = "PHerc0343/volumes/20250521140437-8.640um-1.2m-116keV-masked.zarr/0/"
m7 = "PHerc0343/representations/predictions/surfaces/20250521140437-surface-20260413222639-surface-m7-L0-th0.2.zarr/0/"
CT_META = "da501230c845ddebe3317941e12a90452f7f14c75f75b1e34ee43c1133c613e4"
M7_META = "e2ec7c9d42f499c4c37291f1e521b1fa0a08882f5854006da47136aee485e8fa"


def keys(z0, w):
    if z0 not in (10016, 10272, 10528):
        raise ValueError(z0)
    margin = 32 if w == 128 else 0
    return list(
        product(
            range((z0 - margin) // w, (z0 + 192 + margin - int(w == 128)) // w + 1),
            range(3328 // w, 5247 // w + 1),
            range(3840 // w, 6143 // w + 1),
        )
    )


def read(part, w=0):
    size = w**3
    for j in range(10):
        try:
            with urllib.request.urlopen(base + part, timeout=60) as f:
                if f.status != 200:
                    raise ValueError("Check HTTP status")
                b = f.read(size + 16384)
            if w == 0:
                return b
            if w == 192:
                if int.from_bytes(b[4:8], "little") != size:
                    raise ValueError("M7 shape")
                b = blosc.decompress(b)
            if len(b) == size:
                return b
        except urllib.error.HTTPError as e:
            if e.code == 404 and w:
                msg = e.read(2000)
                if b"<Code>NoSuchKey</Code>" in msg and ("<Key>" + part + "</Key>").encode() in msg:
                    return bytes(size)
            if e.code in (400, 401, 403, 404):
                raise
        except (OSError, http.client.IncompleteRead):
            pass
        time.sleep(min(30, 2**j))
    raise RuntimeError(part)


def store(path, b):
    if path.exists():
        raise FileExistsError(path)
    path.parent.mkdir(exist_ok=True, parents=True)
    t = path.with_suffix(".partial")
    with t.open("wb") as f:
        f.write(b)
    t.replace(path)


def fetch(root, z0):
    """Save 540 full CT blocks and the 53 distinct M7 planes used by the solver."""
    blosc.set_nthreads(1)
    zs = np.r_[z0 + np.arange(49) * 4, z0 + np.array([94, 95, 97, 98])]
    root.mkdir(exist_ok=True, parents=True)
    for pre, width, meta in [(vol, 128, CT_META), (m7, 192, M7_META)]:
        if hashlib.sha256(read(pre + ".zarray")).hexdigest() != meta:
            raise ValueError("Check Zarr metadata")
        tasks = keys(z0, width)

        def one(key):
            k = "/".join(map(str, key))
            if width == 128:
                dest = root / "raw" / k
                if dest.exists():
                    if dest.stat().st_size != 128**3:
                        raise ValueError(k)
                    return
                store(dest, read(pre + k, 128))
            else:
                dest = root / "m7" / (k + ".npz")
                iz = np.flatnonzero(zs // 192 == key[0])
                if dest.exists():
                    with np.load(dest) as f:
                        if not np.array_equal(f["planes"], iz):
                            raise ValueError(k)
                    return
                b = read(pre + k, 192)
                raw = np.frombuffer(b, "u1").reshape((192,) * 3)
                dest.parent.mkdir(exist_ok=True, parents=True)
                t = dest.with_suffix(".partial")
                with t.open("wb") as f:
                    np.savez_compressed(
                        f, planes=iz, x=raw[zs[iz] % 192], digest=hashlib.sha256(b).hexdigest()
                    )
                t.replace(dest)

        with cf.ThreadPoolExecutor(5) as pool:
            for i, _ in enumerate(pool.map(one, tasks)):
                if (i + 1) % 100 == 0 or i + 1 == len(tasks):
                    print(z0, width, i + 1, flush=True)


def m7data(root, z0):
    out = np.zeros((53, 1920, 2304), dtype="u1")
    digest = hashlib.sha256()
    for key in keys(z0, 192):
        p = root / "m7" / ("/".join(map(str, key)) + ".npz")
        y, x = key[1] * 192 - 3328, key[2] * 192 - 3840
        with np.load(p) as d:
            lo, hi = max(y, 0), min(y + 192, 1920)
            out[d["planes"], lo:hi, x : x + 192] = d["x"][:, lo - y : hi - y]
            digest.update(bytes.fromhex(str(d["digest"])))
    return out, digest.hexdigest()


if __name__ == "__main__":
    import sys

    for arg in sys.argv[2:]:
        fetch(Path(sys.argv[1]) / arg, int(arg))
