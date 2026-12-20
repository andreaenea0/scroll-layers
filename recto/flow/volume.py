"""Read level-zero CT and M7 blocks near a proposed strip."""

import itertools
import json
import os
import time
import urllib.error
import urllib.request
import uuid
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from numcodecs import blosc
from scipy.ndimage import map_coordinates

BUCKET = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/"
KEYS = {
    "raw": "PHerc0139/volumes/20250728140407-9.362um-1.2m-113keV-masked.zarr",
    "m7": "PHerc0139/representations/predictions/surfaces/"
          "20250728140407-surface-20260413222639-surface-m7-L0-th0.2.zarr",
}
SHAPE = (20974, 6621, 6621)
TILE = {"raw": 128, "m7": 192}


def download(key, n=None):
    """Treat only a missing data key explicitly identified by S3 as fill."""
    for attempt in range(3):
        try:
            try:
                with urllib.request.urlopen(BUCKET + key, timeout=40) as response:
                    limit = (n ** 3 if n else 0) + 131072
                    data = response.read(limit + 1)
                    if len(data) > limit:
                        raise ValueError("Unexpected block size")
            except urllib.error.HTTPError as error:
                if n is None or error.code != 404:
                    raise
                detail = error.read(8192)
                if (b"<Code>NoSuchKey</Code>" not in detail or
                        ("<Key>" + key + "</Key>").encode() not in detail):
                    raise
                data = bytes(n ** 3)
                if n == TILE["m7"]:
                    data = blosc.compress(data, typesize=1, cname=b"zstd", clevel=1, shuffle=1)
            if n:
                decode(data, n)
            return data
        except (OSError, ValueError):
            if attempt == 2:
                raise
            time.sleep(1 + attempt)


def decode(data, n):
    if n == TILE["m7"]:
        if len(data) < 16 or int.from_bytes(data[4:8], "little") != n ** 3:
            raise ValueError("Unexpected Blosc block")
        data = blosc.decompress(data)
    if len(data) != n ** 3:
        raise ValueError("Truncated volume block")
    return np.frombuffer(data, dtype=np.uint8).reshape((n, n, n))


class Volumes:
    """A download cache in public bucket layout or local complete Zarr roots."""

    keys = KEYS
    shape = SHAPE

    def __init__(self, cache, online=False, m7=None, ct=None):
        self.cache = Path(cache)
        self.online = online
        self.local = {"m7": m7, "raw": ct}
        self.used = {}

    def read(self, kind, name):
        key = self.keys[kind] + "/0/" + name
        n = None if name == ".zarray" else TILE[kind]
        root = self.local[kind]
        if root:
            path = Path(root) / "0" / name
            if n and not path.exists():
                # Explicit local roots are complete sparse Zarr volumes.
                return None
        else:
            path = self.cache / key
        if path.is_file():
            return path.read_bytes()
        if root or not self.online:
            raise FileNotFoundError("Missing " + str(path))
        data = download(key, n)
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_name(path.name + "." + uuid.uuid4().hex + ".partial")
        tmp.write_bytes(data)
        os.replace(tmp, path)
        return data

    def validate(self, kind):
        meta = json.loads(self.read(kind, ".zarray"))
        expected = {
            "chunks": [TILE[kind]] * 3, "dtype": "|u1", "fill_value": 0,
            "order": "C", "filters": None, "shape": list(self.shape),
            "zarr_format": 2, "dimension_separator": "/",
        }
        compressor = meta.get("compressor")
        if (any(k not in meta or meta[k] != value for k, value in expected.items()) or
                (kind == "raw" and compressor is not None) or
                (kind == "m7" and (compressor or {}).get("id") != "blosc")):
            raise ValueError("Unexpected native volume layout for " + kind)

    def sample(self, kind, xyz):
        if kind not in self.used:
            self.validate(kind)
            self.used[kind] = set()
        flat = xyz.reshape(-1, 3)[:, ::-1]
        if not np.isfinite(flat).all() or np.min(flat) < 0 or np.any(flat.max(0) >= np.array(self.shape) - 1):
            raise ValueError("Profile extends outside the scan")
        result = np.empty(len(flat), dtype=np.float32)
        # 384 contains an integer number of both types of source tile.
        tile = np.floor(flat / 384).astype(int)
        keys = (tile[:, 0] * 1000 + tile[:, 1]) * 1000 + tile[:, 2]
        order = np.argsort(keys, kind="stable")
        with ThreadPoolExecutor(max_workers=4) as pool:
            for index in np.split(order, np.flatnonzero(np.diff(keys[order])) + 1):
                result[index] = self.sample_patch(kind, flat[index], pool)
        return result.reshape(xyz.shape[:-1])

    def sample_patch(self, kind, positions, pool):
        n = TILE[kind]
        start = np.floor(positions.min(axis=0)).astype(int)
        stop = np.floor(positions.max(axis=0)).astype(int) + 2
        patch = np.empty(stop - start, dtype=np.uint8)

        def copy_block(zyx):
            name = "/".join(str(v) for v in zyx)
            data = self.read(kind, name)
            origin = n * np.array(zyx)
            lo, hi = np.maximum(start, origin), np.minimum(stop, origin + n)
            dst = tuple(slice(a, b) for a, b in zip(lo - start, hi - start))
            src = tuple(slice(a, b) for a, b in zip(lo - origin, hi - origin))
            patch[dst] = 0 if data is None else decode(data, n)[src]
            return name

        cells = itertools.product(*(range(lo, hi + 1)
                                    for lo, hi in zip(start // n, (stop - 1) // n)))
        self.used[kind].update(pool.map(copy_block, cells))
        return map_coordinates(patch, (positions - start).T, order=1, output=np.float32)
