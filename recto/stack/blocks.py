"""Sample a public native volume or prediction field with an explicit block layout."""

import itertools
import json
import os
import threading
import time
import uuid
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import requests
from numcodecs import blosc
from scipy.ndimage import affine_transform

from recto.flow.volume import BUCKET as S3
from recto.winding.data import sample

_local = threading.local()


class Grid:
    """Read uint8 public Zarr v2 blocks in native ZYX order."""

    def __init__(self, key, cache="cached", workers=6):
        if (
            not key.startswith(("PHerc0139/", "PHerc1447/"))
            or ".." in key
            or "\\" in key
            or "?" in key
            or "#" in key
        ):
            raise ValueError("Unexpected dataset key")
        self.key = key
        self.root = Path(cache) / key
        self.workers = workers
        self.touched = set()
        self.missing = set()
        self.n = None
        h = json.loads(self._file(".zarray", 131072))
        self.shape = tuple(h["shape"])
        n = h["chunks"][0]
        if (
            h["chunks"] != [n, n, n]
            or h["dtype"] != "|u1"
            or h["order"] != "C"
            or h["dimension_separator"] != "/"
            or h.get("filters") is not None
            or h.get("fill_value") != 0
            or not 8 <= n <= 256
        ):
            raise ValueError(h)
        self.n = n
        self.code = (h["compressor"] or {}).get("id")
        if self.code not in {None, "blosc"}:
            raise ValueError(h)

    def _file(self, key, limit):
        p = self.root / key
        if p.is_file():
            return p.read_bytes()
        if not hasattr(_local, "client"):
            _local.client = requests.Session()
        remote = self.key + "/" + key
        for retry in range(5):
            try:
                reply = _local.client.get(S3 + remote, timeout=40)
                if (
                    self.n
                    and reply.status_code == 404
                    and b"<Code>NoSuchKey</Code>" in reply.content
                    and ("<Key>" + remote + "</Key>").encode() in reply.content
                ):
                    self.missing.add(key)
                    return None
                reply.raise_for_status()
                raw = reply.content
                if len(raw) > limit:
                    raise ValueError("Block size")
                if self.n:
                    self.decode(raw)
                p.parent.mkdir(parents=True, exist_ok=True)
                temp = p.with_name(p.name + "." + uuid.uuid4().hex + ".tmp")
                temp.write_bytes(raw)
                os.replace(temp, p)
                return raw
            except (OSError, ValueError, requests.RequestException):
                if retry == 4:
                    raise
                time.sleep(2**retry)

    def decode(self, block):
        if self.code == "blosc":
            if len(block) < 16 or int.from_bytes(block[4:8], "little") != self.n**3:
                raise ValueError("Blosc size")
            block = blosc.decompress(block)
        if len(block) != self.n**3:
            raise ValueError("Block size")
        return np.frombuffer(block, np.uint8).reshape((self.n,) * 3)

    def block(self, pos):
        key = "/".join(map(str, pos))
        self.touched.add(key)
        raw = self._file(key, self.n**3 + 65536)
        return None if raw is None else self.decode(raw)

    def cube(self, start, end, fill=None):
        start, end = np.array(start, dtype=np.int64), np.array(end, dtype=np.int64)
        if (
            (start < 0).any()
            or (end > self.shape).any()
            or (start >= end).any()
            or np.prod(end - start) > 220_000_000
        ):
            raise ValueError((start, end))
        vol = np.empty(end - start, np.uint8)
        n = self.n

        def put(pos):
            b = self.block(pos)
            origin = np.array(pos) * n
            a = np.maximum(origin, start)
            z = np.minimum(origin + n, end)
            new = tuple(map(slice, a - start, z - start))
            if b is None:
                if fill is None:
                    raise FileNotFoundError(pos)
                vol[new] = fill
            else:
                vol[new] = b[tuple(map(slice, a - origin, z - origin))]

        windows = itertools.product(*(range(u // n, (v - 1) // n + 1) for u, v in zip(start, end)))
        with ThreadPoolExecutor(self.workers) as pool:
            list(pool.map(put, windows))
        return vol

    def affine(self, offset, axes, shape, fill=None):
        offset, axes = np.asarray(offset, float), np.asarray(axes, float)
        corners = np.array(list(itertools.product(*[(0, s - 1) for s in shape])))
        points = offset + corners @ axes.T
        start = np.floor(points.min(0)).astype(int)
        end = np.floor(points.max(0)).astype(int) + 2
        vol = self.cube(start, end, fill=fill)
        return affine_transform(
            vol, axes, offset=offset - start, output_shape=shape, order=1, output=np.float32
        )


def coordinates(g, xyz, missing=0):
    """Trilinear sampling in level-specific XYZ coordinates."""

    class Satellite:
        def __init__(self):
            self.used = {}
            self.shape = g.shape

        def validate(self, k):
            pass

        def read(self, kind, key):
            pos = [int(t) for t in key.split("/")]
            block = g.block(pos)
            return block if block is not None else np.full((g.n,) * 3, missing, dtype=np.float32)

    return sample(
        Satellite(), "satellite", xyz, workers=g.workers, tile=g.n, decode_block=lambda b, n: b
    )
