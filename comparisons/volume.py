"""Native level-0 rectangular reads from a PublicScan acquisition directory."""
from functools import lru_cache
import hashlib
from itertools import product
import time
import urllib.request

import numpy as np


RAW = 128 ** 3


class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *args, **kw):
        raise ValueError("Refused a CT redirect")


class Volume:
    def __init__(self, scan):
        self.url = scan.base.removesuffix("/0")
        self.root = scan.path
        self.shape = scan.shape
        self.fetched = 0
        self.chunk_sha256 = {}
        self.read_seconds = 0.
        self.read_calls = 0
        self.blocks = lru_cache(maxsize=64)(self._load)

    def _load(self, key):
        path = self.root/key
        if path.is_symlink() or not path.is_file() or path.stat().st_size != RAW:
            raise ValueError(f"Bad raw block {path}")
        raw = path.read_bytes()
        chunk = np.frombuffer(raw, "u1").reshape((128,) * 3)
        h = hashlib.sha256(raw).hexdigest()
        if self.chunk_sha256.setdefault(key, h) != h:
            raise ValueError(f"CT changed during run at {key}")
        return chunk

    def read_region(self, origin, size):
        t = time.perf_counter()
        lo = np.asarray(origin, dtype=np.int64)
        size = np.asarray(size, dtype=np.int64)
        hi = lo + size
        if size.shape != (3,) or not ((size > 0) & (size <= 4096)).all() or int(np.prod(size)) > 2**28:
            raise ValueError('Invalid CT region')
        out = np.zeros(tuple(size), dtype='u1')
        begin, end = np.maximum(0, lo), np.minimum(self.shape, hi)
        for k in product(*(range(int(a // 128), int((b + 127) // 128)) for a, b in zip(begin, end))):
            chunk = self.blocks('.'.join(map(str, k)))
            base = np.asarray(k) * 128
            a, b = np.maximum(begin, base), np.minimum(end, base + 128)
            def selection(p):
                return tuple(slice(i, j) for i, j in zip(a - p, b - p))
            out[selection(lo)] = chunk[selection(base)]
        self.read_seconds += time.perf_counter() - t
        self.read_calls += 1
        return out

    def stats(self):
        return dict(read_s=self.read_seconds, read_calls=self.read_calls,
                    fetched=self.fetched, accessed=len(self.chunk_sha256))
