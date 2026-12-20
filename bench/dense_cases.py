"""Pinned fine-grid repair crops from ATLAS. No fitted surfaces are inputs."""

import hashlib
import itertools
import json
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pyarrow.parquet as pq

from bench.sources import _SHARDS, _obtain, _row_grid
from scroll_layers.scan import NativeScan

DIGEST = {
    55: "48a18a969b0f27da23bdc1224e819e990036932e8bda30539448d995074b2053",
    107: "50b00f867a81fd42189a1e72b7f7c914d0b5dae4750ccd4e61bb2fee46cff184",
}


def fingerprint(plan):
    data = json.dumps(plan, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n"
    return hashlib.sha256(data.encode()).hexdigest()


class Corpus:
    """Verify each parquet shard once per invocation."""

    def __init__(self, cache, fetch=False):
        self.cache = cache
        self.fetch = fetch
        self.paths = {}

    def shard(self, n):
        if n not in self.paths:
            spec = _SHARDS[f"data/train-{n:05}-of-00018.parquet"]
            self.paths[n] = _obtain(self.cache, spec, self.fetch)
        return self.paths[n]

    def rows(self, numbers=None, only=None):
        for n in range(18) if numbers is None else numbers:
            with pq.ParquetFile(self.shard(n)) as ds:
                infos = ds.read(columns=["id", "scroll", "scan", "3DINK_PRIZE_ALLOWED"]).to_pylist()
                valid = {
                    j
                    for j, t in enumerate(infos)
                    if (only is None or t["scroll"] in only) and t["3DINK_PRIZE_ALLOWED"]
                }
                if not valid:
                    continue
                base = 0
                for batch in ds.iter_batches(columns=["x", "y", "z"], batch_size=16):
                    for j in range(len(batch)):
                        if base + j in valid:
                            yield n, base + j, infos[base + j], _row_grid(batch, j)
                    base += len(batch)

    def development(self):
        """Match the two published ScrollJoin recovery cohorts (shard 12)."""
        numbers, names, count, side = [12], ["PHerc0841", "PHerc0846B"], 20, 55
        bank = {s: [] for s in names}
        d = side // 2
        for file, j, m, grid in self.rows(numbers, names):
            h, w = grid.shape[:2]
            r, c = h // 2, w // 2
            if min(r, c) <= d:
                continue
            tile = grid[r - d : r + d + 1, c - d : c + d + 1].copy()
            if (tile < 0).any() or not np.isfinite(tile).all():
                continue
            boundary = np.concatenate([tile[0], tile[-1], tile[:, 0], tile[:, -1]], axis=0)
            lo = np.floor(boundary.min(0)).astype(int) - 24
            hi = np.ceil(boundary.max(0)).astype(int) + 25
            tag = hashlib.sha256(m["id"].encode()).hexdigest()[:20]
            bank[m["scroll"]].append((tag, lo, hi, tile, m, file, j))
        chosen = {}
        for s, opts in bank.items():
            result = []
            for item in sorted(opts, key=lambda x: x[0]):
                if any(np.all((item[1] < x[2]) & (x[1] < item[2])) for x in result):
                    continue
                result.append(item)
                if len(result) >= count:
                    break
            chosen[s] = result
        return chosen

    def subset(self, side=55, limit=20, prior=None):
        """Fixed-size intact ATLAS windows, well separated within each scan."""
        # Keep both ScrollJoin groups out of the selection.
        exclude = self.development()
        seen = defaultdict(list)
        for k, items in exclude.items():
            seen[k].extend((a, b) for _, a, b, *_ in items)
        if prior:
            for record in prior:
                seen[record["scroll"]].append((np.array(record["lo"]), np.array(record["hi"])))
        eligible = defaultdict(list)
        r = side // 2
        for n, j, meta, xyz in self.rows():
            y, x = np.array(xyz.shape[:2]) // 2
            if min(x, y) <= r:
                continue
            tile = xyz[y - r : y + r + 1, x - r : x + r + 1]
            if (tile <= 0).any() or not np.isfinite(tile).all():
                continue
            # The crop boundary alone determines the public CT window.
            bound = np.vstack((tile[[0, -1]].reshape(-1, 3), tile[:, [0, -1]].reshape(-1, 3)))
            start = np.floor(bound.min(0)).astype(int) - 24
            stop = np.ceil(bound.max(0)).astype(int) + 25
            if np.any(start < 0) or np.any(stop <= start) or np.prod(stop - start) > 48000000:
                continue
            tag = hashlib.sha256((f"SL/repair/{side}/" + meta["id"]).encode()).hexdigest()[:20]
            eligible[meta["scroll"]].append((tag, n, j, start, stop, meta["scan"]))
        plan = []
        for s, opts in sorted(eligible.items()):
            chosen = 0
            for tag, n, j, lo, hi, url in sorted(opts, key=lambda x: x[0]):
                if any(np.all((a < hi) & (lo < b)) for a, b in seen[s]):
                    continue
                plan.append(
                    dict(
                        scroll=s,
                        side=side,
                        hash=tag,
                        shard=n,
                        row=j,
                        lo=lo.tolist(),
                        hi=hi.tolist(),
                        scan=url,
                    )
                )
                seen[s].append((lo, hi))
                chosen += 1
                if chosen >= limit:
                    break
        return plan

    def plan(self, side):
        if side == 0:
            choices = self.development()
            return [
                dict(
                    scroll=s,
                    side=55,
                    hash=tag,
                    shard=n,
                    row=j,
                    lo=a.tolist(),
                    hi=b.tolist(),
                    scan=m["scan"],
                    pilot=True,
                )
                for s, opts in choices.items()
                for tag, a, b, _, m, n, j in opts
            ]
        if side not in DIGEST:
            raise ValueError("Invalid cohort")
        history = []
        for size, count in ((55, 20), (107, 6)):
            cases = self.subset(size, count, history)
            if fingerprint(cases) != DIGEST[size]:
                raise ValueError(f"Different selection at size {size}")
            if side == size:
                return cases
            history.extend(cases)
        raise ValueError("No matching cohort")

    def tiles(self, plan):
        refs = {(e["shard"], e["row"]): e for e in plan}
        for shard_idx in sorted(set(k[0] for k in refs)):
            pending = {j: x for (f, j), x in refs.items() if f == shard_idx}
            with pq.ParquetFile(self.shard(shard_idx)) as ds:
                offset = 0
                for batch in ds.iter_batches(columns=["x", "y", "z", "id"], batch_size=16):
                    for i in range(len(batch)):
                        item = pending.get(offset + i)
                        if item is None:
                            continue
                        xyz = _row_grid(batch, i)
                        side = item["side"]
                        prefix = "" if item.get("pilot") else f"SL/repair/{side}/"
                        tag = hashlib.sha256(
                            (prefix + batch.column(3)[i].as_py()).encode()
                        ).hexdigest()[:20]
                        if tag != item["hash"]:
                            raise ValueError("ATLAS row mismatch")
                        r = side // 2
                        y, x = np.array(xyz.shape[:2]) // 2
                        cut = xyz[y - r : y + r + 1, x - r : x + r + 1].copy()
                        origin = np.array(item["lo"])
                        end = np.array(item["hi"])
                        yield item, origin, end, cut
                    offset += len(batch)

    def block(self, url, lo, hi, workers=6):
        scan = NativeScan(url, self.cache, fetch=self.fetch, workers=workers)
        start = lo[::-1]
        stop = hi[::-1]
        if (start < 0).any() or (stop > scan.shape).any() or np.prod(stop - start) > 48000000:
            raise ValueError((lo, hi))
        out = np.zeros(stop - start, np.uint8)
        keys = list(
            itertools.product(
                *[range(int(a // 128), int((b - 1) // 128) + 1) for a, b in zip(start, stop)]
            )
        )

        def fill(block):
            scan._ensure(block)
            origin = np.asarray(block) * 128
            y = np.maximum(origin, start)
            x = np.minimum(origin + 128, stop)
            cut = lambda o: tuple(slice(a, b) for a, b in zip(y - o, x - o))
            raw = np.fromfile(scan._path(block), dtype=np.uint8).reshape((128,) * 3)
            out[cut(start)] = raw[cut(origin)]

        with ThreadPoolExecutor(max_workers=workers) as pool:
            list(pool.map(fill, keys))
        return out
