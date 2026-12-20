"""Reconstruct the 180 development prompts from the six development scrolls.

The selection uses ATLAS geometry only, before reading CT or model outputs.
Run development(cache, fetch=True) on an empty cache to verify all 18 shards
(8.61 GB). This returns the start map and writes its reference grids into
cache/reference. Keep development scores separate from the 439 evaluation
starts. See bench.sources for upstream licenses and revisions.
"""

import hashlib

import numpy as np

from . import sources


def _rank(key):
    return hashlib.sha256(("dev0" + key).encode("ascii")).digest()


def _geometry(grid, key):
    """Choose the first valid starter in a fixed orientation and centre-first order."""
    first = int.from_bytes(hashlib.sha256(("orient" + key).encode()).digest()[:4], "big") % 4
    for rotation in range(first, first + 4):
        heading = rotation % 4
        patch = np.rot90(grid, heading).swapaxes(0, 1)
        height, width = patch.shape[:2]
        if height < 160 or width < 183:
            continue
        allowed = patch[:, :, 0] > 0
        for axis in (0, 1):
            step = np.linalg.norm(np.diff(patch, axis=axis), axis=-1)
            if axis == 0:
                depth_step = step
                allowed[1:] &= (step > 1.) & (step < 3.8)
            else:
                allowed[:, 1:] &= (step > 1.) & (step < 3.8)
        rows = sorted(range(5, height-123, 12), key=lambda r: abs(2*r + 120 - height))
        cols = sorted(range(1, width-178, 6), key=lambda c: abs(2*c + 180 - width))
        for row in rows:
            for left in cols:
                samples = patch[row, left:].astype(float)
                lengths = np.linalg.norm(np.diff(samples, axis=0), axis=-1).cumsum()
                right = left + int(np.searchsorted(lengths, 360)) + 2
                if right > width or not 155 <= right - left <= 204:
                    continue
                if not allowed[row-1:row+124, left:right].all():
                    continue
                if depth_step[row:row+120, left:right].sum(axis=0).min() < 206:
                    continue
                record = dict(heading=heading, row=row, lo=left, hi=right)
                seed, forward = sources._reconstruct(grid, record)
                return dict(record, seed=seed.tolist(), advance=forward.tolist())
    return None


def development(cache, *, fetch=False):
    """Select 30 per scroll from each scroll's first 60 hash-ranked ATLAS IDs."""
    manifest, _ = sources.protocol(cache, fetch=fetch)
    pool = {s: {} for s in sorted(manifest["train_scrolls"])}
    if len(pool) != 6 or set(pool) & set(manifest["test_scrolls"]):
        raise ValueError("Expected six development scrolls disjoint from evaluation")
    return _select(cache, fetch, pool, limit=30, candidates=60)


def external(cache, *, fetch=False):
    """Sample other ATLAS scrolls as an extra test, separate from the 439.

    Keep up to 16 qualifying starts among the first 48 hash-ranked candidates
    on each remaining scroll. No prediction, CT or baseline scores are used.
    """
    manifest, _ = sources.protocol(cache, fetch=fetch)
    exclude = set(manifest["train_scrolls"]) | set(manifest["test_scrolls"])
    return _select(cache, fetch, {}, limit=16, candidates=48, exclude=exclude)


def _select(cache, fetch, pool, *, limit, candidates, exclude=None):
    pq = sources._parquet()
    paths = {}
    for shard, spec in sources._SHARDS.items():
        path = paths[shard] = sources._obtain(cache, spec, fetch)
        with pq.ParquetFile(path) as reader:
            names = reader.read(columns=["id", "scroll"]).to_pydict()
        for row, (key, scroll) in enumerate(zip(names["id"], names["scroll"], strict=True)):
            if exclude is not None and scroll not in exclude:
                pool.setdefault(scroll, {})
            if scroll in pool:
                if sources._scroll(key) != scroll or key in pool[scroll]:
                    raise ValueError("Unexpected development patch ID or overlap")
                pool[scroll][key] = (shard, row)

    required = {}
    for records in pool.values():
        for key in sorted(records, key=_rank)[:candidates]:
            shard, row = records[key]
            required.setdefault(shard, {})[row] = key

    # Evaluate candidates in file order for streaming efficiency, then
    # restore the original hash order. Keep only the first eligible grids per scroll.
    accepted = {s: {} for s in pool}
    for shard, wanted in sorted(required.items()):
        for row, key, volume, grid in sources._patches(paths[shard], wanted):
            scroll = sources._scroll(key)
            group = accepted[scroll]
            if len(group) == limit and _rank(key) >= max(map(_rank, group)):
                continue
            site = _geometry(grid, key)
            if site is None:
                continue
            site.update(grid_sha256=sources._grid_hash(grid), scroll=scroll,
                        atlas_row=row, atlas_parquet=shard, volume_url=volume)
            group[key] = (site, grid)
            if len(group) > limit:
                del group[max(group, key=_rank)]
    selected = {}
    for scroll, group in accepted.items():
        if exclude is None and len(group) != limit:
            raise ValueError(f"{scroll} has only {len(group)} eligible development starts")
        for key in sorted(group, key=_rank):
            site, grid = group[key]
            sources._store(cache, key, site, grid)
            selected[key] = site
    return selected
