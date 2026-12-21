"""Evaluate the frozen flatteners on external ATLAS-15k geometry, without any CT sampling."""

import argparse
import hashlib
import json
from pathlib import Path
from time import perf_counter

import igl
import numpy as np

from bench import sources

from . import paper, relax
from .data import sha

PUBLIC = (
    "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/",
    "https://vesuvius-challenge-open-data.s3.amazonaws.com/",
)
CHECKPOINTS = (5, 10, 20, 50)


def window(p, side=80):
    """The all-present square whose center is nearest the input grid center."""
    h, w = p.shape[:2]
    if min(h, w) < side:
        return None
    absent = ~(np.isfinite(p).all(axis=2) & (p > 0).all(axis=2))
    t = np.pad(absent.astype(np.int32), ((1, 0), (1, 0))).cumsum(0).cumsum(1)
    i, j = np.where(t[side:, side:] - t[:-side, side:] - t[side:, :-side] + t[:-side, :-side] == 0)
    if not len(i):
        return None
    k = ((2 * i + side - h) ** 2 + (2 * j + side - w) ** 2).argmin()
    return int(i[k]), int(j[k])


def select(cache, fetch=False):
    """All candidates pass the same license and mask tests before either method is run."""
    picks = {}
    counts = {}
    for part, spec in enumerate(sources._SHARDS.values()):
        path = sources._obtain(cache, spec, fetch)
        with sources._parquet().ParquetFile(path) as a:
            meta = a.read(columns=["id", "scroll", "scan", "3DINK_PRIZE_ALLOWED"]).to_pylist()
            start = 0
            for batch in a.iter_batches(columns=["x", "y", "z"], batch_size=16):
                for i in range(len(batch)):
                    item = meta[start + i]
                    if not item["3DINK_PRIZE_ALLOWED"] or not item["scan"].startswith(PUBLIC):
                        continue
                    key = item["scroll"]
                    tally = counts.setdefault(key, [0, 0])
                    group = picks.setdefault(key, [])
                    tally[0] += 1
                    p = sources._row_grid(batch, i)
                    axy = window(p)
                    if axy is None:
                        continue
                    tally[1] += 1
                    u, v = axy
                    d = hashlib.sha256(item["id"].encode("utf-8")).hexdigest()
                    crop = p[u : u + 80, v : v + 80].astype(np.float64, order="C")
                    record = dict(scroll=key, part=part, row=start + i, y=u, x=v, digest=sha(crop))
                    group.append(((d, part, start + i), record, crop))
                    group.sort(key=lambda t: t[0])
                    del group[4:]
                start += len(batch)
    return [(m, p) for key in sorted(picks) for _, m, p in picks[key]], counts


def peer(p):
    t0 = perf_counter()
    h, w = p.shape[:2]
    ids = np.arange(h * w, dtype=np.int32).reshape(h, w)
    a = ids[:-1, :-1].ravel()
    f = np.vstack([np.column_stack([a, a + 1, a + w + 1]), np.column_stack([a, a + w + 1, a + w])])
    v = np.asfortranarray(p.reshape(-1, 3), dtype=np.float64)
    uv = np.asfortranarray(
        2.0 * np.stack(np.indices((h, w), dtype=float)[::-1], axis=2).reshape(-1, 2)
    )
    f = np.asfortranarray(f, dtype=np.int32)
    b = igl.boundary_loop(f)
    data = igl.slim_precompute(v, f, uv, igl.SYMMETRIC_DIRICHLET, b, np.asfortranarray(uv[b]), 0.0)
    elapsed = perf_counter() - t0
    prev = 0
    result = {}
    for n in CHECKPOINTS:
        t = perf_counter()
        out = igl.slim_solve(data, n - prev).reshape(h, w, 2)
        elapsed += perf_counter() - t
        prev = n
        result[f"slim{n}"] = dict(seconds=elapsed, **paper.strain(p, out))
    return result


def ours(p):
    t = perf_counter()
    initial, _ = paper.face_fit(p, paper.affine(p))
    uv, curve = relax.relax(p, initial)
    elapsed = perf_counter() - t
    return {"rectify": dict(seconds=elapsed, iterations=len(curve) - 1, **paper.strain(p, uv))}


def study(idx, meta, p):
    result = dict(meta)
    for fn in (ours, peer) if idx % 2 == 0 else (peer, ours):
        try:
            result.update(fn(p))
        except (ValueError, RuntimeError, FloatingPointError) as err:
            result[fn.__name__ + "_failure"] = str(err)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--atlas", type=Path, required=True)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    picks, counts = select(args.atlas, args.fetch)
    (args.out / "selection.json").write_text(
        json.dumps(dict(counts=counts, crops=[m for m, p in picks]), indent=2) + "\n"
    )
    for idx, (m, p) in enumerate(picks):
        row = study(idx, m, p)
        (args.out / f"result-{idx:03d}.json").write_text(json.dumps(row, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
