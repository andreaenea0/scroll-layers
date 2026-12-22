# SPDX-License-Identifier: MIT
"""PHerc. 9B on 74 OneSheet sites. One centered 256³ crop at each site."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
import json
from pathlib import Path
from tempfile import NamedTemporaryFile
import time
import urllib.request
import zipfile

import numpy as np

from . import ink_panels as panels
from .ink_cube import InkCube
from .ink_tiles import coords, readcube

URL = "https://github.com/praysimanjuntak/onesheet/releases/download/v0.5.0/onesheet-9b-74.zip"
SHA = "52a5a2cad87ee9c4252c9bdd31f07ed11365e2f411b7d644e3826bfc1a83e951"
NAME = "PHerc0009B"


def data(root, fetch=False):
    path = root / "onesheet-9b-74.zip"
    if path.is_file():
        source = path.read_bytes()
    elif fetch:
        with urllib.request.urlopen(URL, timeout=90) as f:
            source = f.read(12 * 1024**2)
    else:
        raise FileNotFoundError(path)
    if hashlib.sha256(source).hexdigest() != SHA:
        raise ValueError("Check OneSheet 9B v0.5.0 archive")
    if not path.exists():
        root.mkdir(exist_ok=True, parents=True)
        with path.open("xb") as h:
            h.write(source)
    with zipfile.ZipFile(io.BytesIO(source)) as z:
        a = z.read("onesheet-9b-74/uniform.npz")
    with np.load(io.BytesIO(a), allow_pickle=False) as f:
        d = {k: f[k] for k in f.files}
    if len(d["site"]) != 74 or len(d["ink"]) != 131525 or d["ink"].sum() != 19177:
        raise ValueError("Unexpected 9B label table")
    return d


def locations(d, block):
    idx = np.flatnonzero(d["block"] == block)
    origins = d["origin_zyx"][idx]
    start = origins[0].astype(int) - 64
    q = d["voxel_zyx"][idx].astype(int) + 64
    if not np.all(origins == start + 64) or not np.all((q >= 64) & (q < 192)):
        raise ValueError("Out-of-crop target")
    if not np.array_equal(q + start, np.rint(d["points_zyx"][idx])):
        raise ValueError("Wrong voxel rounding")
    # Low-density gap probes, using the block of each parent label.
    air = d["block"][d["air_parent"]]
    if not np.all(air[:, 0] == air[:, 1]):
        raise ValueError("Air controls run across crops")
    j = np.flatnonzero(air[:, 0] == block)
    extra = d["air_voxel_zyx"][j].reshape(-1, 3).astype(int) + 64
    if not np.all((extra >= 64) & (extra < 192)):
        raise ValueError("Out-of-crop control")
    return start, idx, j, np.concatenate((q, extra))


def get_ct(source, start, workers=4):
    """Acquire each native block once, then assemble with Ink Cube's loader."""
    def warm(key):
        source.read("raw", "/".join(map(str, key)))
    if workers > 1:
        with ThreadPoolExecutor(max_workers=workers) as pool:
            list(pool.map(warm, coords(start)))
    return readcube(source, start)


def evaluate_block(raw, read, q, *, face=False):
    field = InkCube(raw, None, read, face=face)
    return dict(scores=field.voxels(q), calls=field.calls, reader_seconds=field.model_seconds)


def predict(source, d, read, folder, count=None, workers=4, solver=evaluate_block):
    folder.mkdir(exist_ok=True, parents=True)
    for i, site in enumerate(d["site"]):
        path = folder / f"{site}.npz"
        if path.is_file():
            continue
        if count == 0:
            return
        start, idx, j, q = locations(d, i)
        raw = get_ct(source, start, workers)
        if not np.array_equal(raw[tuple(q[len(idx):].T)], d["air_gray"][j].ravel()):
            raise ValueError(f"Check air intensity registration at {site}")
        digest = hashlib.sha256(raw.tobytes()).hexdigest()
        t = time.perf_counter()
        values = solver(raw, read, q)
        elapsed = time.perf_counter() - t
        with NamedTemporaryFile(dir=folder, delete=False) as handle:
            np.savez(handle, **values, seconds=elapsed, ct_sha256=digest, origin=start)
        Path(handle.name).replace(path)
        print(site, i + 1, len(d["site"]), values["calls"], round(elapsed, 2), flush=True)
        if count is not None:
            count -= 1


def collect(d, folder, column="scores"):
    scores = np.full(len(d["ink"]), np.nan)
    gaps = np.full(d["air_parent"].shape, np.nan)
    calls = seconds = 0
    digests = []
    for i, site in enumerate(d["site"]):
        start, idx, j, q = locations(d, i)
        with np.load(folder / f"{site}.npz", allow_pickle=False) as rec:
            if not np.array_equal(start, rec["origin"]):
                raise ValueError(f"Stale origin at {site}")
            pred = rec[column]
            if pred.shape != (len(q),) or not np.all((pred >= 0) & (pred <= 1)):
                raise ValueError(f"Bad scores at {site}")
            scores[idx] = pred[:len(idx)]
            gaps[j] = pred[len(idx):].reshape(-1, 2)
            calls += int(rec["calls"])
            seconds += float(rec["seconds"])
            digests.append(str(rec["ct_sha256"]))
    if not np.isfinite(scores).all() or not np.isfinite(gaps).all():
        raise ValueError("Missing predictions")
    return scores, gaps, dict(calls=calls, seconds=seconds, ct_sha256=digests)


def assess(d, scores, gaps):
    from sklearn.metrics import average_precision_score, roc_auc_score

    y = d["ink"].astype(bool)

    def metrics(pick):
        v, label = scores[pick], y[pick]
        return dict(n=len(label), ink=int(label.sum()), auc=float(roc_auc_score(label, v)),
                    ap=float(average_precision_score(label, v)))

    by_site = [metrics(d["block"] == i) for i in range(len(d["site"]))]
    macro = {k: float(np.mean([r[k] for r in by_site])) for k in ("ap", "auc")}
    rank = d["rank"]
    if not y[rank[:, 0]].all() or y[rank[:, 1:]].any() or not y[d["both"]].all():
        raise ValueError("Check pair definitions")

    def order(v):
        return float(np.mean((v > 0) + 0.5 * (v == 0)))

    def ordering(rows):
        return dict(n=len(rows), near=order(scores[rows[:, 0]] - scores[rows[:, 1]]),
                    permuted=order(scores[rows[:, 0]] - scores[rows[:, 2]]))

    paired = d["block"][rank[:, 0]]
    group = {str(d["site"][i]): ordering(rank[paired == i]) for i in np.unique(paired)}
    cutoff = float(np.sort(scores[y])[::-1][int(np.ceil(0.8 * y.sum())) - 1])
    keep = scores >= cutoff
    recall = dict(cutoff=cutoff, ink_recalled=int(keep[y].sum()),
                  blank_hits=int(keep[~y].sum()),
                  near_blank_hits=int(keep[rank[:, 1]].sum()),
                  both_recalled=int(np.all(keep[d["both"]], axis=1).sum()),
                  low_intensity_hits=(gaps >= cutoff).sum(axis=0).tolist())
    return dict(pooled=metrics(slice(None)), macro=macro,
                rank=ordering(rank), recall80=recall, rank_sites=group, sites=by_site)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--weights", type=Path)
    model_choice = parser.add_mutually_exclusive_group()
    model_choice.add_argument("--reader-v4", action="store_true")
    model_choice.add_argument("--reader-v3", action="store_true")
    parser.add_argument("--face", action="store_true", help="Automatic face selection")
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--fp32", action="store_true")
    parser.add_argument("--limit", type=int)
    parser.add_argument("--score", action="store_true")
    args = parser.parse_args()
    if args.workers < 1 or args.threads < 1 or (args.limit is not None and args.limit < 0):
        parser.error("Choose positive worker/thread counts and a nonnegative limit")
    name = "v4" if args.reader_v4 else ("v3" if args.reader_v3 else "argus")
    if args.face:
        name += "-face"
    folder = args.out / (name + ("-fp32" if args.fp32 else "-bf16"))
    d = data(args.cache, args.fetch)
    if args.score:
        scores, gaps, work = collect(d, folder)
        print(json.dumps(dict(metrics=assess(d, scores, gaps), work=work), allow_nan=False))
        return
    if not args.weights:
        parser.error("Supply --weights for inference")
    if args.reader_v3:
        from .ink_reader_v3 import reader
    elif args.reader_v4:
        from .ink_reader_v4 import reader
    else:
        from .ink_argus import reader
    model = reader(args.weights, fetch=args.fetch, threads=args.threads, fp32=args.fp32)
    source = panels.scan(args.cache, NAME, args.fetch)
    def solve(raw, read, q):
        return evaluate_block(raw, read, q, face=args.face)

    predict(source, d, model, folder, args.limit, args.workers, solver=solve)


if __name__ == "__main__":
    main()
