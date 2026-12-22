# SPDX-License-Identifier: MIT
"""Same public axis-free panels and same Reader V4 checkpoint as Ink in 3D."""
import argparse
import hashlib
import json
from pathlib import Path
from tempfile import NamedTemporaryFile
import time

import numpy as np
from . import ink_panels as panels
from .ink_reader_v4 import reader, DIGEST


def key(base, points, fp32):
    h = hashlib.sha256((DIGEST + str(fp32)).encode())
    for data in (base, points):
        h.update(np.asarray(data, dtype="<i4").tobytes())
    return h.hexdigest()


def predict(row, volume, read, folder, count, fp32):
    shape, loc, q = panels.plan(row)
    tiles = list(panels.blocks(q))
    num = np.zeros(len(q))
    den = np.zeros(len(q))
    calls = seconds = 0
    for i, (start, idx) in enumerate(tiles):
        cache = folder / f"{i}.npz"
        points = q[idx] - start
        digest = key(start, points, fp32)
        if not cache.is_file():
            if count == 0:
                return None, None, count
            raw = panels.readcube(volume, start)
            t = time.perf_counter()
            values, n = panels.predict(raw, read, points)
            elapsed = time.perf_counter() - t
            with NamedTemporaryFile(dir=folder, delete=False) as f:
                np.savez(f, values=values, calls=n, seconds=elapsed, key=digest)
            Path(f.name).replace(cache)
            if count is not None:
                count -= 1
            print("finished", folder.name, i + 1, "/", len(tiles), flush=True)
        with np.load(cache, allow_pickle=False) as f:
            values = f["values"]
            if str(f["key"]) != digest or values.shape != idx.shape:
                raise ValueError(f"Stale query cache at {cache}")
            if not ((values >= 0) & (values <= 1)).all():
                raise ValueError(f"Check predictions at {cache}")
            calls += int(f["calls"])
            seconds += float(f["seconds"])
        w = panels.tent(points)
        num[idx] += w * values
        den[idx] += w
    if not (den > 0).all():
        raise ValueError("Missing coverage")
    work = dict(cubes=len(tiles), voxels=len(q), calls=calls, seconds=seconds)
    return panels.gather(row, shape, loc, q, num / den), work, count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("out", type=Path, help="Reuse only for the same scan, weights and code")
    parser.add_argument("--weights", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--only", choices=tuple(panels.PANEL), nargs="+")
    parser.add_argument("--limit", type=int, help="Maximum new crops to read on this run")
    parser.add_argument("--fp32", action="store_true")
    args = parser.parse_args()
    if args.threads < 1 or (args.limit is not None and args.limit < 0):
        parser.error("Choose positive threads and a nonnegative limit")
    read = reader(args.weights, fetch=args.fetch, threads=args.threads, fp32=args.fp32)
    count = args.limit
    out = args.out / ("fp32" if args.fp32 else "bf16")
    for name in args.only or panels.PANEL:
        row = panels.record(args.cache / "panels", name, args.fetch)
        vol = panels.scan(args.cache, name, args.fetch)
        folder = out / name
        folder.mkdir(parents=True, exist_ok=True)
        scores, work, count = predict(row, vol, read, folder, count, args.fp32)
        if scores is None:
            return
        np.save(out / (name + ".npy"), scores, allow_pickle=False)
        methods = {k: panels.assess(row, row[k]) for k in ("plain", "contrast")}
        methods["axis_free_v4"] = panels.assess(row, scores)
        summary = dict(panel=name, work=work, methods=methods, sha256=DIGEST)
        report = json.dumps(summary, allow_nan=False)
        (out / (name + ".json")).write_text(report + "\n")
        print(report, flush=True)


if __name__ == "__main__":
    main()
