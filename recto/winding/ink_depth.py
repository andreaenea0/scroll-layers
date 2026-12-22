# SPDX-License-Identifier: MIT
"""Produce PHerc. 841 profiles for loganspitler-oss/ink-depth-check.

The query sites are for evaluation only. Each InkCube predicts a fixed
field from one byte crop without the scroll axis, mesh or supervision.
"""
import argparse
import hashlib
import time
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np

from .ink_841 import points, targets
from .ink_argus import reader
from .ink_cube import InkCube
from .ink_panels import scan
from .ink_tiles import blocks, coords, readcube, tent

OFFSETS = np.arange(-13, 14)
METHOD = "Ink Cube axis-free / Argus v3"
# Index+label and 27-plane XYZ digests from ink-depth-check @ 79e2d7d86570.
CHECKS = (
    (
        "500d8029814cff43387485744ce8766fa54922360529f9d032519210d60e9ff4",
        "53bcca54a5af6d5113851f0718110919f6003211c7ca8cd212832756081303bc",
    ),
    (
        "0dd221c4033ab50642df12d1ee207fd627b877622060b8f198286b96db75d253",
        "abfb74f0221611fefa55ddd3d8d89a6d97426784016f8ff86f921be3a037745f",
    ),
    (
        "0942bd8beb4d4923d2b148c44876614c0d13d5c009d09f46177dbbc2778f5a00",
        "e37f353aed99901fd7e8bc8fd7dd431465ae9f3a78377cb7443590ee780f867f",
    ),
)


def queries(root, fetch):
    """Match the external float32 XYZ values before any interpolation."""
    manifest, rows = [], []
    for key, checks in zip(targets, CHECKS, strict=True):
        p, normal, ink, _, r, c = points(root, key, fetch)
        rc = np.stack((r, c), 1).astype("<i8")
        xyz = (
            p[None, :, ::-1] + normal[None, :, ::-1] * OFFSETS[:, None, None]
        ).astype("<f4")
        ih = hashlib.sha256(rc.tobytes() + ink.tobytes()).hexdigest()
        xh = hashlib.sha256(xyz.tobytes()).hexdigest()
        if (ih, xh) != checks:
            raise ValueError(f"{key} differs from the external benchmark")
        manifest.append(dict(segment=key, coords=rc, ink=ink, xyz_hash=xh))
        rows.append(xyz.reshape(-1, 3)[:, ::-1])
    return manifest, np.concatenate(rows).astype(np.float64)


def save(path, **arrays):
    with NamedTemporaryFile(dir=path.parent, delete=False) as f:
        np.savez(f, **arrays)
    Path(f.name).replace(path)


def key_for(q, base):
    h = hashlib.sha256(METHOD.encode("ascii"))
    h.update(base.astype("<i8").tobytes())
    h.update(q.astype("<f4").tobytes())
    return h.hexdigest()


def infer(q, tiles, folder, count, cache, weights, online, threads, fp32, factory=reader):
    work = [i for i in range(len(tiles)) if not (folder / f"{i}.npz").is_file()][:count]
    if not work:
        return
    volume = scan(cache, "PHerc0841", online)
    apply = factory(weights, fetch=online, threads=threads, fp32=fp32)
    for i in work:
        base, idx = tiles[i]
        raw = readcube(volume, base)
        start = time.perf_counter()
        field = InkCube(raw, None, apply)
        scores = field.at(q[idx] - base)
        save(folder / f"{i}.npz", scores=scores, calls=field.calls, base=base,
             seconds=time.perf_counter() - start, key=key_for(q[idx], base))
        print("saved crop", i, "of", len(tiles), flush=True)
        del field, raw


def assemble(q, tiles, folder):
    num = np.zeros(len(q))
    den = np.zeros(len(q))
    calls = seconds = 0
    for i, (start, idx) in enumerate(tiles):
        with np.load(folder / f"{i}.npz", allow_pickle=False) as rec:
            if str(rec["key"]) != key_for(q[idx], start):
                raise ValueError(f"Cached crop {i} does not match queries")
            score = rec["scores"]
            if score.shape != idx.shape or not ((score >= 0) & (score <= 1)).all():
                raise ValueError(f"Missing or invalid predictions at crop {i}")
            w = tent(q[idx] - start)
            num[idx] += score * w
            den[idx] += w
            calls += int(rec["calls"])
            seconds += float(rec["seconds"])
    if not (den > 0).all():
        raise ValueError("Queries outside coverage")
    print(calls, "reader calls,", round(seconds, 2), "crop inference seconds")
    return (num / den).astype("f4")


def export(manifest, scores, out, *, fp32=False, name=METHOD):
    method = name + (" / float32" if fp32 else "")
    j = 0
    for i, row in enumerate(manifest):
        n = len(row["ink"])
        end = j + n * len(OFFSETS)
        save(out / f"profile-{i}.npz", **row, checkpoint=method, side=256,
             prob=scores[j:end].reshape(len(OFFSETS), n), offsets=OFFSETS)
        j = end
    if j != len(scores):
        raise ValueError("Unexpected query count")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="Reuse only for the same code and settings")
    parser.add_argument("--weights", type=Path, required=True)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--fetch", type=Path, help="Allow downloads into this cache")
    source.add_argument("--offline", type=Path, help="Use this cache without network")
    parser.add_argument("--prepare", action="store_true", help="Check all queries and stop")
    parser.add_argument("--limit", type=int, help="Compute at most this many missing crops")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--fp32", action="store_true", help="Use float32 on CPUs without fast bfloat16")
    parser.add_argument("--reader-v3", action="store_true", help="Use original Reader V3 in a separate subdirectory")
    a = parser.parse_args()
    if a.threads < 1 or (a.limit is not None and a.limit < 0):
        parser.error("Use positive threads and a nonnegative crop limit")
    cache, online = a.fetch or a.offline, bool(a.fetch)
    manifest, q = queries(cache, online)
    tiles = blocks(q)
    chunks = {key for base, _ in tiles for key in coords(base)}
    print(len(q), "queries,", len(tiles), "crops,", len(chunks), "raw blocks", flush=True)
    if a.prepare:
        return
    factory, name = reader, METHOD
    if a.reader_v3:
        from .ink_reader_v3 import reader as original

        a.out = a.out / "reader-v3"
        factory, name = original, "Ink Cube axis-free / Reader V3"
    folder = a.out / ("crops-fp32" if a.fp32 else "crops")
    folder.mkdir(exist_ok=True, parents=True)
    infer(q, tiles, folder, a.limit, cache, a.weights, online, a.threads, a.fp32, factory)
    missing = sum(not (folder / f"{i}.npz").is_file() for i in range(len(tiles)))
    if missing:
        print(missing, "remaining. Rerun with the same output directory to resume.")
        return
    export(manifest, assemble(q, tiles, folder), a.out, fp32=a.fp32, name=name)


if __name__ == "__main__":
    main()
