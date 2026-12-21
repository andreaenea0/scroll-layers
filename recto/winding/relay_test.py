"""Reproduce the two reach tests on Scroll Trace's 13-region Scroll 1 panel.

Use with a trusted, separate checkout on PYTHONPATH. This script keeps CT
and instance labels in a local cache; it outputs only aggregate counts.
"""

import argparse
import hashlib
import json
import time
from pathlib import Path

import numpy as np

from . import relay_spatial as relay

LOCK = "fb0fa5831c863be8ccc3b2918e8f4aff670d62ed2af51c3c7a53ed4449261295"


def sources():
    import scan_data

    root = Path(scan_data.__file__).resolve().parent
    doc = root / "docs/surface-spatial-lock.json"
    if hashlib.sha256(doc.read_bytes()).hexdigest() != LOCK:
        raise ValueError("Check upstream Spatial v5 revision")
    payload = json.loads(doc.read_bytes())
    for name in (
        "surface_spatial.py",
        "surface_spatial_net.py",
        "docs/surface-spatial-weights.npz",
        "docs/surface-spatial-inputs.json",
        "docs/surface-spatial-config.json",
    ):
        if hashlib.sha256((root / name).read_bytes()).hexdigest() != payload["files"][name]:
            raise ValueError("Upstream digest mismatch for " + name)
    spec = json.loads((root / "docs/surface-spatial-inputs.json").read_bytes())
    names = spec["selected_origins"]
    if (
        len(names) != 13
        or set(names) != set(payload["fresh_origins"])
        or spec["catalog"] != scan_data.SOURCE
    ):
        raise ValueError("Unexpected panel")
    return [(s, spec["hashes"][s]) for s in names]


def read(cache, name, hashes, offline):
    import scan_data

    scan_data.HASHES[name] = hashes

    def load(kind, dtype):
        raw = scan_data.cube_bytes(cache, kind, offline, name)
        if hashlib.sha256(raw).hexdigest() != hashes[kind]:
            raise ValueError("Unexpected CT or label digest")
        return np.frombuffer(scan_data.unpack_nrrd(raw, kind), dtype=dtype).reshape(256, 256, 256)

    return load("volume", np.uint8), load("mask", "<u2")


def support(labels, sheet, b, n, width):
    from surface_benchmark import eligible_rays, labels_at

    if width == 24:
        return eligible_rays(labels, sheet, b, n)
    # Same integer-offset eligibility rule at the new reach.
    xyz = b[..., None, :] + np.arange(-width, width + 1)[:, None] * n
    ok = (labels_at(labels, xyz) == sheet).any(-1)
    ok[len(ok) // 2] = False
    return ok


def metrics(raw, labels, sheet, b, n, h, use):
    from surface_benchmark import labels_at
    from surface_context import mesh_from_offsets

    mesh = mesh_from_offsets(raw, b, n, h)
    actual = labels_at(labels, mesh)[use]
    target = actual == sheet
    other = (actual > 0) & (~target)
    return dict(
        eligible=len(actual),
        target=int(target.sum()),
        other=int(other.sum()),
        unknown=int(np.sum(actual == 0)),
        outside=int(np.sum(actual < 0)),
        touch=int(other.any()),
    )


def jumps(h):
    diffs = np.concatenate([np.abs(np.diff(h, axis=i)).ravel() for i in [0, 1]])
    return dict(
        edges=len(diffs),
        jump8=int((diffs > 8).sum()),
        missing_edges=int((~np.isfinite(diffs)).sum()),
    )


def measure(raw, labels, sheet, rail):
    # Inference ends before the two sets of eligible rays are defined.
    b, n, slab, tracks = relay.inputs(raw, rail, 24)
    v5, p = relay.existing(slab, tracks)
    twin = relay.bidirectional(slab, tracks, p)
    bw, nw, swide, twide = relay.inputs(raw, rail, 64)
    wide, _ = relay.existing(swide, twide)
    moved = relay.extend(raw, bw, nw, v5)
    result = {}
    ok = support(labels, sheet, b, n, 24)
    for name, h in [("v5", v5), ("two_pass", twin)]:
        result[name] = dict(**metrics(raw, labels, sheet, b, n, h, ok), **jumps(h))
    long = support(labels, sheet, bw, nw, 64)
    outer = np.abs(np.arange(len(bw)) - len(bw) // 2)[:, None] > 12
    for name, h in [("v5_long", wide), ("relay", moved)]:
        result[name] = dict(**metrics(raw, labels, sheet, bw, nw, h, long), **jumps(h))
        result[name + "_outer"] = metrics(raw, labels, sheet, bw, nw, h, long & outer)
    return result


def region(raw, labels):
    from surface_benchmark import guides

    totals = {}
    started = time.perf_counter()
    count = 0
    for sheet, rail in guides(labels):
        trial = measure(raw, labels, sheet, rail)
        for name, stats in trial.items():
            dest = totals.setdefault(name, {})
            for k, v in stats.items():
                dest[k] = dest.get(k, 0) + v
        count += 1
    return dict(charts=count, time=time.perf_counter() - started, results=totals)


def main():
    import cv2
    import torch

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--offline", action="store_true")
    parser.add_argument(
        "--region", type=int, choices=range(13), help="Run just one index in upstream order"
    )
    a = parser.parse_args()
    cv2.setNumThreads(1)
    torch.set_num_threads(1)
    for j, (name, hashes) in enumerate(sources()):
        if a.region is not None and j != a.region:
            continue
        row = region(*read(a.cache, name, hashes, a.offline))
        print(json.dumps(dict(index=j, **row)), flush=True)


if __name__ == "__main__":
    main()
