# SPDX-License-Identifier: MIT
"""Fixed-location ink test on the 854 STOS seed IDs transferred by Mickey123123."""

import argparse
import hashlib
import io
import json
from pathlib import Path
import tempfile
import time
import urllib.request

import numpy as np
from scipy import ndimage as ndi
from scipy.stats import rankdata

from .ink_cube import InkCube
from .ink_tiles import readcube

REV = "2a5d8141c4e541e4b05d287190d311e8a04495d9"
SOURCE = f"https://raw.githubusercontent.com/Mickey123123/vesuvius-ink-transfer/{REV}/examples/seeds/"
READER = "ea405417450abd8ace1b8ff79ebce3adb646c5e48ab95da46844d77efe984d8a"
SCANS = {
    "PHerc0009B": (
        "20250521125136-8.640um-1.2m-116keV-masked.zarr",
        "18ce874d7bd8d655d673ab0773a2f5f07c76d732d9821887db40e3f5c3044a0b",
        "55ba693c4b3ac9fef19f8d1f32e6de0a98232c7f446a7cb95451212182558975",
    ),
    "PHerc0139": (
        "20250728140407-9.362um-1.2m-113keV-masked.zarr",
        "8fe04cf0a0529ca8b2024d3bb0b542777efa6bc304785cfa817f430c38b8e854",
        "1c8e0a7c78892cc23ec094ce18985b47e8997e7f50032f9e764d4951c90fe9e8",
    ),
    "PHerc0500P2": (
        "20250820143440-9.362um-1.2m-113keV-masked.zarr",
        "39b539929050314dda8dab43eb7a8be14c51951487ccc4d7d3aff720705bc503",
        "7097d346a37e1909f8474e938a1483c4722f63e1f02c4b7410cdf948c8949ca4",
    ),
    "PHerc0814": (
        "20250804134230-9.362um-1.2m-113keV-masked.zarr",
        "8584ba6917bd8b38ff1257ac9a092e43f8816ef6f61322443417a7b0cbbeff5e",
        "d02ffc55eda744c25338fd08f4ec4401711da0f08e0c13348ae1686198a95a46",
    ),
}
PROBE = {
    "PHerc0009B": 0.7777777777777778,
    "PHerc0139": 0.5606264158895737,
    "PHerc0500P2": 0.9047619047619048,
    "PHerc0814": 0.5871212121212122,
}
MODES = ("center", "peak", "mean", "minus13", "plus13", "ct_peak")


def digest(buf):
    return hashlib.sha256(buf).hexdigest()


def seeds(data, name):
    """Match the probe's sorted ID order, RNG reset by scroll, and row order."""
    import pyarrow.parquet as pq

    _, sha, points_sha = SCANS[name]
    if digest(data) != sha:
        raise ValueError(f"Check seed table for {name}")
    table = pq.read_table(io.BytesIO(data), use_threads=False)
    if set(table["scroll"].to_pylist()) != {name} or any(table["grown"].to_pylist()):
        raise ValueError("Check seed membership")
    clouds = table["points_zyx"].combine_chunks()
    lengths = np.diff(clouds.offsets.to_numpy())
    points = clouds.values.values.to_numpy().reshape(-1, 3)
    ids = np.repeat(np.array(table["scribble_id"].to_pylist()), lengths)
    ink = np.repeat(np.array(table["label"].to_pylist()) == "ink", lengths)
    rng = np.random.default_rng(7460)
    index, group, targets = [], [], []
    for i, key in enumerate(np.unique(ids)):
        avail = np.flatnonzero(ids == key)
        if not (ink[avail] == ink[avail[0]]).all():
            raise ValueError("Contradictory seed")
        take = rng.choice(avail, min(40, len(avail)), replace=False)
        index.extend(take)
        group.extend([i] * len(take))
        targets.append(ink[avail[0]])
    zyx = np.asarray(points[index], dtype="<f4")
    if digest(zyx.tobytes()) != points_sha:
        raise ValueError("Unexpected seed sampling or order")
    return zyx, np.array(group), np.array(targets)


def load_points(folder, name, fetch):
    path = folder / (name + ".parquet")
    if not path.exists() and fetch:
        with urllib.request.urlopen(SOURCE + path.name, timeout=90) as response:
            data = response.read(4_000_001)
        if digest(data) != SCANS[name][1]:
            raise ValueError("Check file revision")
        folder.mkdir(exist_ok=True, parents=True)
        with path.open("xb") as f:
            f.write(data)
    return seeds(path.read_bytes(), name)


def tiles(points):
    """Give each 192³ cell its own 32-voxel border from the acquisition."""
    address = np.floor(points / 192.0).astype(np.int32)
    cells, ids = np.unique(address, axis=0, return_inverse=True)
    for i, cell in enumerate(cells):
        yield cell * 192 - 32, np.flatnonzero(ids.ravel() == i)


def line(field, points):
    """Secondary depth tests use the detector's own CT-derived gradient."""
    phi = field.leaves.phi
    q = (points.T - 1.5) / 4
    grad = np.stack([ndi.map_coordinates(v, q, order=1) for v in np.gradient(phi)], 1)
    norm = np.linalg.norm(grad, axis=1)
    grad[norm < 1e-5] = field.leaves.ax[2]
    grad /= np.linalg.norm(grad, axis=1, keepdims=True)
    return points[:, None] + np.arange(-17, 18)[None, :, None] * grad[:, None]


def predict(raw, points, model):
    if (points.min() < 32 or points.max() >= 224 or not np.isfinite(points).all()):
        raise ValueError("Expected points in the interior cell")
    start = time.perf_counter()
    field = InkCube(raw, None, model)
    z = line(field, points)
    trace = field.at(z.reshape(-1, 3)).reshape(len(points), 35)
    near = trace[:, 13:22]
    ct = ndi.map_coordinates(raw, z[:, 13:22].transpose(2, 0, 1), order=1, output="f4")
    scores = np.stack([trace[:, 17], near.max(1), near.mean(1), trace[:, :9].max(1),
                       trace[:, -9:].max(1), ct.max(1)], axis=1)
    if not np.isfinite(scores).all():
        raise ValueError("Invalid prediction")
    return scores, field.calls, time.perf_counter() - start


def run(points, output, vol, read):
    output.mkdir(exist_ok=True, parents=True)
    for i, (start, use) in enumerate(tiles(points)):
        path = output / f"{i:04d}.npz"
        if path.exists():
            continue
        raw = readcube(vol, start)
        value, calls, elapsed = predict(raw, points[use].astype(float) - start, read)
        with tempfile.NamedTemporaryFile(dir=output, delete=False) as f:
            np.savez(f, start=start, index=use, values=value, calls=calls,
                     seconds=elapsed, weights=READER, ct=digest(raw.tobytes()),
                     queries=digest(points[use].tobytes()))
        Path(f.name).replace(path)
        print(output.name, i+1, len(use), calls, round(elapsed, 2), flush=True)


def auc(y, s):
    m = int(y.sum())
    if not 0 < m < len(y):
        raise ValueError("Both classes required")
    return float((rankdata(s)[y].sum() - m*(m+1)/2) / (m * (len(y)-m)))


def rates(group, target, scores):
    return {k: auc(target, np.bincount(group, weights=s) / np.bincount(group))
            for k, s in zip(MODES, scores.T)}


def collect(folder, name, points, group, target):
    values = np.full((len(group), len(MODES)), np.nan, dtype="f4")
    total, calls, hashes = 0.0, 0, []
    for i, (start, use) in enumerate(tiles(points)):
        with np.load(folder / f"{i:04d}.npz", allow_pickle=False) as f:
            if (not np.array_equal(f["start"], start) or not np.array_equal(f["index"], use)
                    or str(f["weights"]) != READER or str(f["queries"]) != digest(points[use].tobytes())
                    or f["values"].shape != (len(use), len(MODES))):
                raise ValueError(f"Stale output for {i}")
            values[use] = f["values"]
            total += float(f["seconds"])
            calls += int(f["calls"])
            hashes.append(str(f["ct"]))
    if not np.isfinite(values).all():
        raise ValueError("Missing or invalid scores")
    return dict(name=name, ids=len(target), positives=int(target.sum()), points=len(group),
                probe=PROBE[name], auc=rates(group, target, values),
                tiles=len(hashes), calls=calls, seconds=total,
                ordered_ct_hashes_sha256=digest("".join(hashes).encode()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--weights", type=Path, default=Path("reader-v3.pth"))
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--collect", action="store_true")
    parser.add_argument("--only", choices=SCANS)
    args = parser.parse_args()
    if not args.collect:
        from .disk_ct import volume
        from .ink_reader_v3 import reader, DIGEST

        if DIGEST != READER:
            raise ValueError("Check reader revision")
        read = reader(args.weights, fetch=args.fetch, threads=args.threads)
    results = []
    for name in SCANS:
        if args.only and args.only != name:
            continue
        points, group, target = load_points(args.cache / "seeds", name, args.fetch)
        dst = args.output / name
        if args.collect:
            results.append(collect(dst, name, points, group, target))
        else:
            scan = SCANS[name][0]
            key = f"{name}/volumes/{scan}/0"
            vol = volume(name, scan[:14], args.cache / "raw", args.fetch, key=key)
            run(points, dst, vol, read)
    if args.collect:
        print(json.dumps(results, allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
