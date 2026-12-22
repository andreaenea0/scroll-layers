"""Evaluate the axis-free raw-cube reader on three external native panels.

The model sees only the raw uint8 cube. Subset queries simply skip unused
work. Blend on the integer lattice, quantize to bytes and only then sample.
"""

import argparse
import hashlib
import json
import time
import urllib.request
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from .disk_ct import volume
from .ink_cube import InkCube
from .ink_tiles import blocks, readcube, tent

RELEASE = (
    "https://raw.githubusercontent.com/HTC682/ink-in-3d/e6c80d47f83d19d056ad8aad7da31a146c3afa03/"
)
PANEL = {
    "PHerc0009B": (
        "20250521125136-8.640um-1.2m-116keV-masked.zarr",
        "b626087d659de8f162cf47c809442368a4dc1c87e389426027a14b334a84faf0",
    ),
    "PHerc0500P2": (
        "20250820143440-9.362um-1.2m-113keV-masked.zarr",
        "1204ce512e7b69c50e3e8290f4019174f273664d59d127cbf81a38d3baf93f00",
    ),
    "PHerc0841": (
        "20250821151531-9.366um-1.2m-113keV-masked.zarr",
        "c6f7b2f9b1d52bfb0a28129c1eb32c4c87ef5b7b89f3177227bfc5aa725dd64c",
    ),
}


def record(root, name, fetch):
    path = root / (name + ".npz")
    if not path.is_file() and fetch:
        with urllib.request.urlopen(RELEASE + path.name, timeout=80) as f:
            data = f.read(16000000)
    else:
        data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != PANEL[name][1]:
        raise ValueError("Check published panel digest")
    if not path.is_file():
        root.mkdir(exist_ok=True, parents=True)
        with path.open("xb") as h:
            h.write(data)
    with np.load(path, allow_pickle=False) as f:
        return {key: f[key] for key in f.files}


def scan(root, name, fetch):
    key = PANEL[name][0]
    return volume(name, key[:14], root, fetch, key=f"{name}/volumes/{key}/0")


def plan(row):
    """Integer voxels needed to evaluate all three trilinear samples at every site."""
    start = row["origin"].astype(int)
    shape = tuple((row["stop"] - start).tolist())
    locations = np.stack(
        [(row["xyz"] + k * row["normal"])[..., ::-1] - row["origin"] for k in (0, -12, 12)]
    )
    if not np.all((locations >= 0) & (locations <= np.array(shape) - 1)):
        raise ValueError("Outside panel")
    floor = np.floor(locations).reshape(-1, 3).astype("i4")
    mask = np.zeros(shape, dtype=bool)
    for shift in np.ndindex(2, 2, 2):
        hit = np.minimum(floor + shift, np.array(shape) - 1)
        mask[tuple(hit.T)] = True
    q = np.column_stack(np.where(mask)).astype("i4") + start.astype("i4")
    return shape, locations, q


def gather(row, shape, locations, q, scores):
    """Round-to-nearest-even after integer-voxel blending, before interpolation."""
    box = np.zeros(shape, "u1")
    box[tuple((q - row["origin"]).T)] = np.rint(255 * np.clip(scores, 0, 1)).astype("u1")
    return ndi.map_coordinates(box, np.moveaxis(locations, -1, 0), order=1, output="f") / 255


def predict(raw, reader, local, face=False):
    field = InkCube(raw, None, reader, face=face)
    scores = field.voxels(local)
    return scores, field.calls


def run(row, source, reader, progress=None, face=False):
    shape, loc, q = plan(row)
    tiles = blocks(q)
    num = np.zeros(len(q))
    den = np.zeros(len(q))
    calls = 0
    start = time.perf_counter()
    for i, (base, index) in enumerate(tiles):
        raw = readcube(source, base)
        local = q[index] - base
        val, count = predict(raw, reader, local, face=face)
        w = tent(local)
        num[index] += w * val
        den[index] += w
        calls += count
        if progress:
            progress(i + 1, len(tiles), calls)
    if not (den > 0).all():
        raise ValueError("Missing coverage")
    return gather(row, shape, loc, q, num / den), dict(
        cubes=len(tiles), voxels=len(q), calls=calls, seconds=time.perf_counter() - start
    )


def assess(row, scores):
    from sklearn.metrics import average_precision_score

    mask = row["known"]
    y = row["label"][mask]
    val = scores[:, mask]
    if not np.all((val >= 0) & (val <= 1)):
        raise ValueError("Bad scores")
    delta = val[0, y] - 0.5 * (val[1, y] + val[2, y])
    return dict(
        cells=len(y),
        ink=int(y.sum()),
        ap=[float(average_precision_score(y, a)) for a in val],
        higher=float((delta > 0).mean()),
        margin=float(delta.mean()),
    )


def main():
    from .ink_argus import reader

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--weights", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--only", choices=list(PANEL))
    parser.add_argument("--output", type=Path, help="New directory for local panel predictions")
    parser.add_argument("--fp32", action="store_true", help="Use float32 on CPUs without fast bfloat16")
    parser.add_argument("--face", action="store_true", help="Experimental automatic direction")
    parser.add_argument("--reader-v3", action="store_true", help="Use original Reader V3")
    args = parser.parse_args()
    if args.reader_v3:
        from .ink_reader_v3 import reader
    if args.output:
        args.output.mkdir(parents=True, exist_ok=False)
    read = reader(args.weights, fetch=args.fetch, threads=args.threads, fp32=args.fp32)
    results = []
    for name in PANEL:
        if args.only and args.only != name:
            continue
        row = record(args.cache / "panels", name, args.fetch)
        vol = scan(args.cache, name, args.fetch)

        def progress(i, n, calls):
            print(name, i, n, calls, flush=True)

        scores, stats = run(row, vol, read, progress, face=args.face)
        stats.update(face=args.face, reader='reader-v3' if args.reader_v3 else 'argus-v3')
        if args.output:
            np.save(args.output / (name + ".npy"), scores, allow_pickle=False)
        out = {k: assess(row, row[k]) for k in ("plain", "contrast")}
        out["axis_free"] = assess(row, scores)
        results.append(out)
        print(json.dumps({"scroll": name, "work": stats, "methods": out}), flush=True)
    if len(results) == 3:
        for k in results[0]:
            print(
                json.dumps(
                    {
                        "method": k,
                        **{
                            v: np.mean([r[k][v] for r in results], axis=0).tolist()
                            for v in ("ap", "higher", "margin")
                        },
                    }
                )
            )


if __name__ == "__main__":
    main()
