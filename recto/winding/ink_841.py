"""Reproduce the 60,213-position public PHerc. 841 surface benchmark.

Segment geometry, labels and known normals are for scoring only.
"""

import argparse
import json
import sys
import urllib.request as U
from pathlib import Path

import numpy as np
import tifffile
import zarr
from scipy import ndimage as ndi
from sklearn.metrics import average_precision_score, roc_auc_score

from .disk_ct import volume
from .ink_argus import reader
from .ink_cube import InkCube
from .ink_tiles import check_dense, evaluate, readcube, tilt

base = "https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/PHerc0841/segments/"
targets = {
    "20260220213127-w00": [[312, 624], [416, 624], [520, 520]],
    "20260220214732-auto_grown_20260220144552896": [[520, 312], [156, 416]],
    "20260221022814-auto_grown_20260220174252405": [[208, 468]],
}
tags = ("20260319124803-2.403um", "20250821151531-9.366um")
labels = "ink-labels/2.403um-volume-20260319124803/20260918/"


def obtain(root, key, online):
    path = root / key
    if not online and not path.is_file():
        raise FileNotFoundError(path)
    if not path.is_file():
        with U.urlopen(base + key, timeout=45) as r:
            data = r.read(80000001)
            if len(data) > 80000000:
                raise ValueError("Check file size")
        path.parent.mkdir(exist_ok=True, parents=True)
        with path.open("xb") as f:
            f.write(data)
    return path


def label(root, k, name, iy, ix, online):
    key = k + "/" + labels + name + ".zarr/0/"
    ds = obtain(root, key + "zarr.json", online)
    spec = json.loads(ds.read_bytes())
    if not all(
        a <= b for a, b in zip(spec["shape"], spec["chunk_grid"]["configuration"]["chunk_shape"])
    ):
        raise ValueError("Check geometry")
    obtain(root, key + "c/0/0", online)
    arr = zarr.open_array(str(ds.parent), mode="r")
    cy, cx = [a.clip(0, n - 1) for a, n in zip([iy, ix], arr.shape)]
    return arr.vindex[cy, cx] > 0


def grid(root, k, t, online):
    top = k + "/mesh/" + k.split("-")[0] + "-on-" + t + ".tifxyz/"
    v = np.stack(
        [tifffile.imread(obtain(root, top + c + ".tif", online)) for c in "xyz"], -1
    ).astype(float)
    v[~(v > 0).all(-1)] = np.nan
    return v, np.array(json.loads(obtain(root, top + "meta.json", online).read_bytes())["scale"])


def points(root, k, online, *, include_other=False):
    """Sample each public mask and map the two meshes by the half-cell rule."""
    a, s = grid(root, k, tags[0], online)
    b, _ = grid(root, k, tags[1], online)
    h, w = a.shape[:2]
    selected = np.zeros((h, w), np.int8)
    for j, (i, x) in enumerate(targets[k]):
        selected[i : i + 104, x : x + 104] = j + 1

    r, c = np.indices((h, w)).reshape(2, -1) if include_other else np.where(selected)
    canvas_y = np.rint(r / s[1]).astype(int)
    canvas_x = np.rint(c / s[0]).astype(int)
    live = label(root, k, "supervision", canvas_y, canvas_x, online) & label(
        root, k, "validation", canvas_y, canvas_x, online
    )
    ink = label(root, k, "inklabels", canvas_y, canvas_x, online)

    def map_at(dr, dc):
        fy = (r + dr + 0.5) * (b.shape[0] / h) - 0.5
        fx = (c + dc + 0.5) * (b.shape[1] / w) - 0.5
        return np.stack(
            [
                ndi.map_coordinates(v, [fy, fx], order=1, mode="constant", cval=np.nan)
                for v in b.transpose(2, 0, 1)
            ],
            axis=-1,
        )

    positions = map_at(0, 0)
    n = np.cross(map_at(0, 1) - map_at(0, -1), map_at(1, 0) - map_at(-1, 0))
    n = n / np.linalg.norm(n, axis=1)[:, None]
    ok = (
        live
        & np.isfinite(positions).all(-1)
        & np.isfinite(n).all(-1)
        & np.isfinite(a[r, c]).all(-1)
    )
    return positions[ok, ::-1], n[ok, ::-1], ink[ok], selected[r, c][ok], r[ok], c[ok]


def axis(root, online):
    name = "PHerc0841__20250821151531.json"
    u = (
        "https://raw.githubusercontent.com/ericnyt/vesuvius-3d-recto-stos/c322b77e830dde5fef8e264a37d8a7601706ea9f/configs/umbilicus/"
        + name
    )
    path = root / name
    if online and not path.exists():
        with U.urlopen(u, timeout=40) as f:
            data = f.read(20000)
        json.loads(data)
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as f:
            f.write(data)
    line = np.array(json.loads(path.read_bytes())["points_zyx"], dtype=float)
    if line.shape != (9, 3) or not np.isfinite(line).all() or np.any(np.diff(line[:, 0]) <= 0):
        raise ValueError("Check umbilicus coordinates")
    return line


def metrics(y, score):
    def one(v):
        return dict(
            auc=float(roc_auc_score(y, v)),
            ap=float(average_precision_score(y, v)),
            zeros=int((v == 0).sum()),
        )

    return dict(
        points=len(y),
        ink=int(y.sum()),
        point=one(score[:, 4]),
        band=one(score.max(1)),
        by_offset=[float(roc_auc_score(y, v)) for v in score.T],
    )


def measure(index, root, online, v, line, read, *, dense=False, check=False):
    key = list(targets)[index]
    p, n, y, t, r, c = points(root, key, online)
    if (len(y), int(y.sum())) != [(30905, 7432), (18750, 6114), (10558, 2495)][index]:
        raise ValueError("Check data revision and label mapping")
    q = (p[:, None, :] + np.arange(-4, 5)[None, :, None] * n[:, None, :]).reshape(-1, 3)
    if check:
        # The most queried crop on the development segment.
        start = np.array([14208, 4032, 3456])
        local = q[((q >= start) & (q < start + 256)).all(1)] - start
        result = check_dense(InkCube(readcube(v, start), tilt(start, line), read), local)
        return dict(segment=key, crop_zyx=start.tolist(), **result)

    def progress(i, n):
        if i % 10 == 0 or i == n:
            print(f"{key}  {i}/{n}", file=sys.stderr, flush=True)

    scores, info = evaluate(v, line, read, q, dense=dense, progress=progress)
    values = scores.reshape(-1, 9)
    rows = [metrics(y[t == a], values[t == a]) for a in range(1, len(targets[key]) + 1)]
    return dict(segment=key, **metrics(y, values), tiles=rows, **info)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="New directory for numerical results")
    parser.add_argument("--weights", type=Path, required=True)
    parser.add_argument(
        "--segment", type=int, choices=[0, 1, 2], help="Default runs all three segments"
    )
    access = parser.add_mutually_exclusive_group(required=True)
    access.add_argument("--fetch", type=Path, help="Allow downloads into this cache")
    access.add_argument("--offline", type=Path, help="Use only this existing cache")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--dense", action="store_true", help="Reconstruct all voxels, including unsampled sheets"
    )
    mode.add_argument(
        "--check-dense", action="store_true", help="Compare the two modes on one development crop"
    )
    a = parser.parse_args()
    if a.check_dense and a.segment not in (0, None):
        parser.error("The check uses segment 0")
    cache = a.fetch or a.offline
    online = bool(a.fetch)
    root = cache / "benchmark841"
    line = axis(root, online)
    v = volume("PHerc0841", "20250821151531", cache, online)
    read = reader(a.weights, fetch=online)
    a.out.mkdir(parents=True)
    summary = []
    indices = ([0] if a.check_dense else range(3)) if a.segment is None else [a.segment]
    for i in indices:
        row = measure(i, root, online, v, line, read, dense=a.dense, check=a.check_dense)
        (a.out / f"segment-{i}.json").write_text(json.dumps(row, indent=2) + "\n")
        print(json.dumps(row), flush=True)
        summary.append(row)
    if len(summary) == 3:
        print(
            json.dumps(
                {
                    key + "_macro_auc": float(np.mean([r[key]["auc"] for r in summary]))
                    for key in ("point", "band")
                }
            )
        )


if __name__ == "__main__":
    main()
