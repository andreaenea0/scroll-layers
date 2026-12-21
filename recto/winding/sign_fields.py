"""Reproduce the CT fields for the published sign test. No label enters prediction."""

import argparse
from itertools import product
from pathlib import Path
import sys
import time
import numpy as np
from scipy import ndimage as ndi

from .disk_ct import volume
from .ink_argus import reader
from .ink_tiles import blocks, readcube
from .ink_signs import Canvas, VOLUMES, cube_values, combine


def sample_patch(vol, points):
    """Trilinear sampling in a tight block, preserving native coordinates."""
    lo = np.floor(points.min(0)).astype(int)
    hi = np.floor(points.max(0)).astype(int) + 2
    if np.any(lo < 0) or np.any(hi > vol.shape):
        valid = np.all((points >= 0) & (points < np.array(vol.shape) - 1), axis=1)
        result = np.zeros(len(points), dtype="f4")
        if valid.any():
            result[valid] = sample_patch(vol, points[valid])
        return result
    if np.prod(hi - lo) > 128**3 * 16:
        if len(points) < 2:
            raise ValueError("Check geometry")
        return np.concatenate([sample_patch(vol, v) for v in np.array_split(points, 2)])
    unit = np.empty(tuple(hi - lo), dtype="u1")
    for key in product(*(range(a // 128, (b - 1) // 128 + 1) for a, b in zip(lo, hi))):
        src = vol.read("raw", "/".join(map(str, key)))
        tile = np.frombuffer(src, dtype="u1").reshape((128,) * 3)
        base = np.asarray(key) * 128
        a, b = np.maximum(lo, base), np.minimum(hi, base + 128)
        dst = tuple(slice(x, y) for x, y in zip(a - lo, b - lo))
        take = tuple(slice(x, y) for x, y in zip(a - base, b - base))
        unit[dst] = tile[take]
    return ndi.map_coordinates(unit, (points - lo).T, order=1, mode="constant", output=np.float32)


def mesh_patch(vol, c, box):
    """Sample at the canvas pitch with at least 48 pixels of context on each side."""
    a, b = np.reshape(box, (2, 2))
    shape = ((b - a + 96 + 31) // 32) * 32
    origin = a - (shape - b + a) // 2
    raw = np.zeros((*shape, 18), dtype="f4")
    offsets = np.arange(8.5, -9, -1)
    for y, x in product(range(0, shape[0], 96), range(0, shape[1], 96)):
        patch = raw[y : y + 96, x : x + 96]
        grid = np.indices(patch.shape[:2]).reshape(2, -1).T + origin + [y, x]
        p, d, ok = c.points(grid)
        if not ok.any():
            continue
        samples = p[ok, None, :] + offsets[None, :, None] * d[ok, None, :]
        patch[ok.reshape(patch.shape[:2])] = sample_patch(vol, samples.reshape(-1, 3)).reshape(
            -1, 18
        )
    return c.orient(raw), origin


def mesh_reference(c, vol, read):
    scores = []
    for r, s in zip(c.rows, c.samples, strict=True):
        slab, origin = mesh_patch(vol, c, r["box_yx"])
        f = read(np.ascontiguousarray(slab[..., 1:]))
        g = read(np.ascontiguousarray(slab[:, ::-1, 16::-1]))
        value = c.orient((f + g[:, ::-1]) * 0.5)
        coords = (s["grid"][s["ok"]] - origin).T
        scores.append(ndi.map_coordinates(value, coords, order=1))
    return np.concatenate(scores)


def store(path, value):
    temp = path.with_suffix(".wip.npy")
    np.save(temp, value, allow_pickle=False)
    temp.replace(path)


def stage(c, vol, read, parts, selected=None):
    """Optionally compute a disjoint list of crops. Requires a dedicated private cache."""
    q = c.queries()
    tiles = blocks(q)
    parts.mkdir(parents=True, exist_ok=True)
    for k in range(len(tiles)) if selected is None else selected:
        start, idx = tiles[k]
        path = parts / f"part-{k:03d}.npy"
        if path.exists():
            continue
        raw = readcube(vol, start)
        t0 = time.perf_counter()
        values, calls = cube_values(raw, read, q[idx] - start)
        store(path, values)
        print(
            c.number,
            k,
            len(tiles),
            calls,
            round(time.perf_counter() - t0, 2),
            file=sys.stderr,
            flush=True,
        )


def finish(c, vol, read, output):
    parts = output / str(c.number)
    q = c.queries()

    def stored(k, start, index):
        value = np.load(parts / f"part-{k:03d}.npy", allow_pickle=False)
        if (
            value.shape != (len(index),)
            or not np.isfinite(value).all()
            or value.min() < 0
            or value.max() > 1
        ):
            raise ValueError("Check cached scores")
        return value

    y = combine(q, blocks(q), stored)
    mesh = mesh_reference(c, vol, read)
    if mesh.shape != y[0].shape or not np.isfinite(mesh).all():
        raise ValueError("Check known surface")
    out = output / f"canvas-{c.number}.npz"
    with out.open("xb") as h:
        np.savez(h, center=y[0], minus12=y[1], plus12=y[2], mesh=mesh)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument(
        "output", type=Path, help="Dedicated private directory for this version only"
    )
    parser.add_argument("--weights", type=Path, required=True)
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument(
        "--canvas", nargs="+", type=int, choices=range(1, 7), default=list(range(1, 7))
    )
    a = parser.parse_args()
    read = reader(a.weights, fetch=a.fetch, threads=a.threads)
    for i in a.canvas:
        c = Canvas(a.cache, i, a.fetch)
        vol = volume(c.scroll, VOLUMES[c.scroll][:14], a.cache, a.fetch, c.ct)
        if (a.output / f"canvas-{i}.npz").exists():
            continue
        stage(c, vol, read, a.output / str(i))
        finish(c, vol, read, a.output)


if __name__ == "__main__":
    main()
