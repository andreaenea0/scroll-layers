"""Query a single axis-free CT field on the PHerc. 211 development strip."""

import argparse
import hashlib
import json
from pathlib import Path
import tempfile
import time

import cv2
import numpy as np
from . import folio_211 as f, folio_inputs as data
from .ink_cube import InkCube
from .ink_tiles import blocks, coords, tent

NAMES = ("reference", "plus12", "minus12", "cubic", "loft", "folio")


def queries(scan, seg):
    mesh = np.stack(
        [f.checked(seg / data.GRID / (c + ".tif"), h) for c, h in zip("xyz", f.MESH_HASH)], -1
    )
    ref = np.stack([f.section(mesh, z, f.COLS) for z in f.ZS])
    p = np.stack([ref[:, :, 0], ref[:, :, 1], np.broadcast_to(f.ZS[:, None], ref.shape[:2])], -1)
    margin = (f.ZS - f.ZS[0])[:, None]
    ok = np.isfinite(ref).all(-1) & (margin >= 40) & (margin <= f.ZS[-1] - f.ZS[0] - 40)
    ok &= (f.COLS >= f.COLUMNS[0] + 2) & (f.COLS <= f.COLUMNS[-1] - 2)
    temp = p.copy()
    # Fill for finite differences only. Missing positions never enter the score.
    for row in temp:
        good = np.isfinite(row[:, 0])
        for j in [0, 1]:
            row[:, j] = np.interp(np.arange(len(row)), np.where(good)[0], row[good, j])
    normal = np.cross(np.gradient(temp, axis=1), np.gradient(temp, axis=0))[ok]
    normal /= np.linalg.norm(normal, axis=-1, keepdims=True)
    loc = p[ok]
    spots = [loc, loc + 12 * normal, loc - 12 * normal]
    grids, pins, _ = f.solve(scan, f.guides(mesh))
    ii = np.nonzero(ok)[0]
    for name in NAMES[3:]:
        g = grids[name].astype(float)
        _, u, _ = f.compare(ref, g, pins)
        t = u[ok]
        j = np.clip(t.astype(int), 0, g.shape[1] - 2)
        spots.append(g[ii, j] + (t - j)[:, None] * (g[ii, j + 1] - g[ii, j]))
    q = np.ascontiguousarray(np.concatenate(spots)[:, ::-1])
    if len(q) != 119768 * len(NAMES) or not np.isfinite(q).all():
        raise ValueError("Check evaluation coordinates")
    return q, ref, ok


def coverage(q):
    """If the 192 lattice lacks complete data, use the 128 lattice at that point."""
    m = set(data.blocks())
    shift = np.array([8576, 0, 0])
    todo = np.arange(len(q))
    for stride in (192, 128):
        present = np.zeros(len(q), bool)
        for a, k in blocks(q[todo] - shift, stride):
            start = a + shift
            if all(t in m for t in coords(start)):
                idx = todo[k]
                present[idx] = True
                yield start, idx, stride
        todo = todo[~present[todo]]
        if not len(todo):
            return
    raise ValueError(f"{len(todo)} probes outside the two complete lattices")


def tile_scores(raw, start, local, model, root):
    """The cache is private to one experiment and one version of the model."""
    sha = hashlib.sha256(b"folio-cube-argus-v3-v1")
    for x in (raw, start, local):
        sha.update(np.ascontiguousarray(x))
    path = root / (sha.hexdigest() + ".npz")
    if not path.exists():
        t = time.monotonic()
        cube = InkCube(raw, None, model)
        score = cube.at(local)
        seconds = time.monotonic() - t
        with tempfile.TemporaryDirectory(dir=root) as folder:
            temp = Path(folder) / "score.npz"
            np.savez(temp, score=score, seconds=seconds, calls=cube.calls)
            temp.replace(path)
    with np.load(path, allow_pickle=False) as inp:
        scores = inp["score"]
        if scores.shape != (len(local),) or not np.isfinite(scores).all():
            raise ValueError("Invalid cached scores")
        return scores, int(inp["calls"]), float(inp["seconds"])


def predict(scan, q, model, root):
    root.mkdir(exist_ok=True, parents=True)
    plan = list(coverage(q))
    num = np.zeros(len(q))
    den = np.zeros(len(q))
    secondary = np.zeros(len(q), bool)
    calls = 0
    seconds = 0.0
    for i, (start, idx, stride) in enumerate(plan, 1):
        a = scan[tuple(slice(int(k), int(k) + 256) for k in start)]
        local = q[idx] - start
        vals, nc, t = tile_scores(a, start, local, model, root)
        w = tent(local)
        num[idx] += w * vals
        den[idx] += w
        if stride == 128:
            secondary[idx] = True
        calls += nc
        seconds += t
        print(i, len(plan), stride, nc, round(t, 1), flush=True)
    if not (den > 0).all():
        raise ValueError("Uncovered probe")
    scores = (num / den).astype("f4").reshape(len(NAMES), -1)
    meta = dict(
        crops=len(plan),
        secondary_crops=sum(1 for _, _, s in plan if s == 128),
        secondary_points=secondary.reshape(len(NAMES), -1).sum(axis=1).tolist(),
        calls=calls,
        seconds=round(seconds, 2),
    )
    return dict(zip(NAMES, scores)), meta


def compare(scores, ref, ok, seg):
    target = {}
    for name, (suffix, h) in f.SCORES.items():
        img = f.checked(seg / "ink-detection" / (f.PREFIX + suffix + ".tif"), h)
        target[name] = (f.interp(img, 20 * ref[:, :, 2] - 0.5, 20 * f.COLS - 0.5) / 255.0)[ok]
    result = {}
    for k, v in scores.items():
        result[k] = {name: float(np.corrcoef(v, t)[0, 1]) for name, t in target.items()}
    center = scores["reference"]
    sides = 0.5 * (scores["plus12"] + scores["minus12"])
    entry = dict(
        n=int(len(center)),
        correlation=result,
        center_above_mean=int((center > sides).sum()),
        center_ties=int((center == sides).sum()),
    )
    return entry


def main():
    from .ink_region import source
    from .ink_argus import reader

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path, help="Verified folio_inputs.py folder")
    p.add_argument("cache", type=Path, help="Dedicated private score cache")
    p.add_argument("--weights", type=Path, required=True, help="Pinned Argus v3 checkpoint")
    args = p.parse_args()
    cv2.setNumThreads(1)
    data.prepare(args.folder)
    scan = source(args.folder / "local.zarr")
    seg = args.folder / "segment"
    q, ref, ok = queries(scan, seg)
    scores, meta = predict(scan, q, reader(args.weights, threads=1), args.cache)
    print(json.dumps(dict(**meta, **compare(scores, ref, ok, seg)), allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
