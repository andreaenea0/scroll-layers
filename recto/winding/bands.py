"""Find uninterrupted rectangles and check CT profiles in three acquisitions of PHerc. 139."""

import argparse
import json
from pathlib import Path

import numpy as np
from PIL import Image
from scipy.ndimage import minimum_filter1d

from recto.stack.input import Scan

from .chart_reader import load
from .contact import align
from .corroborate import contrast, signals
from .panels import grey
from .polar import quads
from .solver import unit
from .unroll import export, measure, xyz


def longest(row):
    ends = np.flatnonzero(np.diff(np.r_[False, row, False])).reshape(-1, 2)
    if not len(ends):
        return 0, 0
    size = ends[:, 1] - ends[:, 0]
    return int(ends[size.argmax(), 0]), int(size.max())


def widest(x, z0, turn=4096):
    """Each positive corner mask induces cells. Use only uninterrupted runs of those cells."""
    previous = np.zeros(x.shape[1] - 1, dtype="i4")
    best = {k: [0, None] for k in [turn, 2 * turn]}
    lengths = []
    winner = [0, None]
    for start in range(0, len(x) - 1, 48):
        active = quads(x[start : start + 49] > 0)
        z = np.arange(start + 1, start + len(active) + 1, dtype="i4")[:, None]
        w = np.where(active, 0, z)
        w[0] = np.maximum(previous, w[0])
        b = np.maximum.accumulate(w, axis=0)
        previous = b[-1].copy()
        heights = z - b
        for width in best:
            if width > heights.shape[1]:
                continue
            u = minimum_filter1d(heights, size=width, axis=1)[
                :, width // 2 : heights.shape[1] - width + 1 + width // 2
            ]
            i, j = np.unravel_index(u.argmax(), u.shape)
            h = int(u[i, j])
            if h > best[width][0]:
                best[width] = [h, [int(z0 + 2 * (start + 1 + i - h)), int(j), int(j + width), h]]
        for k, r in enumerate(active):
            j, n = longest(r)
            lengths.append(n)
            if n > winner[0]:
                h = 1
                while (
                    start + k + h < len(x) - 1 and (x[start + k + h + 1, j : j + n + 1] > 0).all()
                ):
                    h += 1
                winner = [n, [int(z0 + 2 * (start + k)), j, j + n, h]]
    v = np.asarray(lengths)
    return dict(
        turn=best[turn][1],
        twice=best[2 * turn][1],
        long=winner[1],
        nonempty=int((v > 0).sum()),
        rows={str(k): int((v >= turn * k).sum()) for k in [0.25, 0.5, 1, 1.5, 2, 2.5, 3]},
        turn_percentiles=np.percentile(v[v > 0] / turn, [0, 10, 50, 90, 100]).round(6).tolist()
        if v.any()
        else [],
    )


def patches(chart, trace):
    x, z0, start, ctr = load(chart)
    best = widest(x, z0)
    del x
    (x, y, zs, start, ctr), h = align(chart, trace)
    if h["within2"] != 2057394:
        raise ValueError("Check pilot comparison")
    result = {}
    for tag in ["turn", "twice", "long"]:
        z, c, end, height = best[tag]
        i = (z - zs[0]) // 2
        if i < 0 or i + height >= len(x):
            raise ValueError("Band outside pilot")
        patch = x[i : i + height + 1, c : end + 1]
        if not np.isfinite(patch).all():
            raise ValueError("Missing surface")
        r = (patch * 2).astype("i2")
        q = xyz(r, z, start + c, ctr, 0, len(r)).astype("f8")
        gap = abs(y[i : i + height + 1, c : end + 1] - patch)
        meta = dict(
            shape=r.shape,
            z=z,
            start=c,
            end=end,
            area=measure(r, quads(r > 0)),
            width_vox=np.linalg.norm(np.diff(q, axis=1), axis=2).sum(axis=1).round(2).tolist(),
            pitch_vox=(patch[:, :-4096] - patch[:, 4096:]).min(axis=1).tolist(),
            points=patch.size,
            trace=int(np.isfinite(gap).sum()),
            two=int((gap <= 2).sum()),
            four=int((gap <= 4).sum()),
            over8=int((gap >= 8).sum()),
        )
        result[tag] = (meta, r, start + c, ctr, q)
    return best, result


def profiles(v, q):
    a, b, k, d = q[:-1, :-1], q[:-1, 1:], q[1:, 1:], q[1:, :-1]
    normal = unit(np.cross(k - a, d - b))
    p = (k + a) * 0.5
    ij = np.indices(p.shape[:2]).reshape(2, -1)
    pts = dict(p=p.reshape(-1, 3), n=normal.reshape(-1, 3), r=ij[0], c=ij[1])
    s = [-6, -3, 0, 3, 6]
    common = np.ones(len(pts["p"]), bool)
    cand = []
    strips = []
    rep = {}
    for key in ["raw", "jan", "apr"]:
        values, w = signals(v, pts, key)
        good, signal = contrast(values, w, s)
        cand.append(signal)
        common &= good
        pair = np.array(cand)
        allpos = (pair > 0).all(axis=0)
        allbest = (pair.argmax(axis=2) == 2).all(axis=0)
        active = allpos[common]
        pos = common & allpos[:, 2]
        bins = (ij[1] // 256).astype(int)
        rep[key] = dict(
            valid=int(good.sum()),
            positive=(signal[good] > 0).sum(axis=0).tolist(),
            joint=int(common.sum()),
            both=active.sum(axis=0).tolist(),
            best=int((allbest & common).sum()),
            counts=np.bincount(bins[common], minlength=int(bins.max() + 1)).tolist(),
            hits=np.bincount(bins[pos], minlength=int(bins.max() + 1)).tolist(),
        )
        strips.append(grey(values[:, w == 1.5]).reshape(p.shape[:2]))
    return rep, strips


def write_views(strips, target):
    # The upper row of each group is the native scan, then January and April.
    h, w = strips[0].shape
    if w != 4096:
        raise ValueError("Expected one turn")
    block = 2 * h + 3
    frame = np.zeros((4 * (3 * block + 8) - 11, 1024), dtype="u1")
    for j in range(4):
        for i, s in enumerate(strips):
            top = j * (3 * block + 8) + i * block
            frame[top : top + 2 * h] = np.repeat(s[:, j * 1024 : j * 1024 + 1024], 2, axis=0)
    Image.fromarray(frame).save(target)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chart", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--trace", type=Path, required=True)
    parser.add_argument("--fetch", type=Path, required=True)
    parser.add_argument("--tifxyz", action="store_true")
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    v = Scan(139, args.fetch, online=True)
    bounds, grids = patches(args.chart, args.trace)
    report = dict(rectangles=bounds)
    for tag, (meta, r, start, ctr, q) in grids.items():
        scores, images = profiles(v, q)
        report[tag] = dict(band=meta, **scores)
        if args.tifxyz:
            report[tag]["xyz_sha256"] = export(args.out / f"{tag}.tifxyz", r, meta["z"], start, ctr)
        if tag == "turn":
            write_views(images, args.out / "band-139.png")
        print(tag, report[tag]["apr"]["joint"], flush=True)
    (args.out / "bands.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
