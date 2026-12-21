"""Check a PHerc. 139 fork against the actual exported triangles from Trace and HoloLock."""

import argparse
import json
from pathlib import Path

import numpy as np
import tifffile
from scipy.ndimage import label

from recto.stack.atlas_eval import Collector

from .data import read_xyz
from .peers import AXIS, HIGH, LOW
from .polar import directions
from .solver import area_map, dot, faces, incident


def native(chart):
    with np.load(chart, allow_pickle=False) as rec:
        z = int(rec["z0"])
        start = int(rec["start"])
        ctr = rec["ctr"]
        x = rec["radius2"][(4992 - z) // 2 : (5184 - z) // 2]
    if x.shape != (96, 36856) or start != -12126 or not np.array_equal(ctr, AXIS):
        raise ValueError("Check chart and center")
    return np.where(x > 0, x * 0.5, np.nan).astype("f4"), np.arange(4992, 5184, 2), start, ctr


def cross(p, d):
    return p[..., 0] * d[..., 1] - p[..., 1] * d[..., 0]


def rays(S, c, ctr, m):
    """Sample each contour, retaining visits identified by the original column index."""
    a, b = S[:, 0] - ctr, S[:, 1] - ctr
    T = np.arctan2(a[:, 1], a[:, 0])
    diff = np.arctan2(cross(a, b), dot(a, b))
    j0 = np.ceil((T + np.minimum(diff, 0)) * m / (2 * np.pi)).astype(int)
    j1 = np.ceil((T + np.maximum(diff, 0)) * m / (2 * np.pi)).astype(int)
    nn = j1 - j0
    k = np.repeat(np.arange(len(nn)), nn)
    j = (j0[k] + np.arange(len(k)) - np.repeat(np.cumsum(nn) - nn, nn)) % m
    d = directions(m)[j]
    den = cross(d, b[k] - a[k])
    r = cross(a[k], b[k]) / den
    return j, c[k], r, np.sign(den).astype(np.int32)


def intersections(q, w, ctr, zs):
    # Evaluate actual intersections of HX triangles with rays from the shared axis.
    r, c = np.where(faces(q))
    v = np.stack(
        [
            np.column_stack([q[r + i, c + j], w[r + i, c + j]])
            for i, j in [(0, 0), (1, 0), (1, 1), (0, 1)]
        ],
        axis=1,
    )
    p = np.concatenate([v[:, [0, 1, 2]], v[:, [0, 2, 3]]], axis=0)
    lo = p[..., 2].min(axis=1)
    hi = p[..., 2].max(axis=1)
    rows = []
    for i, z in enumerate(zs):
        use = (lo <= z) & (hi > z)
        t = p[use].astype(float)
        if not len(t):
            continue
        side = t[..., 2] > z
        u = np.roll(t, -1, axis=1)
        j, b = np.where(side != np.roll(side, -1, axis=1))
        a = t[j, b]
        d = u[j, b]
        alpha = (z - a[:, 2]) / (d[:, 2] - a[:, 2])
        P = (a * (1 - alpha[:, None]) + d * alpha[:, None]).reshape(-1, 2, 4)
        J, K, R, S = rays(P[:, :, :2], np.arange(len(P)), ctr, 4096)
        H = P[K]
        A = H[:, 0, :2]
        B = H[:, 1, :2]
        points = ctr + R[:, None] * directions(4096)[J]
        tau = dot(points - A, B - A) / np.clip(dot(B - A, B - A), 1e-12, None)
        W = H[:, 0, 3] * (1 - tau) + H[:, 1, 3] * tau
        valid = np.isfinite(R) & np.isfinite(W) & (R > 0)
        rows.append(np.column_stack([np.full(len(J), i), J, R, W])[valid])
    if not rows:
        return np.empty((0, 4))
    return np.vstack(rows)


def align(chart, folder):
    x, zs, start, ctr = native(chart)
    root = folder / "piece-0000"
    q = np.stack([tifffile.imread(root / f"{s}.tif") for s in "xyz"], axis=-1)
    w = tifffile.imread(root / "w.tif")
    t = np.load(root / "quality.npy", allow_pickle=False)
    if not np.array_equal(t > 0, (q > 0).all(axis=2)):
        raise ValueError("Check Trace coverage")
    z, j, r, f = intersections(q, w, ctr, zs).T
    j = j.astype(int)
    z = z.astype(int)
    # One integer origin between angular charts for the entire slab.
    col = j + (11 - np.rint(f + j / 4096).astype(int)) * 4096 - start
    valid = (col >= 0) & (col < x.shape[1])
    y = np.full_like(x, np.nan)
    y[z[valid], col[valid]] = r[valid]
    err = abs(x - y)
    diff = err[np.isfinite(err)]
    report = dict(
        chart_positions=int(np.isfinite(x).sum()),
        trace_positions=int(np.isfinite(y).sum()),
        common=len(diff),
        within2=int((diff <= 2).sum()),
        within4=int((diff <= 4).sum()),
        median=round(float(np.median(diff)), 4),
        p90=round(float(np.percentile(diff, 90)), 4),
    )
    return (x, y, zs, start, ctr), report


def pieces(folder):
    summary = []
    for f in sorted(folder.glob("piece-*/quality.npy")):
        q = read_xyz(f.parent)
        g, n = label(faces(q))
        if not n:
            continue
        sizes = np.bincount(g.ravel())[1:]
        component = 1 + sizes.argmax()
        area = area_map(q)
        best = g == component
        w = tifffile.imread(f.parent / "w.tif")
        summary.append(
            dict(
                name=f.parent.name,
                components=n,
                total=int(sizes.sum()),
                area=float(area.sum()),
                largest_cells=int(best.sum()),
                largest_area=float(area[best].sum()),
                turn_span=float(np.ptp(w[incident(best)])),
            )
        )
    return dict(
        pieces=len(summary),
        components=sum(r["components"] for r in summary),
        total=sum(r["total"] for r in summary),
        area=sum(r["area"] for r in summary),
        largest=max(summary, key=lambda r: r["largest_area"]),
    )


def branch(pair, folder):
    x, y, zs, start, ctr = pair
    cols = np.arange(x.shape[1])
    use = np.isfinite(x + y) & (cols >= 5410) & (cols <= 5680) & (zs[:, None] >= 5044)
    i, j = np.where(use)
    d = np.column_stack([directions(4096)[(j + start) % 4096], np.zeros(len(i))])
    first = (x[i, j] + y[i, j]) * 0.5 - 75
    p = np.column_stack([np.tile(ctr, (len(i), 1)), zs[i]]) + d * first[:, None]
    t = np.full(len(p), 150.0)

    def inside(r):
        loc = p + d * r[i, j, None] - first[:, None] * d
        return ((loc >= LOW) & (loc < HIGH)).all(-1)

    valid = inside(x) & inside(y)
    agree = (abs(x[i, j] - y[i, j]) <= 2) & valid
    separate = (abs(x[i, j] - y[i, j]) >= 8) & valid
    tie = (j >= 5630) & agree
    before = (j < 5600) & separate
    files = sorted((folder / "tifxyz").glob("*/x.tif"))
    if not files:
        raise ValueError("Missing HoloLock exports")
    score = []
    all_x = np.full(len(p), np.inf)
    all_y = np.full(len(p), np.inf)
    ctx = Collector(p, d, t, output=True)
    try:
        for f in files:
            q = read_xyz(f.parent)
            comp, n = label(faces(q))
            r = ctx.read(q)
            if not len(r):
                continue
            row, col = np.divmod(r["face"] // 2, q.shape[1])
            cid = comp[row, col]
            if np.any(cid == 0):
                raise ValueError("Hit outside complete cell")
            for c in np.unique(cid):
                pos = cid == c
                ids = r["ray"][pos]
                depth = r["depth"][pos] + first[ids]
                low = np.full(len(p), np.inf)
                high = np.full(len(p), np.inf)
                np.minimum.at(low, ids, np.abs(depth - x[i[ids], j[ids]]))
                np.minimum.at(high, ids, np.abs(depth - y[i[ids], j[ids]]))
                np.minimum(all_x, low, out=all_x)
                np.minimum(all_y, high, out=all_y)

                def tally(m):
                    return [int(((h <= 2) & m).sum()) for h in (low, high)]

                score.append(
                    dict(
                        mesh=f.parent.name,
                        component=int(c),
                        cells=int((comp == c).sum()),
                        common_side=tally(tie),
                        distinct=tally(separate),
                        early_distinct=tally(before),
                        agreed=tally(agree),
                    )
                )
    finally:
        ctx.close()
    return dict(
        files=len(files),
        rays=len(i),
        inside=int(valid.sum()),
        common_side=int(tie.sum()),
        agreed=int(agree.sum()),
        distinct=int(separate.sum()),
        early_distinct=int(before.sum()),
        any_component=[int(((h <= 2) & separate).sum()) for h in (all_x, all_y)],
        both_any=int(((all_x <= 2) & (all_y <= 2) & separate).sum()),
        components=score,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chart", type=Path)
    parser.add_argument("trace", type=Path)
    parser.add_argument("hololock", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    pair, stats = align(args.chart, args.trace)
    report = dict(slab=stats, trace=pieces(args.trace), contact=branch(pair, args.hololock))
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(report, f, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
