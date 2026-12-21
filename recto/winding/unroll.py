"""Trace a multi-turn PHerc. 139 surface from the native M7 field, with no input meshes."""

import argparse
import hashlib
import json
import time
import uuid
from pathlib import Path

import numpy as np
import tifffile
from scipy.ndimage import binary_erosion, label

from recto.stack.input import Scan

from .data import VOLUME
from .polar import build, directions, extend, quads, seed
from .restore import inputs
from .solver import incident


def grow(v, slabs):
    """Trace both ways in z, stopping each side when there are no more overlap cells."""
    first = seed(v)

    def packed(base):
        x, zs, _, _ = base
        print(f"z={zs[0]}  vertices={np.isfinite(x).sum()}", flush=True)
        return np.where(np.isfinite(x), 2 * x, -1).astype("<i2")

    rows = {4992: packed(first)}
    for side in (-1, 1):
        base = first
        for _ in range(slabs):
            x = base[0]
            end = x[-8:] if side > 0 else x[:8]
            if not np.isfinite(end).any():
                break
            z = int(base[1][0]) + side * 192
            if z < 0 or z + 192 > v.shape[0]:
                break
            base = extend(v, base, up=side)
            if not np.isfinite(base[0]).any():
                break
            rows[int(base[1][0])] = packed(base)
    steps = sorted(rows)
    return np.concatenate([rows[z] for z in steps]), steps[0], first[2], first[3]


def area_cosine(a, step=4096):
    x = a.astype("f4") * 0.5
    a, b, c, d = x[:-1, :-1], x[:-1, 1:], x[1:, 1:], x[1:, :-1]
    co = np.float32(np.cos(np.pi * 2 / step))
    si = np.float32(np.sin(np.pi * 2 / step))
    f, g, h = b * (2 * si), (a - b * co) * 2, (a * si) * (b - c)
    u, v, w = c * (2 * si), (d - c * co) * 2, (c * si) * (a - d)
    n1 = np.sqrt(f * f + g * g + h * h)
    n2 = np.sqrt(u * u + v * v + w * w)
    cosine = (f * u + g * v + h * w) / np.maximum(0.00001, n1 * n2)
    return (n1 + n2) * 0.5, cosine


def blocks(h, n=12):
    for j in range(0, h - 1, n):
        yield (j, min(j + n, h - 1))


def screen(x, report, cap=4, cosmin=0.1, gap=6):
    keep = x > 0
    close = 0
    worst = 10000
    limit = 0
    for t in range(4096, x.shape[1], 4096):
        a, b = x[:, :-t], x[:, t:]
        diff = a - b
        both = (a > 0) & (b > 0)
        if both.any():
            worst = min(worst, int(diff.min(where=both, initial=30000)))
        bad = both & (diff < 2 * gap * (t // 4096))
        close += int(bad.sum())
        keep[:, :-t] &= ~bad
        keep[:, t:] &= ~bad
        del both, diff, bad
    for a, b, d, e, t in [
        (x[:-1], x[1:], keep[:-1], keep[1:], 2),
        (x[:, :-1], x[:, 1:], keep[:, :-1], keep[:, 1:], cap),
    ]:
        bad = (a > 0) & (b > 0) & (abs(a - b) > 2 * t)
        limit += int(bad.sum())
        d &= ~bad
        e &= ~bad
        del bad
    fold = 0
    for i, j in blocks(len(x)):
        reg = keep[i : j + 1]
        ar, ca = area_cosine(x[i : j + 1])
        bad = (ca < cosmin) & quads(x[i : j + 1] > 0)
        fold += int(bad.sum())
        reg &= ~incident(bad)
    report.update(
        input_vertices=int((x > 0).sum()),
        spacing_violations=close,
        min_shared_spacing_vox=0.5 * worst if worst < 10000 else None,
        steep_edges=limit,
        folded_cells=fold,
    )
    return keep


def largest(face):
    g, n = label(face)
    if n == 0:
        raise ValueError("No complete connected cells")
    # Count in stripes so NumPy never widens the entire label image to int64.
    counts = np.zeros(n + 1, dtype=np.int64)
    for i in range(0, len(g), 64):
        counts += np.bincount(g[i : i + 64].ravel(), minlength=n + 1)
    return g == 1 + counts[1:].argmax(), n


def connected(keep, report):
    while True:
        candidates = quads(keep)
        main, n = largest(candidates)
        clean = incident(main)
        extra = quads(clean) & ~main
        if not extra.any():
            report.update(components=n, all_cells=int(candidates.sum()))
            return clean, main
        # The TIFXYZ mask induces all quads with four live corners.
        keep[:-1, :-1] &= ~extra


def measure(x, mask):
    total = 0.0
    worst = 1.0
    h = len(x)
    for i, j in blocks(h):
        ar, ca = area_cosine(x[i : j + 1])
        q = mask[i:j]
        total += ar[q].sum(dtype="f8")
        worst = min(worst, float(ca.min(initial=1, where=q)))
    return round(total * 0.0009362**2, 5), round(worst, 5)


def xyz(radius2, z0, start, ctr, i, j):
    d = directions(4096)[(start + np.arange(radius2.shape[1])) % 4096]
    r = radius2[i:j]
    points = np.empty(r.shape + (3,), "<f4")
    points[:, :, :2] = ctr + r[:, :, None] * 0.5 * d[None, :, :]
    points[:, :, 2] = z0 + 2 * np.arange(i, j)[:, None]
    points[r < 0] = -1
    return points


def export(path, radius2, z0, start, ctr):
    """Write float32, x/y/z in native T2 voxels. Scale is a nominal grid pitch."""
    path.mkdir()
    planes = [
        tifffile.memmap(
            path / (k + ".tif"),
            shape=radius2.shape,
            dtype="<f4",
            photometric="minisblack",
            metadata=None,
        )
        for k in "xyz"
    ]
    digest = hashlib.sha256()
    lo = np.full(3, np.inf)
    hi = -lo
    for i in range(0, len(radius2), 32):
        j = min(i + 32, len(radius2))
        points = xyz(radius2, z0, start, ctr, i, j)
        digest.update(points.tobytes())
        active = points[radius2[i:j] > 0]
        if len(active):
            lo = np.minimum(lo, active.min(axis=0))
            hi = np.maximum(hi, active.max(axis=0))
        for plane, data in zip(planes, np.moveaxis(points, -1, 0)):
            plane[i:j] = data
    for plane in planes:
        plane.flush()
    sha = digest.hexdigest()
    header = dict(
        uuid=str(uuid.uuid5(uuid.NAMESPACE_URL, "scroll-layers/" + sha)),
        type="seg",
        format="tifxyz",
        volume=VOLUME,
        scale=[0.5, 0.5],
        bbox=[lo.tolist(), hi.tolist()],
    )
    (path / "meta.json").write_text(json.dumps(header, indent=2) + "\n", encoding="utf-8")
    return sha


def stats(mask):
    return dict(
        cells=int(mask.sum()),
        axial_intervals=int(mask.any(axis=1).sum()),
        turn_span=round(float(mask.any(axis=0).sum() / 4096), 6),
    )


def analyze(radius2, report):
    keep, main = connected(screen(radius2, report), report)
    area, cosine = measure(radius2, main)
    report.update(stats(main), vertices=int(keep.sum()), area_cm2=area, min_cosine=cosine)
    radius2[~keep] = -1
    del keep
    smaller = binary_erosion(main, iterations=6)
    report["eroded_six"] = stats(largest(smaller)[0] if smaller.any() else smaller)
    return radius2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="New output directory")
    inputs(parser)
    parser.add_argument("--build", action="store_true", help="Compile turns.cpp in place with c++")
    parser.add_argument(
        "--slabs", type=int, default=2, help="Extra 192-slice slabs on each side, 0 to 64"
    )
    parser.add_argument(
        "--tifxyz", action="store_true", help="Also write a review mesh in the public T2 frame"
    )
    args = parser.parse_args()
    if args.out.exists() or not 0 <= args.slabs <= 64:
        parser.error("Use a new directory and 0 to 64 slabs per side")
    if args.build:
        build()
    t = time.monotonic()
    v = Scan(139, args.fetch or args.offline, online=args.fetch is not None, m7=args.m7)
    radius2, z0, start, ctr = grow(v, args.slabs)
    report = dict(
        volume=VOLUME,
        m7=v.keys["m7"],
        center_xy=ctr.tolist(),
        z0=z0,
        start=start,
        shape=list(radius2.shape),
    )
    analyze(radius2, report)
    report["radius2_sha256"] = hashlib.sha256(memoryview(radius2)).hexdigest()
    args.out.mkdir(parents=True)
    np.savez_compressed(args.out / "chart.npz", radius2=radius2, z0=z0, start=start, ctr=ctr)
    if args.tifxyz:
        report["xyz_sha256"] = export(args.out / "candidate.tifxyz", radius2, z0, start, ctr)
    report["seconds"] = round(time.monotonic() - t, 2)
    result = json.dumps(report, indent=2, allow_nan=False)
    (args.out / "report.json").write_text(result + "\n", encoding="utf-8")
    print(result)


if __name__ == "__main__":
    main()
