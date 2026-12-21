"""Fit one continuous papyrus strip between two sparsely marked XY slices.

Guides are corresponding XYZ pairs ordered along the sheet. No winding number,
reference mesh, pretrained model, or text signal enters the fit.
"""

import argparse
import json
from pathlib import Path
import uuid
import cv2
import numpy as np
from scipy import ndimage as ndi
from scipy.fft import dctn, idctn
from scipy.interpolate import CubicSpline
import tifffile

from .folio_field import Window, field, normal, sample, unit


def arclen(p):
    return np.r_[0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=-1))]


def uniform(p, f):
    s = arclen(p)
    return np.stack([np.interp(f * s[-1], s, v) for v in p.T], -1)


def tangent(F, xy, old):
    vec = cv2.remap(
        F, xy.astype("f").reshape(-1, 1, 2), None, cv2.INTER_LINEAR, borderMode=cv2.BORDER_REPLICATE
    )[:, 0]
    a = 0.5 * np.arctan2(vec[:, 1], vec[:, 0])
    u = np.stack([np.cos(a), np.sin(a)], axis=-1)
    return u * np.where(np.sum(old * u, axis=1, keepdims=True) < 0, -1.0, 1.0)


def tracks(F, marks):
    # Launch from both sides of each gap, with the sign set by the order of the marks.
    u = unit(np.diff(marks, axis=0))
    p = np.vstack([marks[:-1], marks[1:]])
    dirs = np.vstack([u, -u])
    path = [p]
    for _ in range(625):
        start = tangent(F, p, dirs)
        dirs = tangent(F, p + start, start)
        p = p + 2.0 * dirs
        path.append(p)
    return np.stack(path).transpose(1, 0, 2).reshape(2, len(u), -1, 2)


def near(q, end):
    dist = np.linalg.norm(q - end, axis=-1)
    k = min(len(q), int(1.95 * dist[0] / 2 + 60))
    best = max(1, int(np.argmin(dist[:k])))
    return q[: best + 1]


def segments(F, p):
    left, right = tracks(F, p)
    anchors = arclen(p)
    curve = CubicSpline(anchors, p, axis=0)
    pieces = []
    misses = []
    for j, (a, b) in enumerate(zip(left, right, strict=True)):
        f, r = near(a, b[0]), near(b, a[0])
        miss = max(np.linalg.norm(f[-1] - b[0]), np.linalg.norm(r[-1] - a[0]))
        D = np.linalg.norm(a[0] - b[0])
        if D < 84 or miss > 32:
            # Close marks constrain a bend. Flag long, unresolved runs for review.
            seg = curve(np.linspace(anchors[j], anchors[j + 1], int(D / 2) + 2))
        else:
            t = np.linspace(0, 1, max(len(f), len(r)))
            x, y = uniform(f, t), uniform(r[::-1], t)
            seg = x + (y - x) * t[:, None]
        pieces.append(seg)
        misses.append(float(miss))
    return pieces, np.array(misses)


def connect(parts, height):
    pairs = []
    pins = [0]
    for a, b in zip(*parts, strict=True):
        count = max(1, int(np.rint(0.5 * (arclen(a)[-1] + arclen(b)[-1]) / 4)))
        t = np.linspace(0, 1, count + 1)
        sides = np.stack([uniform(a, t), uniform(b, t)])
        pairs.append(sides[:, int(bool(pairs)) :])
        pins.append(pins[-1] + count)
    lower, upper = np.concatenate(pairs, axis=1)
    f = np.linspace(0.0, 1.0, height)[:, None, None]
    return (lower + (upper - lower) * f).astype("f"), np.array(pins)


def pinned(shape, pins):
    """Cosine solve with the displacement fixed at every supplied point."""
    dz, ds = (2 - 2 * np.cos(np.arange(n, dtype="f") * np.pi / n) for n in shape)
    d = dz[:, None] + ds[None, :]
    inv = 1 / (d + 1.5e-5 + 1.8 * d * d)

    def solve(v):
        return idctn(dctn(v, norm="ortho") * inv, norm="ortho")

    pos = np.r_[pins, pins + (shape[0] - 1) * shape[1]]
    # The correction is a linear combination of screened Green functions.
    green = np.empty((np.prod(shape), len(pos)), "f")
    for j, ij in enumerate(pos):
        tmp = np.zeros(shape, "f")
        tmp.flat[ij] = 1
        green[:, j] = solve(tmp).ravel()
    small = np.linalg.inv(green[pos])

    def anchored(rhs):
        x = solve(rhs)
        x -= (green @ (small @ x.ravel()[pos])).reshape(shape)
        return x

    return anchored


def move(scan, grid, pins, vol):
    """Agree with both tangent directions while retaining the two boundary traces."""
    d = normal(ndi.gaussian_filter1d(grid, 2, axis=1))
    solve = pinned(grid.shape[:2], pins)
    u = np.zeros(grid.shape[:2], dtype="f")
    for _ in range(12):
        points = grid + u[..., None] * d
        n = sample(vol, scan.start, scan.zs, points, d)
        rhs = np.zeros_like(u)
        for k, (a, b) in enumerate([(np.s_[:-1, :], np.s_[1:, :]), (np.s_[:, :-1], np.s_[:, 1:])]):
            delta = points[b] - points[a]
            mid = 0.5 * (n[b] + n[a])
            gap = (mid[..., :2] * delta).sum(-1)
            if k == 0:
                gap += mid[..., 2] * np.diff(scan.zs)[:, None]
            change = u[b] - u[a] - np.clip(gap, -3.0, 3.0)
            rhs[a] -= change
            rhs[b] += change
            if k == 0:
                v = np.cumsum(change, axis=0)
                drift = (
                    np.vstack([np.zeros_like(v[:1]), v])
                    - np.linspace(0, 1, len(v) + 1, dtype="f")[:, None] * v[-1]
                )
        est = 0.5 * solve(rhs) + 0.5 * ndi.gaussian_filter1d(drift, 2, axis=1)
        u += np.clip(est - u, -12.0, 12.0) * 0.72
    return grid + u[..., None] * d


def phase(scan, p, pins, at=None):
    """Match the side of the contrast edge observed at the marked coordinates."""
    prof, n = scan.profiles(p)
    mask = np.zeros(p.shape[:2], "f")
    if at is None:
        mask[0, pins] = mask[-1, pins] = 1.0
    else:
        mask[at, pins] = 1.0
    dist = ndi.distance_transform_edt(mask == 0)
    w = ndi.gaussian_filter(mask, 1.8)
    ref = np.einsum("ijk,ij->k", prof, w) / w.sum()
    mid = len(ref) // 2
    sign = -1 if ref[mid - 5] < ref[mid + 5] else 1
    v = ndi.gaussian_filter1d(prof, 0.9, axis=2)
    offsets = np.arange(-6, 7)
    a = mid + offsets
    contrast = v[..., a] - v[..., a + 5 * sign]
    local = ndi.gaussian_filter(contrast, (8, 8, 0))
    prior = offsets.astype("f")
    scores = local / 6.0 - 0.5 * (prior / 3.0) ** 2
    prob = np.exp(scores - scores.max(-1, keepdims=True))
    shift = (prob @ prior) / prob.sum(2)
    shift *= 1.0 - np.exp(-0.5 * (dist / 4) ** 2)
    return (p + shift[..., None] * n).astype("f"), sign


def marks(xyz):
    p = np.asarray(xyz, dtype=float)
    if (
        p.ndim != 3
        or p.shape[0] != 2
        or p.shape[1] < 2
        or p.shape[2] != 3
        or not np.isfinite(p).all()
    ):
        raise ValueError("Supply two ordered matching rows of XYZ marks")
    levels = p[:, 0, 2]
    dz = levels[1] - levels[0]
    if (
        (p[:, :, 2] != levels[:, None]).any()
        or (levels != np.rint(levels)).any()
        or dz < 8
        or dz % 4
    ):
        raise ValueError(
            "Use two increasing constant integer Z planes at least 8 voxels apart, a multiple of 4"
        )
    if min(np.diff(arclen(v)).min() for v in p) < 1.0:
        raise ValueError("Adjacent marks must be distinct")
    return p[:, :, :2].copy(), np.arange(int(levels[0]), int(levels[1]) + 1, 4)


def initialize(source, xyz, rectangle=None, slab=24):
    xy, zs = marks(xyz)
    scan = Window(source, xy, zs, rectangle, slab=slab)
    q = xy - scan.lo
    parts = []
    gaps = []
    for z, side in zip(zs[[0, -1]], q, strict=True):
        pieces, dist = segments(scan.edge(z), side)
        parts.append(pieces)
        gaps.append(dist)
    g, pins = connect(parts, len(zs))
    return scan, g, pins, np.stack(gaps)


def fit(scan, g, pins, vol=None):
    if vol is None:
        vol = field(scan)
    p = move(scan, g, pins, vol)
    q, sign = phase(scan, p, pins)
    # Preserve the input anchors, including fractional coordinates.
    q[0, pins] = g[0, pins]
    q[-1, pins] = g[-1, pins]
    return q, sign


def global_grid(scan, xy):
    out = np.empty((*xy.shape[:2], 3), dtype="f")
    out[..., :2] = xy + scan.lo
    out[..., 2] = scan.zs[:, None]
    return out


def inspect(xyz):
    x = xyz[:, 1:] - xyz[:, :-1]
    y = xyz[1:] - xyz[:-1]
    a = np.cross(x[:-1], y[:, :-1])
    b = np.cross(x[1:], y[:, 1:])
    area = (np.linalg.norm(a, axis=-1) + np.linalg.norm(b, axis=-1)) * 0.5
    flip = np.sum(a * b, axis=-1) <= 0
    turn = (a[:, :-1] * a[:, 1:]).sum(-1)
    return dict(
        shape=list(xyz.shape[:2]),
        area_voxels2=float(area.astype("d").sum()),
        opposing_triangles=int(flip.sum()),
        opposing_neighbors=int((turn < 0).sum()),
        maximum_edge=float(max(np.linalg.norm(t, axis=-1).max() for t in (x, y))),
    )


def export(output, xyz, volume, info):
    output.mkdir(parents=True, exist_ok=False)
    bounds = [fn(xyz.reshape(-1, 3), axis=0).tolist() for fn in (np.min, np.max)]
    meta = dict(
        format="tifxyz", type="seg", scale=[0.25, 0.25], uuid=str(uuid.uuid4()), bbox=bounds
    )
    if volume:
        meta["volume"] = volume
        meta["coordinates"] = dict(volume_uuid=str(volume), scale_factor=1.0)
    for k, c in enumerate("xyz"):
        tifffile.imwrite(output / (c + ".tif"), xyz[..., k].astype("<f4"), metadata=None)
    (output / "meta.json").write_text(json.dumps(meta, indent=2, allow_nan=False) + "\n")
    (output / "trace.json").write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")


def trace(source, xyz, rectangle=None):
    scan, g, pins, gaps = initialize(source, xyz, rectangle)
    q, sign = fit(scan, g, pins)
    out = global_grid(scan, q)
    if not np.all((out >= 0) & (out <= np.asarray(source.shape[::-1]) - 1)):
        raise ValueError("Predicted points outside scan")
    info = inspect(out)
    info.update(
        guides=int(2 * len(pins)),
        mark_columns=pins.tolist(),
        edge_side=int(sign),
        endpoint_misses=gaps.round(3).tolist(),
        inspect_intervals=(np.flatnonzero(gaps.max(0) > 26) + 1).tolist(),
    )
    return out, info


def main():
    from .ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scan", type=Path, help="Local uint8 ZYX scan, Zarr with level 0 or NPY")
    p.add_argument(
        "marks",
        type=Path,
        help="CSV without header, one corresponding pair per line X0,Y0,Z0,X1,Y1,Z1",
    )
    p.add_argument("output", type=Path, help="New TIFXYZ directory")
    p.add_argument("--volume-id")
    p.add_argument(
        "--xy-box",
        type=int,
        nargs=4,
        metavar=("X0", "Y0", "X1", "Y1"),
        help="Optional half-open XY processing window",
    )
    args = p.parse_args()
    cv2.setNumThreads(1)
    if args.output.exists():
        p.error("Use a new folder")
    rows = np.loadtxt(args.marks, delimiter=",", ndmin=2)
    if rows.shape[1] != 6:
        p.error("Expected six numbers on each row")
    xyz = rows.reshape(-1, 2, 3).transpose(1, 0, 2)
    out, info = trace(source(args.scan), xyz, args.xy_box)
    export(args.output, out, args.volume_id, info)
    print(json.dumps(info, allow_nan=False))


if __name__ == "__main__":
    main()
