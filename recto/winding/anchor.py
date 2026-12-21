"""Find one local surface from an XYZ landmark in PHerc. 139, using only M7."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.ndimage import label

from recto.stack.input import Scan

from .chart_reader import xy_frame
from .data import read_xyz, sample, sha
from .polar import directions, quads
from .restore import inputs
from .seams import STEP, edges, index, join, part
from .solver import frame, incident
from .sweep import CENTER, WIDTH, compile_sweep, tile
from .unroll import export, screen


def blocks(landmark):
    z = int(landmark[2] // STEP) * STEP
    return [z - STEP, z, z + STEP]


def find(root, book, point):
    center = np.asarray(CENTER)
    theta = np.arctan2(*(point[:2] - center)[::-1]) * WIDTH / (2 * np.pi)
    j = int(np.rint(theta))
    d = directions(WIDTH)
    hits = []
    for (z, k), m in book.items():
        first = z + m["row"] * 2
        a = int(np.rint((point[2] - first) * 0.5))
        h, w = m["shape"]
        if a < -4 or a >= h + 4:
            continue
        start = m["start"]
        col = (j - start + 6) % WIDTH - 6
        if col >= w + 6:
            continue
        x = part(root, z, k, m)
        for t in range(col, w + 6, WIDTH):
            r0, c0 = max(a - 4, 0), max(t - 6, 0)
            r, c = np.where(x[r0 : a + 5, c0 : t + 7] > 0)
            if not len(r):
                continue
            r += r0
            c += c0
            xyz = np.column_stack(
                [center + d[(start + c) % WIDTH] * x[r, c, None] * 0.5, first + r * 2]
            )
            dist = np.linalg.norm(xyz - point, axis=-1)
            for i in np.flatnonzero(dist <= 4):
                hits.append((float(dist[i]), z, k, int(first + r[i] * 2), int(start + c[i])))
    return sorted(hits)


def local(root, book, path, point, column):
    z0 = blocks(point)[0]
    width = int(np.ceil(202 * WIDTH / (2 * np.pi * np.linalg.norm(point[:2] - CENTER)))) + 8
    start = column - width
    x = np.full((3 * STEP // 2, 2 * width + 1), -1, dtype="<i2")
    for z, k, offset in path:
        m = book[z, k]
        a = m["start"] + offset - start
        b = a + m["shape"][1]
        l, r = max(a, 0), min(b, x.shape[1])
        if r <= l:
            continue
        g = part(root, z, k, m)[:, l - a : r - a]
        y = (z - z0) // 2 + m["row"]
        view = x[y : y + len(g), l:r]
        if ((g > 0) & (view > 0)).any():
            raise ValueError("Repeated point")
        np.maximum(view, g, out=view)
    keep = screen(x, {})
    return x, keep, z0, start


def anchored(keep, i, j):
    valid = keep.copy()
    while valid[i, j]:
        tags, n = label(quads(valid))
        ids = tags[max(0, i - 1) : i + 1, max(0, j - 1) : j + 1]
        ids = ids[ids > 0]
        if not len(ids):
            return None
        size = np.bincount(tags.ravel())
        chosen = tags == ids[np.argmax(size[ids])]
        clean = incident(chosen)
        extra = quads(clean) & ~chosen
        if not extra.any():
            return clean
        for r, c in zip(*np.where(extra)):
            valid[r + (r == i and c == j), c] = False
    return None


def pick(root, point, records=None):
    zz = blocks(point)
    book = index(root, zz)
    hits = find(root, book, point)
    if not hits:
        return None, None
    lines = edges(root, zz) if records is None else [x for x in records if x["z"] in zz[:-1]]
    paths, _, _ = join(root, book, lines)
    lookup = {(z, i): (p, d) for p in paths for z, i, d in p}
    for dist, z, k, h, c in hits:
        path, offset = lookup[z, k]
        col = c + offset
        x, keep, z0, start = local(root, book, path, point, col)
        clean = anchored(keep, (h - z0) // 2, col - start)
        if clean is None:
            continue
        x[~clean] = -1
        chart = (x, z0, start, np.asarray(CENTER))
        info = dict(
            nearest=dist,
            column=col - start,
            components=len(path),
            valid=int(clean.sum()),
            slab=z,
            index=k,
        )
        return chart, info
    return None, None


from scipy.ndimage import gaussian_filter


def flatfield(p, n, ok, sigma=8):
    # Local least-squares tangent plane at each pixel. Correct the normal component only.
    v = ok.astype(float)

    def conv(x, order=(0, 0)):
        return gaussian_filter(x, sigma, order=order, mode="constant")

    w = np.maximum(1e-8, conv(v))
    a = conv(v, (1, 0)) * sigma / w
    b = conv(v, (0, 1)) * sigma / w
    aa = conv(v, (2, 0)) * sigma**2 / w + 1.0 - a * a + 0.015
    bb = conv(v, (0, 2)) * sigma**2 / w + 1.0 - b * b + 0.015
    ab = conv(v, (1, 1)) * sigma**2 / w - a * b
    det = np.maximum(aa * bb - ab * ab, 1e-6)
    u = (a * bb - b * ab) / det
    t = (b * aa - a * ab) / det

    def intercept(x):
        z = x * v
        h = conv(z) / w
        return (
            h
            - u * (conv(z, (1, 0)) * sigma / w - a * h)
            - t * (conv(z, (0, 1)) * sigma / w - b * h)
        )

    center = np.stack([intercept(x) for x in np.moveaxis(p, -1, 0)], axis=-1)
    delta = np.clip(((center - p) * n).sum(-1), -4, 4) * ok
    out = p + n * delta[..., None]
    d = frame(out, ok, 5)
    d = np.where((d * n).sum(-1, keepdims=True) < 0, -d, d)
    return out, np.where(np.linalg.norm(d, axis=-1, keepdims=True) < 0.99, n, d)


def layers(v, p, n, ok):
    """Render the raw uint8 Reader V4 input in the original depth order."""
    depth = -(np.arange(-8, 9, dtype=float) + 0.5)
    result = np.zeros((17, 384, 384), np.uint8)
    if ok.any():
        u = sample(v, "raw", p[ok, None] + n[ok, None] * depth[None, :, None])
        result[:, ok] = np.rint(u).astype("u1").T
    return result


def ensure(v, root, point):
    heights = blocks(point)
    if heights[0] < 0 or heights[-1] + STEP > v.shape[0]:
        raise ValueError("The seed must have a complete block on each side")
    if not np.isfinite(point).all() or np.linalg.norm(point[:2] - CENTER) < 1:
        raise ValueError("Check seed XYZ")
    root.mkdir(exist_ok=True, parents=True)
    for z in heights:
        if not (root / f"slab{z:05d}.json").exists():
            info = tile(v, root, z)
            print(json.dumps(info), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="New output directory")
    parser.add_argument("--xyz", nargs=3, type=float, metavar=("X", "Y", "Z"), required=True)
    parser.add_argument(
        "--survey", type=Path, required=True, help="Reusable directory for the uncropped M7 sweep"
    )
    parser.add_argument(
        "--layers", action="store_true", help="Also sample raw CT on a smooth local grid"
    )
    parser.add_argument("--build", action="store_true")
    inputs(parser)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Use a new output directory")
    if args.build:
        compile_sweep()
    point = np.array(args.xyz)
    v = Scan(139, args.fetch or args.offline, online=args.fetch is not None, m7=args.m7)
    ensure(v, args.survey, point)
    chart, meta = pick(args.survey, point)
    if chart is None:
        parser.error("No complete connected surface within four voxels")
    p, n, ok = xy_frame(chart, point, meta["column"])
    if not ok.any():
        parser.error("No supported sample positions for this seed")
    if args.layers:
        u, d = flatfield(p, n, ok)
        stack = layers(v, u, d, ok)
    args.out.mkdir(parents=True)
    dest = args.out / "review.tifxyz"
    digest = export(dest, *chart)
    if sha(read_xyz(dest)) != digest:
        raise ValueError("Check output grid")
    meta.update(
        point=point.tolist(),
        sha256=digest,
        valid_pixels=int(ok.sum()),
        z0=chart[1],
        start=chart[2],
        shape=list(chart[0].shape),
    )
    if args.layers:
        np.save(args.out / "layers.npy", stack, allow_pickle=False)
        np.save(args.out / "valid.npy", ok, allow_pickle=False)
        np.savez_compressed(
            args.out / "sampling.npz",
            positions=np.where(ok[..., None], u, -1),
            normals=np.where(ok[..., None], d, 0),
        )
    report = json.dumps(meta, indent=2, allow_nan=False)
    (args.out / "result.json").write_text(report + "\n", encoding="utf-8")
    print(report)


if __name__ == "__main__":
    main()
