"""Render a Folio strip in its own coordinates and apply the frozen Argus v3 reader."""

import argparse
from pathlib import Path
import cv2
import numpy as np
from scipy import ndimage as ndi
import tifffile

from .folio_field import unit


def raster(g):
    """Four sample intervals per grid edge. XYZ outward normal follows dCol x dRow."""
    if (
        g.ndim != 3
        or g.shape[2] != 3
        or min(g.shape[:2]) < 2
        or not np.isfinite(g).all()
        or g.min() < 0
    ):
        raise ValueError("Choose a solid Folio grid")
    z = g[:, 0, 2]
    if np.any(g[:, :, 2] != z[:, None]) or not np.all(np.diff(z) == 4) or z[0] != int(z[0]):
        raise ValueError("Expected constant Z across each row and four voxels between rows")
    h, w = (np.asarray(g.shape[:2]) - 1) * 4 + 1
    u, v = np.meshgrid(np.arange(w, dtype="f") / 4, np.arange(h, dtype="f") / 4)
    if max(h, w) < 32767:
        q = cv2.remap(g.astype("f"), u, v, cv2.INTER_LINEAR)
    else:
        q = np.stack(
            [ndi.map_coordinates(p, [v, u], order=1) for p in g.transpose(2, 0, 1)], -1
        ).astype("f")
    n = unit(np.cross(np.gradient(q, axis=1), np.gradient(q, axis=0)))
    n = unit(cv2.GaussianBlur(n, (0, 0), 3.0))
    return q, n


def layers(scan, grid, reverse=False):
    """ZYX uint8 raw scan to H x W x 17 input. No reference or label lookup."""
    xyz, n = raster(grid)
    h, w, _ = xyz.shape
    if reverse:
        n = -n
    off = np.arange(7.5, -9, -1, dtype="f")
    out = np.empty((h, w, 17), "u1")
    for i in range(0, h, 24):
        j = min(h, i + 24)
        points = xyz[i:j]
        start = np.floor(points.min((0, 1))).astype("i") - 9
        stop = np.ceil(points.max((0, 1))).astype("i") + 10
        if np.any(start < 0) or np.any(stop > np.asarray(scan.shape[::-1])):
            raise ValueError("Leave a margin of at least nine voxels in the source scan")
        loc = points - start.astype("f")
        crop = np.asarray(scan[tuple(map(slice, start[::-1], stop[::-1]))])
        if crop.dtype != np.uint8:
            raise ValueError("Expected a uint8 scan")
        q = loc[:, :, None] + off[None, None, :, None] * n[i:j, :, None, :]
        out[i:j] = ndi.map_coordinates(
            crop, q[:, :, :, ::-1].transpose(3, 0, 1, 2), order=1, mode="constant", cval=0
        )
    return out


def predict(x, net):
    h, w, _ = x.shape
    patch, stride = 256, 160
    if min(h, w) < patch:
        raise ValueError("Reader needs at least 256 pixels along each dimension")
    out = np.zeros((h, w), "f")
    norm = np.zeros_like(out)
    taper = np.hanning(patch).astype("f")
    weight = np.maximum(taper[:, None] * taper[None, :], 1.0e-4)
    for i in list(range(0, h - patch, stride)) + [h - patch]:
        for j in list(range(0, w - patch, stride)) + [w - patch]:
            key = np.s_[i : i + patch, j : j + patch]
            out[key] += net(x[key]) * weight
            norm[key] += weight
    if not np.all(norm > 0) or not np.isfinite(out).all():
        raise ValueError("No complete score image")
    return out / norm


def main():
    from .ink_argus import reader
    from .ink_region import source

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("scan", type=Path)
    p.add_argument("grid", type=Path)
    p.add_argument("output", type=Path, help="New TIFF with float32 scores")
    p.add_argument("--weights", type=Path, required=True)
    p.add_argument("--fetch-weights", action="store_true")
    p.add_argument("--reverse", action="store_true", help="Sample the opposite normal sign")
    p.add_argument("--threads", type=int, default=1)
    args = p.parse_args()
    if args.output.exists() or args.threads < 1:
        p.error("Use a new TIFF path and a positive thread count")
    cv2.setNumThreads(1)
    mesh = np.stack([tifffile.imread(args.grid / (c + ".tif")) for c in "xyz"], -1)
    data = layers(source(args.scan), mesh, args.reverse)
    net = reader(args.weights, fetch=args.fetch_weights, threads=args.threads)
    scores = predict(data, net)
    with args.output.open("xb") as f:
        tifffile.imwrite(f, scores, metadata=None)
    print("Saved", scores.shape, "to", args.output)


if __name__ == "__main__":
    main()
