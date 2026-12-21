"""Move an existing TIFXYZ mesh onto CT ridges. No M7 or flanking grids needed."""

import argparse
import json
from pathlib import Path

import numpy as np
import tifffile
from scipy.ndimage import gaussian_filter, gaussian_filter1d, map_coordinates

from recto.stack.input import SCANS, Scan
from recto.stack.ridge import AXIS, divide, gather, grid, locate, prune
from recto.winding.data import read_xyz, save, sha
from recto.winding.solver import check, faces, frame, inside


def mesh(path):
    meta = json.loads((path / "meta.json").read_text(encoding="utf-8"))
    scale = np.array(meta.get("scale", []), float)
    if (
        meta.get("format") != "tifxyz"
        or scale.shape != (2,)
        or not np.isfinite(scale).all()
        or np.any(scale <= 0)
    ):
        raise ValueError("Check TIFXYZ format and two positive scale entries")
    q = read_xyz(path).astype(np.float32)
    if q.ndim != 3 or q.shape[2] != 3 or min(q.shape[:2]) < 2:
        raise ValueError("Expected a 2D grid of 3D coordinates")
    q[~inside(q)] = -1
    mask = path / "mask.tif"
    if mask.exists():
        a = tifffile.imread(mask)
        if a.shape != q.shape[:2]:
            raise ValueError("Check mask shape")
        q[a == 0] = -1
    return q, scale, meta.get("volume")


class Crop:
    def __init__(self, ct, origin):
        if ct.ndim != 3 or ct.dtype != np.uint8 or min(ct.shape) < 26:
            raise ValueError("Use an 8-bit CT crop in Z,Y,X order, at least 26 in each direction")
        self.ct = ct
        self.origin = np.array(origin, float)
        if self.origin.shape != (3,) or not np.isfinite(self.origin).all():
            raise ValueError("Use the X Y Z of the first crop voxel")
        self.shape = ct.shape

    def profiles(self, p, d):
        out = np.empty((len(p), len(AXIS)), np.float16)
        for i in range(0, len(p), 45000):
            j = min(i + 45000, len(p))
            a = (
                p[i:j, None].astype(float)
                - self.origin
                + d[i:j, None].astype(float) * AXIS[None, :, None]
            )
            out[i:j] = map_coordinates(
                self.ct, a[..., ::-1].transpose(2, 0, 1), order=1, output=np.float32, mode="nearest"
            )
        return out


def offsets(ok, x, v, d, s):
    origin = v.origin if isinstance(v, Crop) else np.zeros(3)
    margin = 12 if isinstance(v, Crop) else 16
    valid = (
        (np.linalg.norm(d, axis=1) > 0.99)
        & (x > origin + margin).all(1)
        & (x < origin + np.array(v.shape[::-1]) - margin - 1).all(1)
    )
    if not valid.any():
        raise ValueError("No complete CT profiles inside this scan")
    profiles = np.zeros((len(x), len(AXIS)), np.float32)
    profiles[valid] = (
        v.profiles(x[valid], d[valid]) if isinstance(v, Crop) else gather(v, x[valid], d[valid])
    )
    sm = gaussian_filter1d(profiles, 0.95, axis=1, mode="nearest")

    def blur(a):
        return gaussian_filter(a, s, mode="constant", truncate=3)

    good = grid(ok, valid)
    denom = np.maximum(0.001, blur(good.astype(np.float32))[ok])
    for j in range(len(AXIS)):
        sm[:, j] = blur(grid(ok, sm[:, j]))[ok] / denom
    offset = np.concatenate([locate(sm[i : i + 25000]) for i in range(0, len(sm), 25000)])
    offset[~valid] = 0.0
    return offset, valid


def adjust(v, q, step=1, flip=False):
    """Use column tangent cross row tangent as the outward normal unless flipped."""
    if step not in (1, 2) or not faces(q).any():
        raise ValueError("Expected a mesh with complete cells and step 1 or 2")
    d = frame(q, inside(q), 0.68)
    if flip:
        d = -d
    if step == 1:
        ok = inside(q)
        p = q[ok].astype(float)
        a = d[ok]
    else:
        ok, p, a = divide(q, d, step=2)
    z, measured = offsets(ok, p, v, a, 0.68 * step)
    base = grid(ok, p.astype("f4"), -1)
    raw = grid(ok, (p + z[:, None] * a).astype("f4"), -1)
    out = prune(raw, base)
    bad, counts = check(out, base)
    if bad.any():
        raise ValueError("Check output cell orientation")
    return out, dict(
        step=step,
        flip=flip,
        sampled=int(measured.sum()),
        unchanged_before_pruning=int((~measured).sum()),
        shift_5_50_95=np.percentile(z[measured], [5, 50, 95]).round(5).tolist(),
        vertices=int(inside(out).sum()),
        quads=counts[0],
        input_sha256=sha(q),
        output_sha256=sha(out),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("out", type=Path, help="New output folder")
    scan = parser.add_mutually_exclusive_group(required=True)
    scan.add_argument("--scroll", type=int, choices=SCANS)
    scan.add_argument("--npy", type=Path, help="Local uint8 CT in Z Y X order")
    parser.add_argument(
        "--origin", type=int, nargs=3, metavar=("X", "Y", "Z"), help="Native XYZ of local CT origin"
    )
    parser.add_argument("--volume-id", help="Native volume ID if absent on a local mesh")
    parser.add_argument("--fetch", type=Path, help="Cache for public CT")
    parser.add_argument(
        "--double", action="store_true", help="Split each complete input edge into two"
    )
    parser.add_argument("--flip", action="store_true", help="Use row tangent cross column tangent")
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Use a new output directory")
    q, scale, volume = mesh(args.source)
    if args.volume_id:
        if volume and str(volume) != args.volume_id:
            parser.error("Check volume ID")
        volume = args.volume_id
    if args.npy is not None:
        if args.fetch is not None or args.origin is None:
            parser.error("Supply --origin X Y Z with --npy and omit --fetch")
        v = Crop(np.load(args.npy, mmap_mode="r", allow_pickle=False), args.origin)
        if not volume:
            parser.error("Use --volume-id for local CT when meta.json omits it")
    else:
        if args.fetch is None or args.origin is not None:
            parser.error("Supply --fetch CACHE with --scroll and omit --origin")
        v = Scan(args.scroll, args.fetch, online=True)
        if volume and str(volume) != str(v.plan["volume"]):
            parser.error("Mesh and scan volume mismatch")
        volume = v.plan["volume"]
    step = 2 if args.double else 1
    out, result = adjust(v, q, step=step, flip=args.flip)
    if not faces(out).any():
        parser.error("No complete output cells")
    args.out.mkdir(parents=True)
    save(args.out / "refit.tifxyz", out, (step * scale).tolist(), volume)
    receipt = json.dumps(result, indent=2, allow_nan=False)
    (args.out / "result.json").write_text(receipt + "\n", encoding="utf-8")
    print(receipt)


if __name__ == "__main__":
    main()
