"""Preserve a TIFXYZ mask while correcting toward CT contrast on the measured face."""

import argparse
import ctypes as C
import json
import subprocess
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter

from recto.stack.input import SCANS, Scan
from recto.stack.refit import mesh
from recto.winding.data import read_xyz, save, sha

from .solver import faces, frame, inside

LIB = Path(__file__).with_name("drift_kernel.so")


def build():
    subprocess.run(
        [
            "c++",
            "-O3",
            "-ffp-contract=off",
            "-fPIC",
            "-shared",
            "-std=c++17",
            str(LIB.with_name("drift.cpp")),
            "-o",
            str(LIB),
        ],
        check=True,
    )


class Point(C.Structure):
    _fields_ = [(s, C.c_float) for s in "xyz"]


@lru_cache(maxsize=1)
def kernel():
    p, n = C.c_void_p, C.c_int
    lib = C.CDLL(str(LIB.resolve()))
    lib.profile_shifts.argtypes = [n, p, p, Point, n, n, n, p, p, p]
    lib.profile_shifts.restype = n
    lib.restrict_move.argtypes = [n, n, p, p, p, p]
    lib.restrict_move.restype = n
    return lib


def estimate(q, raw, origin, axis, sigma=1.1, flip=False):
    if (
        raw.ndim != 3
        or max(raw.shape) > 16777215
        or raw.dtype != np.uint8
        or not raw.flags.c_contiguous
    ):
        raise ValueError("Check input CT array")
    if q.ndim != 3 or q.shape[-1] != 3 or q.size // 3 > 1000000000 or min(q.shape[:2]) < 2:
        raise ValueError("Expected a grid of XYZ locations")
    origin = np.asarray(origin, dtype=float)
    if origin.shape != (3,) or not np.isfinite(origin).all():
        raise ValueError("Check origin XYZ")
    if not np.isfinite(sigma) or sigma < 0:
        raise ValueError("Check smoothing scale")
    q = np.ascontiguousarray(q, "f4")
    ok = inside(q)
    if not ok.any() or not np.isfinite(q).all():
        raise ValueError("Check mesh coordinates")
    d = np.ascontiguousarray(frame(q, ok, sigma), "f4")
    if flip:
        if axis is not None:
            raise ValueError("Choose either an axis or flip")
        d = -d
    if axis is not None:
        xy = axis(q[..., 2][ok]) if callable(axis) else np.asarray(axis)
        if np.shape(xy) not in ((2,), (int(ok.sum()), 2)) or not np.isfinite(xy).all():
            raise ValueError("Check axis coordinates")
        if np.median((d[ok, :2] * (q[ok, :2] - xy)).sum(1)) < 0:
            d = -d
    a = np.empty(q.shape[:2], "f4")
    b = np.empty(q.shape[:2], "u1")
    count = kernel().profile_shifts(
        a.size,
        q.ctypes.data,
        d.ctypes.data,
        Point(*map(float, origin)),
        *raw.shape[::-1],
        raw.ctypes.data,
        a.ctypes.data,
        b.ctypes.data,
    )
    if count < 0 or int(b.sum()) != count:
        raise ValueError("Check sampling positions")
    return a, b, d


def restrict(q, delta):
    q = np.ascontiguousarray(q, "f4")
    delta = np.ascontiguousarray(delta, "f4")
    if q.shape != delta.shape or q.ndim != 3 or q.shape[2] != 3 or not np.isfinite(delta).all():
        raise ValueError("Check displacement")
    if not np.isfinite(q).all() or q.size // 3 > 1000000000:
        raise ValueError("Check input locations")
    delta = np.where(inside(q)[..., None], delta, np.float32(0))
    scaled = np.empty(q.shape[:2], "f4")
    out = np.empty_like(q)
    iters = kernel().restrict_move(
        *q.shape[:2], q.ctypes.data, delta.ctypes.data, out.ctypes.data, scaled.ctypes.data
    )
    if iters < 0 or not np.array_equal(inside(q), inside(out)):
        raise ValueError("Check input grid and mask")
    return out, scaled, iters


def adjust(q, raw, origin, axis, sigma=1.1, scale=1.0, blur=0.95, flip=False):
    ok = inside(q)
    shift, mask, d = estimate(q, raw, origin, axis, sigma, flip)
    sm = gaussian_filter(shift, blur, mode="constant") / np.maximum(
        1e-6, gaussian_filter(mask.astype("f4"), blur, mode="constant")
    )
    dz = np.clip(scale * sm, -4.0, 4.0) * mask
    proposal = np.where(mask[..., None] > 0, dz[..., None] * d, np.float32(0))
    out, factor, passes = restrict(q, proposal)
    changed = (factor < 1) & ok
    return out, dict(
        valid=int(ok.sum()),
        measured=int(mask.sum()),
        damped=int(changed.sum()),
        restored=int((factor[ok] == 0).sum()),
        passes=passes,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Existing TIFXYZ folder")
    parser.add_argument("out", type=Path, help="New output directory")
    ct = parser.add_mutually_exclusive_group(required=True)
    ct.add_argument("--scroll", type=int, choices=SCANS)
    ct.add_argument("--npy", type=Path, help="Local uint8 CT, Z Y X order")
    parser.add_argument("--origin", type=int, nargs=3, metavar=("X", "Y", "Z"))
    parser.add_argument("--volume-id", help="Acquisition identifier if absent on a local mesh")
    parser.add_argument("--fetch", type=Path, help="Cache directory for CT blocks")
    parser.add_argument(
        "--max-gb", type=float, default=3.0, help="Limit on the decoded bounding box with --fetch"
    )
    parser.add_argument("--build", action="store_true", help="Build the C++17 profile sampler")
    orientation = parser.add_mutually_exclusive_group()
    orientation.add_argument(
        "--axis",
        type=float,
        nargs=2,
        metavar=("X", "Y"),
        help="Use median outward orientation about this axis",
    )
    orientation.add_argument(
        "--flip", action="store_true", help="Reverse the grid's column tangent cross row tangent"
    )
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Use a new output directory")
    q, scale, volume_id = mesh(args.source)
    if not faces(q).any():
        parser.error("No complete input cells")
    if args.volume_id:
        if volume_id and str(volume_id) != args.volume_id:
            parser.error("Check volume ID")
        volume_id = args.volume_id
    if args.build:
        build()
    if args.npy is not None:
        if args.fetch is not None or args.origin is None:
            parser.error("Supply --origin X Y Z with --npy and omit --fetch")
        if not volume_id:
            parser.error("Specify --volume-id when a local mesh lacks the acquisition ID")
        raw = np.load(args.npy, mmap_mode="r", allow_pickle=False)
        origin = args.origin
    else:
        from recto.stack.refit_test import volume

        if args.fetch is None or args.origin is not None:
            parser.error("Supply --fetch CACHE with --scroll and omit --origin")
        scan = Scan(args.scroll, args.fetch, online=True)
        if volume_id and str(volume_id) != str(scan.plan["volume"]):
            parser.error("Mesh and scan volume mismatch")
        volume_id = scan.plan["volume"]
        live = q[inside(q)]
        origin = np.maximum(np.floor(live.min(0)).astype(int) - 16, 0)
        end = np.minimum(np.ceil(live.max(0)).astype(int) + 17, scan.shape[::-1])
        if (end <= origin).any():
            parser.error("No CT volume overlaps the grid")
        if not np.isfinite(args.max_gb) or np.prod(end - origin) > args.max_gb * 1e9:
            parser.error("Use a smaller mesh, a memory-mapped CT file, or increase --max-gb")
        raw = volume(scan, origin[::-1], end[::-1])
    out, stats = adjust(q, raw, origin, args.axis, flip=args.flip)
    if not stats["measured"]:
        parser.error("No complete CT profiles. Check crop, orientation and coordinate frame.")
    args.out.mkdir(parents=True)
    dest = args.out / "drift.tifxyz"
    digest = save(dest, out, scale.tolist(), volume_id)
    if sha(read_xyz(dest)) != digest:
        raise ValueError("Output grid failed read-back")
    stats.update(input_sha256=sha(q), output_sha256=digest, axis=args.axis, flip=args.flip)
    report = json.dumps(stats, indent=2, allow_nan=False)
    (args.out / "result.json").write_text(report + "\n", encoding="utf-8")
    print(report)


if __name__ == "__main__":
    main()
