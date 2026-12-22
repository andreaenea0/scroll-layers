"""Read a box in a local scan, blending Ink Cube scores into a sparse VC3D overlay.

All coordinates are absolute ZYX indices at level zero. Predictions use a
256-voxel context even for small boxes. No CT, point or mesh is modified.
"""

import argparse
import hashlib
from itertools import product
import json
from pathlib import Path
import sys
import tempfile
import time

import numpy as np
import zarr

from .ink_cube import InkCube
from .ink_tiles import tilt

STRIDE = 192
BLOCK = 64


def source(path):
    if path.suffix == ".npy":
        a = np.load(path, mmap_mode="r", allow_pickle=False)
    else:
        a = zarr.open(str(path), mode="r")
        if isinstance(a, zarr.Group):
            a = a["0"]
    if len(a.shape) != 3 or a.dtype != np.uint8 or min(a.shape) < 256:
        raise ValueError("Expected uint8 ZYX scan with each side at least 256")
    return a


def axis(path):
    if path is None:
        return
    line = np.array(json.loads(Path(path).read_bytes())["points_zyx"], float)
    if (
        line.ndim != 2
        or line.shape[1] != 3
        or not len(line)
        or not np.isfinite(line).all()
        or np.any(np.diff(line[:, 0]) <= 0)
    ):
        raise ValueError("Supply finite points_zyx in order of increasing z")
    return line


def starts(n, a, b):
    """Use the benchmark grid, placing one extra full crop flush at the high edge."""
    if not (n >= 256 and 0 <= a < b <= n):
        raise ValueError("Check input box bounds")
    first = max(0, ((a - 256) // STRIDE + 1) * STRIDE)
    last = n - 256
    result = list(range(first, min(b, last + 1), STRIDE))
    if last % STRIDE and last < b:
        result.append(last)
    return result


def windows(shape, lo, hi):
    if len(shape) != 3 or len(lo) != 3 or len(hi) != 3:
        raise ValueError("Expected Z,Y,X")
    return tuple(starts(int(n), int(a), int(b)) for n, a, b in zip(shape, lo, hi))


def slices(a, b):
    return tuple(slice(int(x), int(y)) for x, y in zip(a, b))


def predict(raw, line, start, lo, hi, read):
    """Compute only requested output voxels. Every leaf retains its full context."""
    if not np.any(raw):
        return np.zeros(tuple(hi - lo), dtype="f4"), 0
    radial = None if line is None else tilt(start, line)
    field = InkCube(raw, radial, read)
    answer = np.empty(tuple(hi - lo), dtype="f4")
    for z in range(0, len(answer), 8):
        piece = answer[z : z + 8]
        q = np.indices(piece.shape, dtype="i4").reshape(3, -1).T
        q += lo - start + [z, 0, 0]
        piece[:] = field.voxels(q).reshape(piece.shape)
    return answer, field.calls


def name_for(raw, line, start, lo, hi):
    """The CLI pins the reader and weights. Change this tag if inference changes."""
    h = hashlib.sha256(b"ink-cube-argus-v3-region-1")
    h.update(np.asarray([start, lo, hi], dtype="<i8").tobytes())
    if line is not None:
        h.update(np.asarray(line, dtype="<f8").tobytes())
    h.update(np.ascontiguousarray(raw))
    return h.hexdigest() + ".npy"


def store_crop(path, value):
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as handle:
        np.save(handle, value, allow_pickle=False)
    Path(handle.name).replace(path)


def stage(scan, lo, hi, line, read, cache, notify=None):
    """Checkpoint each overlap once so a larger box can resume after interruption."""
    grid = windows(scan.shape, lo, hi)
    total = int(np.prod(list(map(len, grid))))
    paths = {}
    calls = reused = 0
    cache.mkdir(parents=True, exist_ok=True)
    for count, p in enumerate(product(*grid), 1):
        start = np.array(p)
        a = np.maximum(start, lo)
        b = np.minimum(start + 256, hi)
        raw = np.asarray(scan[slices(start, start + 256)])
        path = cache / name_for(raw, line, start, a, b)
        if path.exists():
            scores = np.load(path, allow_pickle=False, mmap_mode="r")
            reused += 1
        else:
            scores, cost = predict(raw, line, start, a, b, read)
            calls += cost
            store_crop(path, scores)
        if (
            scores.shape != tuple(b - a)
            or scores.dtype != np.float32
            or not np.isfinite(scores).all()
            or scores.min() < 0
            or scores.max() > 1
        ):
            raise ValueError(f"Bad tile scores at {p}. Check cache.")
        del raw, scores
        paths[p] = path
        if notify:
            notify(count, total, calls, reused)
    return paths, dict(crops=total, reader_calls=calls, reused=reused)


def weights(p, a, b):
    w = 1.0
    for i, (k, x, y) in enumerate(zip(p, a, b)):
        col = np.arange(x - k, y - k)
        v = (128.5 - np.abs(col - 127.5)) / 128
        w = w * v.reshape([len(col) if t == i else 1 for t in range(3)])
    return np.clip(w, 0.001, 1.0)


def assemble(shape, lo, hi, paths, out):
    """Blend in float64 before display quantization. One write per touched chunk."""
    axes = [range(a // BLOCK * BLOCK, b, BLOCK) for a, b in zip(lo, hi)]
    for corner in product(*axes):
        a, b = np.maximum(corner, lo), np.minimum(np.array(corner) + BLOCK, hi)
        num = np.zeros(tuple(b - a), dtype=np.float64)
        den = np.zeros_like(num)
        for p in product(*windows(shape, a, b)):
            origin = np.asarray(p)
            base = np.maximum(origin, lo)
            x, y = np.maximum(origin, a), np.minimum(origin + 256, b)
            w = weights(p, x, y)
            part = slices(x - a, y - a)
            field = np.load(paths[p], mmap_mode="r", allow_pickle=False)
            num[part] += field[slices(x - base, y - base)] * w
            den[part] += w
        if (den <= 0).any():
            raise ValueError("Missing predicted region")
        out[slices(a, b)] = (1 + np.rint(254 * num / den)).astype("u1")


def render(scan, lo, hi, line, read, output, cache=None, notify=None):
    lo, hi = np.asarray(lo), np.asarray(hi)
    if lo.dtype.kind not in "iu" or hi.dtype.kind not in "iu":
        raise ValueError("Use integer indices")
    windows(scan.shape, lo, hi)
    if output.suffix != ".zarr" or output.exists():
        raise ValueError("Choose a new overlay ending in .zarr")
    output.parent.mkdir(exist_ok=True, parents=True)
    tick = time.perf_counter()
    with tempfile.TemporaryDirectory(dir=output.parent) as temp:
        dest = Path(temp) / "overlay.zarr"
        paths, cost = stage(scan, lo, hi, line, read, cache or Path(temp), notify)
        root = zarr.open_group(str(dest), mode="w-", zarr_format=2)
        out = root.create_array(
            "0",
            shape=tuple(int(n) for n in scan.shape),
            chunks=(BLOCK,) * 3,
            dtype="u1",
            fill_value=0,
            compressor=None,
            chunk_key_encoding={"name": "v2", "separator": "/"},
        )
        assemble(scan.shape, lo, hi, paths, out)
        info = dict(
            axes="zyx",
            origin_zyx=lo.tolist(),
            extent_zyx=(hi - lo).tolist(),
            scan_zyx=list(map(int, scan.shape)),
            mode="axis-free" if line is None else "radial",
            meaning="0 outside box, (byte-1)/254 inside",
            stride=STRIDE,
        )
        root.attrs["scroll_layers"] = info
        if output.exists():
            raise FileExistsError(output)
        dest.rename(output)
    return dict(**info, **cost, seconds=round(time.perf_counter() - tick, 3))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "scan", type=Path, help="Local uint8 ZYX .npy, Zarr array or group with array 0"
    )
    parser.add_argument("output", type=Path, help="A new .zarr overlay")
    parser.add_argument("--origin", required=True, nargs=3, type=int, metavar=("Z", "Y", "X"))
    parser.add_argument("--size", required=True, nargs=3, type=int, metavar=("D", "H", "W"))
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--axis-free", action="store_true", help="Use both orientations")
    modes.add_argument("--umbilicus", type=Path, help="JSON points_zyx for oriented inference")
    parser.add_argument("--weights", type=Path)
    parser.add_argument("--fetch-weights", action="store_true")
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument(
        "--cache", type=Path, help="Optional private scratch directory retained for resume"
    )
    parser.add_argument(
        "--plan",
        action="store_true",
        help="Count crops and temporary storage without loading a model",
    )
    parser.add_argument("--fp32", action="store_true", help="Use float32 on CPUs without fast bfloat16")
    args = parser.parse_args()
    scan = source(args.scan)
    lo = np.asarray(args.origin, dtype="i8")
    hi = lo + args.size
    grid = windows(scan.shape, lo, hi)
    line = axis(args.umbilicus)
    files = [args.output] + ([args.cache] if args.cache else [])
    for f in files:
        if f.resolve().is_relative_to(args.scan.resolve()):
            parser.error("Store results outside the source scan")
    if args.plan:
        voxels = np.prod(
            [
                sum(min(b, p + 256) - max(a, p) for p in positions)
                for a, b, positions in zip(lo, hi, grid)
            ]
        )
        print(
            json.dumps(
                dict(
                    crops=int(np.prod(list(map(len, grid)))),
                    output_voxels=int(np.prod(args.size)),
                    scratch_score_bytes=int(voxels) * 4,
                )
            )
        )
        return
    if args.threads < 1 or args.weights is None:
        parser.error("Use --weights and at least one thread")
    from .ink_argus import reader

    read = reader(args.weights, fetch=args.fetch_weights, threads=args.threads, fp32=args.fp32)

    def progress(i, n, calls, reused):
        print(f"{i}/{n} crops, {calls} reader calls, {reused} cached", flush=True, file=sys.stderr)

    cache = args.cache / "fp32" if args.fp32 and args.cache else args.cache
    print(json.dumps(render(scan, lo, hi, line, read, args.output, cache, progress)))


if __name__ == "__main__":
    main()
