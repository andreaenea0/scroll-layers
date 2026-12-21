"""Trace many sheets through the public PHerc. 1447 comparison crop on CPU."""

import argparse
import ctypes as C
import hashlib
import json
import subprocess
import time
from pathlib import Path

import numpy as np
from scipy.ndimage import find_objects, label

from recto.stack.input import Scan

from .data import save, sha
from .peers import surface
from .polar import quads
from .solver import faces, incident, inside

LOW = (2208, 2560, 12752)
HIGH = (3232, 3584, 14288)
ORIGIN = np.asarray(LOW, np.float32)
SHAPE = (1536, 1024, 1024)
M7 = "337e04e12f90b73306c43115a37321cf5c2ec4dc7939dfa7ed2578a74684720b"
CT = "bfa8cceb3a39dd7eeeb234bc3188aabfac287ee69c2c68819b6095c557545984"
LIB = Path(__file__).with_name("fan_kernel.so")
PITCH = 8.64e-4


def build():
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-ffp-contract=off",
            "-fPIC",
            "-shared",
            str(LIB.with_name("fan.cpp")),
            "-o",
            str(LIB),
        ],
        check=True,
    )


def extract(vol, origin, dir, stride, minimum=90):
    """Return component offsets and (row, column, radius) for each projected run."""
    fn = C.CDLL(str(LIB.resolve())).patches
    p, n, f = C.c_void_p, C.c_int, C.c_float
    fn.argtypes = [p, n, n, n, n, n, p, p, n, f, f, f, f, C.POINTER(p), C.POINTER(p), C.POINTER(n)]
    fn.restype = n
    if (
        vol.ndim != 3
        or vol.dtype != np.uint8
        or not vol.flags.c_contiguous
        or max(vol.shape) > 16000
    ):
        raise ValueError("Expected contiguous uint8 ZYX")
    if (
        stride < 1
        or origin.shape != ((len(vol) - 1) // stride + 1, 2)
        or dir.ndim != 2
        or dir.shape[1] != 2
    ):
        raise ValueError("Check origin and direction dimensions")
    origin = np.ascontiguousarray(origin, "f4")
    dir = np.ascontiguousarray(dir, "f4")
    x, y, a = p(), p(), n()
    count = fn(
        vol.ctypes.data,
        *vol.shape,
        stride,
        len(dir),
        origin.ctypes.data,
        dir.ctypes.data,
        minimum,
        10,
        2.2,
        3.5,
        127.5,
        C.byref(x),
        C.byref(y),
        C.byref(a),
    )
    if count < 0:
        raise ValueError(f"Projection error {count}")
    if not count:
        return np.zeros(1, "i4"), np.empty((0, 3), "f4"), a.value
    ptr = np.ctypeslib.as_array(C.cast(y, C.POINTER(n)), shape=(count + 1,)).copy()
    data = np.ctypeslib.as_array(C.cast(x, C.POINTER(f)), shape=(int(ptr[-1]), 3)).copy()
    return ptr, data, a.value


def projection():
    """Angles run from the bottom toward the top of the left side in native XY."""
    stride = 2
    z = np.arange(0, SHAPE[0], stride)
    origin = np.column_stack([np.full(len(z), 1120), np.interp(z, [0, 1535], [1180, 340])])
    angle = np.arange(-772, 773) / 515
    direction = -np.column_stack([np.cos(angle), np.sin(angle)])
    return stride, origin, direction


def segments(index):
    """Yield the separated components as native XYZ grids with negative fill."""
    origin, direction = index["origin"], index["direction"]
    stride = int(index["stride"])
    ptr, data = index["ptr"], index["data"]
    for k, (a, b) in enumerate(zip(ptr, ptr[1:])):
        q = data[a:b]
        i = q[:, 0].astype(int)
        j = q[:, 1].astype(int)
        h = i.min()
        l = j.min()
        r = i - h
        c = j - l
        shape = (int(r.max() + 1), int(c.max() + 1))
        if min(shape) < 2:
            continue
        depth = np.full(shape, np.nan, "f4")
        depth[r, c] = q[:, 2]
        if np.isfinite(depth).sum() != len(q):
            raise ValueError("Repeated ray within one component")
        # No induced edge changes depth by as much as the separation on one ray.
        keep = np.isfinite(depth)
        u = abs(depth[1:] - depth[:-1]) > 3.5
        v = abs(depth[:, 1:] - depth[:, :-1]) > 3.5
        keep[1:] &= ~u
        keep[:-1] &= ~u
        keep[:, 1:] &= ~v
        keep[:, :-1] &= ~v
        grid = np.full(shape + (3,), -1, np.float32)
        grid[r, c, :2] = origin[i] + q[:, 2, None] * direction[j] + ORIGIN[:2]
        grid[r, c, 2] = i * stride + LOW[2]
        t, s = np.where(quads(keep))
        if not len(t):
            continue
        p = grid[t, s]
        u = grid[t, s + 1] - p
        v = grid[t + 1, s] - p
        w = grid[t + 1, s + 1] - p
        m = np.cross(u, w)
        n = np.cross(w, v)
        norm = lambda x: np.linalg.norm(x, axis=1)
        cosine = (m * n).sum(1) / np.maximum(0.00001, norm(m) * norm(n))
        long = np.maximum.reduce([norm(e) for e in [u, v, w - u, w - v]])
        bad = (long > 6) | (cosine <= 0.1)
        veto = np.zeros((shape[0] - 1, shape[1] - 1), bool)
        veto[t[bad], s[bad]] = True
        keep &= ~incident(veto)
        valid = quads(keep)
        groups, count = label(valid)
        sizes = np.bincount(groups.ravel(), minlength=count + 1)
        for tag, slc in enumerate(find_objects(groups), 1):
            if slc is None or sizes[tag] < 48:
                continue
            si, sj = slc
            cells = groups[slc] == tag
            mask = incident(cells)
            if not np.array_equal(quads(mask), cells):
                # Keep only masks that recreate the exact component in a vertex grid.
                continue
            mesh = np.where(
                mask[..., None], grid[si.start : si.stop + 1, sj.start : sj.stop + 1], -1
            )
            yield k, tag, int(h + si.start), int(l + sj.start), mesh


def info(q):
    """Use both the two triangles and the corner parallelogram used in the comparison."""
    i, j = np.where(faces(q))
    a = q[i, j]
    b = q[i, j + 1] - a
    c = q[i + 1, j + 1] - a
    d = q[i + 1, j] - a
    vec = np.cross(b, c)
    vec2 = np.cross(c, d)
    n1 = np.linalg.norm(vec, axis=1)
    n2 = np.linalg.norm(vec2, axis=1)
    co = np.einsum("ij,ij->i", vec, vec2) / np.maximum(0.00001, n1 * n2)
    if (co <= 0.1).any():
        raise ValueError("Check quad orientation")
    ar = float((n1 + n2).sum(dtype=np.float64) * (0.5 * PITCH**2))
    alt = float(np.linalg.norm(np.cross(b, d), axis=1).sum(dtype=np.float64) * PITCH**2)
    z = q[inside(q), 2]
    return dict(
        cells=len(i),
        vertices=len(z),
        zmin=float(z.min()),
        zmax=float(z.max()),
        area_cm2=ar,
        corner_cm2=alt,
        min_cosine=float(co.min()),
        sha256=sha(q),
    )


def summary(rows):
    areas = np.array([r["corner_cm2"] for r in rows])
    h = np.array([r["zmax"] - r["zmin"] for r in rows])
    return dict(
        components=len(rows),
        vertices=sum(r["vertices"] for r in rows),
        cells=sum(r["cells"] for r in rows),
        area_cm2=round(sum(r["area_cm2"] for r in rows), 6),
        corner_cm2=round(float(areas.sum()), 6),
        largest_corner_cm2=round(float(areas.max(initial=0)), 6),
        over_half=int((areas >= 0.5).sum()),
        over_one=int((areas >= 1).sum()),
        z72=int((h >= 0.72 * SHAPE[0]).sum()),
        z99=int((h >= 0.99 * SHAPE[0]).sum()),
    )


def trace(vol):
    stride, origin, direction = projection()
    ptr, data, n = extract(vol, origin, direction, stride)
    return dict(ptr=ptr, data=data, direction=direction, origin=origin, stride=stride), n


def selected(index, rows):
    mapping = {(s["group"], s["part"]): j for j, s in enumerate(rows)}
    for g, t, i, j, q in segments(index):
        if (g, t) in mapping:
            rank = mapping[g, t]
            if sha(q) != rows[rank]["sha256"]:
                raise ValueError("Check grid digest")
            yield rank, q


def cli():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--build", action="store_true")
    choices = p.add_mutually_exclusive_group(required=True)
    choices.add_argument("--fetch", type=Path, help="Public M7 cache")
    choices.add_argument("--crop", type=Path, help="Local uint8 M7 crop as NPY")
    p.add_argument("--export", type=int, default=5, help="Top TIFXYZ grids to save, 0 to 1600")
    args = p.parse_args()
    if args.out.exists() or not 0 <= args.export <= 1600:
        p.error("Use a new folder and 0 to 1600 grids")
    if args.build:
        build()
    args.out.mkdir(parents=True)
    v = Scan(1447, args.fetch or args.out, online=args.fetch is not None)
    if args.crop is None:
        vol = surface(v, LOW, HIGH, args.out / "m7.npy")
    else:
        vol = np.load(args.crop, mmap_mode="r", allow_pickle=False)
    if vol.shape != SHAPE or vol.dtype != np.uint8 or hashlib.sha256(vol).hexdigest() != M7:
        raise ValueError("Check M7 input")
    start = time.monotonic()
    index, n = trace(vol)
    rows = []
    for g, t, i, j, q in segments(index):
        rows.append(dict(group=g, part=t, row=i, col=j, **info(q)))
    rows.sort(key=lambda r: -r["corner_cm2"])
    if not rows:
        raise ValueError("No complete output")
    sets = {f"top{limit}": summary(rows[:limit]) for limit in [80, 1600]}
    result = dict(
        source=v.keys["m7"],
        m7_sha256=M7,
        origin=list(LOW),
        shape=list(SHAPE),
        nodes=n,
        proposals=len(rows),
        **sets,
        seconds_before_export=round(time.monotonic() - start, 2),
    )
    np.savez(args.out / "rays.npz", **index)
    (args.out / "components.json").write_text(
        json.dumps(rows, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    if args.export:
        for rank, q in selected(index, rows[: args.export]):
            save(args.out / f"fan-{rank + 1:04d}.tifxyz", q, [0.5, 0.5], v.plan["volume"])
    text = json.dumps(result, indent=2, allow_nan=False)
    (args.out / "report.json").write_text(text + "\n", encoding="utf-8")
    print(text)


if __name__ == "__main__":
    cli()
