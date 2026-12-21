"""Flatten a solid TIFXYZ in physical units. Keep the original triangles for every CT sample."""

import ctypes as C
import subprocess
from pathlib import Path

import numpy as np
from scipy.fft import dctn, idctn
from scipy.ndimage import gaussian_filter

LIB = Path(__file__).with_name("raster_kernel.so")


def build():
    for kernel in ("raster", "stretch"):
        build_kernel(kernel)


def build_kernel(kernel):
    subprocess.run(
        [
            "c++",
            "-std=c++17",
            "-O3",
            "-ffp-contract=off",
            "-fPIC",
            "-shared",
            str(LIB.with_name(kernel + ".cpp")),
            "-o",
            str(LIB.with_name(kernel + "_kernel.so")),
        ],
        check=True,
    )


def normed(x):
    length = np.linalg.norm(x, axis=-1, keepdims=True)
    if np.min(length) < 1.0e-9:
        raise ValueError("Degenerate direction")
    return x / length


def dot(x, y):
    return np.einsum("...i,...i->...", x, y)


def det(x, y):
    return x[..., 0] * y[..., 1] - x[..., 1] * y[..., 0]


def triangles(x):
    a, b, c, d = x[:-1, :-1], x[:-1, 1:], x[1:, 1:], x[1:, :-1]
    yield b - a, c - a
    yield c - a, d - a


def normals(p, sigma=2.5):
    """Estimate CT sampling directions. These do not change the mesh metric."""
    if (
        p.ndim != 3
        or p.shape[-1] != 3
        or min(p.shape[:2]) < 2
        or not (np.isfinite(p).all() and (p > 0).all())
    ):
        raise ValueError("Expected a complete H x W x 3 grid of positive voxel coordinates")
    if not np.isfinite(sigma) or sigma < 0:
        raise ValueError("Expected a nonnegative smoothing scale")
    dy, dx = np.gradient(p.astype("f8"), axis=(0, 1))
    if sigma:
        dx = gaussian_filter(dx, (sigma, sigma, 0), mode="nearest")
        dy = gaussian_filter(dy, (sigma, sigma, 0), mode="nearest")
    normal = normed(np.cross(dx, dy))
    for ex, ey in triangles(p):
        if (dot(np.cross(ex, ey), normal[:-1, :-1]) <= 0).any():
            raise ValueError("Fold or unresolved curvature in the input grid")
    return normal


def sqrt_metric(xx, xy, yy):
    d2 = xx * yy - xy * xy
    if np.min(d2) <= 1.0e-14:
        raise ValueError("Singular metric")
    d = np.sqrt(d2)
    s = np.sqrt(xx + yy + 2 * d)
    return (xx + d) / s, xy / s, (yy + d) / s


def affine(p):
    """One calibrated scale and shear for the entire sheet."""
    g = np.mean(
        [(dot(x, x).mean(), dot(x, y).mean(), dot(y, y).mean()) for x, y in face_axes(p)], axis=0
    )
    x, y, z = sqrt_metric(*g)
    i, j = np.indices(p.shape[:2], dtype=float)
    return np.stack((j * x + i * y, j * y + i * z), axis=-1)


def face_axes(q):
    # Both triangles have one horizontal and one vertical grid edge.
    a, b, c, d = q[:-1, :-1], q[:-1, 1:], q[1:, 1:], q[1:, :-1]
    yield b - a, c - b
    yield c - d, d - a


def target(dx, dy, s):
    x, y, z = s
    re = dx[..., 0] * x + (dx[..., 1] + dy[..., 0]) * y + dy[..., 1] * z
    im = dx[..., 1] * x + (dy[..., 1] - dx[..., 0]) * y - dy[..., 0] * z
    length = np.maximum(1.0e-13, np.hypot(re, im))
    c, b = re / length, im / length
    return np.stack((x * c - y * b, x * b + y * c), -1), np.stack(
        (y * c - z * b, y * b + z * c), -1
    )


def face_integrate(uv, matrices, freq):
    rhs = np.zeros_like(uv)
    for k, ((dx, dy), s) in enumerate(zip(face_axes(uv), matrices)):
        x, y = target(dx, dy, s)
        a, b, c, d = rhs[:-1, :-1], rhs[:-1, 1:], rhs[1:, 1:], rhs[1:, :-1]
        a -= y if k else x
        c += x if k else y
        if k:
            d += y - x
        else:
            b += x - y
    # A boundary edge has half weight, an interior edge has two contributions.
    # After inverse vertex mass weighting this is a reflected Laplacian.
    rhs[[0, -1]] *= 2
    rhs[:, [0, -1]] *= 2
    ft = dctn(rhs, axes=(0, 1), type=1)
    ft[0, 0] = 0.0
    return idctn(ft / freq, axes=(0, 1), type=1)


def face_fit(p, initial, steps=8):
    """Alternate face rotations with a global edge fit. UV distances are in voxels."""
    if steps < 1:
        raise ValueError("Expected at least one iteration")
    h, w = p.shape[:2]
    dx = 4 * np.sin(np.arange(w) * np.pi / (2 * (w - 1))) ** 2
    dy = 4 * np.sin(np.arange(h) * np.pi / (2 * (h - 1))) ** 2
    freq = 2 * (dy[:, None] + dx[None, :])
    freq[0, 0] = 1.0
    matrices = [sqrt_metric(dot(x, x), dot(x, y), dot(y, y)) for x, y in face_axes(p)]
    uv = initial - initial.mean(axis=(0, 1))
    baseline = [np.linalg.norm(np.cross(a, b), axis=-1) for a, b in triangles(p)]
    n = 0
    for _ in range(steps):
        new = face_integrate(uv, matrices, freq[..., None])
        scale = 1.0
        while scale > 1.0e-5:
            trial = uv + scale * (new - uv)
            if all(
                (det(x, y) > 0.05 * base).all() for (x, y), base in zip(triangles(trial), baseline)
            ):
                break
            scale *= 0.5
        else:
            break
        error = np.max(np.abs(trial - uv))
        uv = trial
        n += 1
        if error < 1.0e-5:
            break
    if n == 0:
        raise ValueError("Could not integrate a positive map")
    return uv - uv.min(axis=(0, 1)), n


def strain(p, uv):
    """Area-weighted distortion on both unsmoothed 3D triangles of every cell."""
    total = flat = energy = small = large = excess = 0.0
    lo, hi = np.inf, 0.0
    for (a, b), (u, v) in zip(triangles(p), triangles(uv)):
        xx, xy, yy = dot(a, a), dot(a, b), dot(b, b)
        w = np.sqrt(np.maximum(0.0, xx * yy - xy**2))
        area = det(u, v)
        if w.min() < 1.0e-10 or area.min() <= 0:
            raise ValueError("Degenerate triangle or fold")
        prod = area / w
        # trace(inv(G3) G2) = s1**2 + s2**2. Product is signed UV area / 3D area.
        trace = (yy * dot(u, u) + xx * dot(v, v) - 2 * xy * dot(u, v)) / w**2
        high = np.sqrt(0.5 * (trace + np.sqrt(np.maximum(0.0, trace**2 - 4 * prod**2))))
        low = prod / high
        excess += (w * ((low - 1 / low) ** 2 + (high - 1 / high) ** 2)).sum()
        total += w.sum()
        flat += area.sum()
        energy += (w * (np.log(low) ** 2 + np.log(high) ** 2)).sum()
        small += w[(low >= 0.9) & (high <= 1.1)].sum()
        large += w[(low < 0.8) | (high > 1.2)].sum()
        lo = min(lo, low.min())
        hi = max(hi, high.max())
    return {
        k: float(v)
        for k, v in dict(
            area=total / 2,
            flat_area=flat / 2,
            rms_log=np.sqrt(energy / (2 * total)),
            symmetric_excess=excess / total,
            both_within_10=small / total,
            either_outside_20=large / total,
            min_scale=lo,
            max_scale=hi,
        ).items()
    }


def invert(uv, pitch=1.0, max_pixels=12_000_000):
    """Return original (column,row) at each pixel center, or (-1,-1) outside."""
    if (
        uv.ndim != 3
        or uv.shape[-1] != 2
        or not np.isfinite(uv).all()
        or not (np.isfinite(pitch) and pitch > 0)
    ):
        raise ValueError("Check UV grid and pixel pitch")
    h, w = uv.shape[:2]
    grid = np.ascontiguousarray((uv - uv.min(axis=(0, 1))) / pitch, dtype="f8")
    if min(h, w) < 2 or max(h, w) > 25000 or grid.max() > max_pixels:
        raise ValueError("Check raster bounds")
    W, H = (int(np.floor(v + 1.0e-9)) + 1 for v in grid.max(axis=(0, 1)))
    if W * H > min(max_pixels, 100_000_000):
        raise ValueError("Output too large, choose a larger pitch or crop first")
    out = np.empty((H, W, 2), dtype="f8")
    fn = C.CDLL(str(LIB.resolve())).invert
    fn.argtypes = [C.c_int, C.c_int, C.c_void_p, C.c_int, C.c_int, C.c_void_p]
    fn.restype = C.c_int
    code = fn(h, w, grid.ctypes.data, H, W, out.ctypes.data)
    if code == 2:
        raise ValueError("Self-intersecting UV boundary")
    if code:
        raise ValueError("Inverted or overlapping UV triangles")
    if not (out[..., 0] >= 0).any():
        raise ValueError("No pixel centers inside, choose a smaller pitch")
    return out


def interpolate(q, xy):
    """Piecewise linear interpolation using top-left to bottom-right diagonals."""
    x, y = xy.T
    i, j = np.minimum(y.astype(int), q.shape[0] - 2), np.minimum(x.astype(int), q.shape[1] - 2)
    x, y = (x - j)[:, None], (y - i)[:, None]
    return (
        q[i, j] * (1 - np.maximum(x, y))
        + q[i, j + 1] * np.maximum(x - y, 0)
        + q[i + 1, j] * np.maximum(y - x, 0)
        + q[i + 1, j + 1] * np.minimum(x, y)
    )


def sample_map(p, n, uv, pitch=1.0):
    raw = invert(uv, pitch)
    ok = raw[..., 0] >= 0
    xyz = np.full((*ok.shape, 3), -1, dtype="f4")
    normal = np.zeros_like(xyz)
    worst = 0.0
    for i in range(0, len(ok), 64):
        key = slice(i, i + 64)
        valid = ok[key]
        if not valid.any():
            continue
        pos = raw[key][valid]
        xyz[key][valid] = interpolate(p, pos)
        normal[key][valid] = normed(interpolate(n, pos))
        y, x = np.where(valid)
        expected = pitch * np.column_stack([x, y + i]) + uv.min(axis=(0, 1))
        worst = max(worst, float(np.max(np.abs(interpolate(uv, pos) - expected))))
    if worst > 1.0e-5:
        raise ValueError("UV round trip failed")
    return xyz, normal, ok, worst
