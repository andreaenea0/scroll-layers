"""Fill small, enclosed gaps on a fine papyrus grid using native CT profiles."""

from functools import lru_cache

import numpy as np
from scipy import sparse
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.sparse.linalg import splu


@lru_cache(maxsize=6)
def _plate(height, width, mask_bytes):
    """Factor two fixed-rim least squares problems. No coordinates enter the cache."""
    erase = np.frombuffer(mask_bytes, dtype=bool)
    ids = np.arange(height * width).reshape(height, width)
    centers = ids[1:-1, 1:-1].ravel()
    identity = sparse.eye(height * width, format="csr")
    lap = 4 * identity[centers] - sum(identity[centers + s] for s in (-width, -1, 1, width))
    movable = lap[:, erase]
    gram = (movable.T @ movable).tocsc()
    stiffness = 0.004
    plain = splu(gram)
    smooth = splu(gram + stiffness * sparse.eye(gram.shape[0], format="csc"))
    return plain, -movable.T @ lap, smooth, stiffness


def _validate(xyz, missing):
    a, m = np.asarray(xyz), np.asarray(missing)
    if (
        a.ndim != 3
        or a.shape[-1] != 3
        or a.dtype != np.float32
        or m.dtype != bool
        or m.shape != a.shape[:2]
    ):
        raise ValueError("Provide float32 XYZ and a Boolean missing mask on the same grid")
    if min(m.shape) < 5 or m.size > 65536 or not m.any() or m.sum() > 16384:
        raise ValueError("Expected a small patch and a nonempty gap")
    if m[:2].any() or m[-2:].any() or m[:, :2].any() or m[:, -2:].any():
        raise ValueError("Need two intact rings around the missing vertices")
    if not np.isfinite(a[~m]).all() or (a[~m] < 0).any():
        raise ValueError("Invalid vertex outside the gap")
    return a, m


def interpolate(xyz, missing):
    """Biharmonic reference solution, with each supplied coordinate held fixed."""
    a, m = _validate(xyz, missing)
    out = a.astype(np.float64)
    out[m] = 0.0
    solver, rhs, _, _ = _plate(*m.shape, m.tobytes())
    out[m] = solver.solve(rhs @ out.reshape(-1, 3))
    return out.astype(np.float32)


def normals(p):
    n = np.cross(*np.gradient(p.astype(float), axis=(0, 1)))
    return n / np.maximum(np.linalg.norm(n, axis=-1, keepdims=True), 1.0e-10)


def _depth(p, n, ct, origin):
    """Find a nearby maximum in smoothed native intensity along each normal."""
    ct = np.asarray(ct)
    origin = np.asarray(origin, dtype=float)
    if (
        origin.shape != (3,)
        or not np.isfinite(origin).all()
        or ct.ndim != 3
        or ct.dtype != np.uint8
    ):
        raise ValueError("Expected a native ZYX uint8 block and its XYZ origin")
    offset = np.arange(-13.0, 14.0)
    pos = p[:, :, None] + offset[None, None, :, None] * n[:, :, None]
    local = pos - origin
    if (local < 0).any() or (local > np.array(ct.shape[::-1]) - 1).any():
        raise ValueError("CT window too small for the 13-voxel profile margin")
    values = map_coordinates(ct, np.moveaxis(local[..., ::-1], -1, 0), order=1, output=np.float32)
    sm = gaussian_filter(values, (1.8, 1.8, 1.15), mode="nearest")
    span = np.arange(-6, 7)
    scores = sm[:, :, 13 + span] - 2.4 * span**2
    j = scores.argmax(-1).clip(1, len(span) - 2)
    a, b, c = [np.take_along_axis(scores, (j + k)[..., None], axis=-1)[..., 0] for k in (-1, 0, 1)]
    delta = 0.5 * (c - a) / np.maximum(0.001, 2 * b - a - c)
    return span[j] + np.clip(delta, -1.0, 1.0)


def _redistribute(points, m):
    """Equalize arc length on every bounded run without moving its endpoints."""
    q = points.astype(float)
    for _ in range(2):
        vel = np.zeros_like(q)
        for axis in (0, 1):
            patch = np.moveaxis(q, axis, 0)
            field = np.moveaxis(vel, axis, 0)
            mask = np.moveaxis(m, axis, 0)
            # Locate the preceding and following fixed point for each masked vertex.
            row = np.arange(len(mask))[:, None]
            left = np.maximum.accumulate(np.where(mask, 0, row), axis=0)
            right = np.minimum.accumulate(np.where(mask, len(mask) - 1, row)[::-1], axis=0)[::-1]
            i, j = np.where(mask)
            a, b = left[i, j], right[i, j]
            segment = np.linalg.norm(np.diff(patch, axis=0), axis=-1)
            s = np.pad(np.cumsum(segment, axis=0), ((1, 0), (0, 0)))
            travel = s[a, j] + (s[b, j] - s[a, j]) * ((i - a) / (b - a)) - s[i, j]
            tangent = patch[i + 1, j] - patch[i - 1, j]
            scale = np.maximum(1.0e-6, np.linalg.norm(tangent, axis=-1))
            field[i, j] += tangent * (travel / scale)[:, None]
        q[m] += 0.9 * vel[m]
    return q.astype(np.float32)


def repair(xyz, missing, ct, origin, *, even=True):
    """Return a separate proposal, with native coordinates and fixed observations."""
    a, m = _validate(xyz, missing)
    base = interpolate(a, m)
    n = normals(base)
    delta = _depth(base, n, ct, origin)
    _, _, smooth, stiffness = _plate(*m.shape, m.tobytes())
    height = smooth.solve(stiffness * delta[m])
    fitted = base.copy()
    fitted[m] += n[m] * height[:, None]
    result = _redistribute(fitted, m) if even else fitted
    if not np.isfinite(result).all() or not np.array_equal(a[~m], result[~m]):
        raise ValueError("Nonfinite proposal or changed observations")
    return result
