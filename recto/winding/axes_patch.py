# SPDX-License-Identifier: MIT
"""Recover a small curved CT patch from a single oriented box.

All physical coordinates are native isotropic ZYX. The sampler accepts an
(N, 3) array and returns N raw intensities in [0,255]. The only geometry
inputs are the center, two tangent directions and physical height and width.
No projected point, validity mask, reader, sign identity or reference mesh.
"""

import numpy as np
from scipy import ndimage as ndi
from scipy.fft import dctn, idctn


def _frame(center, row, col, height, width):
    c, r, s = np.asarray([center, row, col], dtype=float)
    size = np.array([height, width], dtype=float)
    if c.shape != (3,) or not np.isfinite([c, r, s]).all():
        raise ValueError("Expected finite native ZYX coordinates")
    if size.shape != (2,) or not np.all((size > 0) & (size <= 1024)):
        raise ValueError("Expected physical sides in (0, 1024] voxels")
    if min(np.linalg.norm(r), np.linalg.norm(s)) < 1e-8:
        raise ValueError("Need two nonzero tangent directions")
    basis = np.stack([r / np.linalg.norm(r), s / np.linalg.norm(s)])
    n = np.cross(*basis)
    if np.linalg.norm(n) < 0.4:
        raise ValueError("Tangent directions are nearly collinear")
    shape = np.maximum(1, np.rint(size * 128 / size.max()).astype(int))
    chart = ((np.moveaxis(np.indices(shape), 0, -1) + 0.5) / shape - 0.5) * size
    return c, basis, n / np.linalg.norm(n), size, chart


def plane(center, row, col, height, width):
    """Flat control. Same tangent directions, physical size and output pixels."""
    c, basis, n, _, chart = _frame(center, row, col, height, width)
    p = c + chart @ basis
    return p, np.broadcast_to(n, p.shape).copy()


def _profiles(sample, surface, n, radius, pitch):
    """Only sample the neighborhood of the current graph, in bounded tiles."""
    offsets = np.arange(-radius, radius + 1, dtype="f4") * pitch
    slices = np.empty((*surface.shape[:2], len(offsets)), dtype="f4")
    depth = np.asarray(offsets[:, None] * n, dtype="f4")
    for y in range(0, len(surface), 44):
        for x in range(0, surface.shape[1], 44):
            region = np.s_[y:y + 44, x:x + 44]
            p = surface[region].astype("f4")[..., None, :] + depth
            raw = np.asarray(sample(p.reshape(-1, 3)), dtype="f4")
            if raw.shape != (p.size // 3,) or not np.isfinite(raw).all():
                raise ValueError("Expected one finite raw CT value per point")
            slices[region] = raw.reshape(slices[region].shape)
    # Remove low-frequency shading and suppress uncorrelated high frequencies.
    blur = ndi.gaussian_filter1d(slices, 0.85 / pitch)
    blur -= ndi.gaussian_filter1d(slices, 4.5 / pitch)
    rms = np.sqrt(np.mean(blur * blur, axis=-1, keepdims=True))
    power = ndi.gaussian_filter(rms[..., 0], 1.8)
    return np.clip(blur / np.maximum(rms, 3), -3, 3), power


def _shift(profiles, axis, pitch, radius, sigma, search):
    """Estimate residual displacement on each edge from local CT profile matches."""
    z = profiles.swapaxes(axis, 0)
    a, b = z[:-1], z[1:]
    scores = []
    # Symmetric depth weights prevent a preference for a particular direction.
    for k in range(-search, search + 1):
        m = z.shape[-1] - abs(k)
        left = a[..., max(-k, 0):max(-k, 0) + m]
        right = b[..., max(k, 0):max(k, 0) + m]
        d = (np.arange(m, dtype="f4") - (m - 1) / 2) * pitch
        w = np.exp(-0.5 * (d / radius) ** 2)
        w /= w.sum()
        cross = np.einsum("...k,...k,k->...", left, right, w)
        power = np.einsum("...k,...k,k->...", left, left, w)
        power += np.einsum("...k,...k,k->...", right, right, w)
        rho = 2 * ndi.gaussian_filter(cross, sigma) / (ndi.gaussian_filter(power, sigma) + 0.025)
        scores.append(rho - 0.022 * (k / search) ** 2)
    scores = np.stack(scores, axis=-1)
    loc = scores.argmax(axis=-1)
    i, j = np.indices(loc.shape)
    mid = scores[i, j, loc]
    left = scores[i, j, np.maximum(0, loc - 1)]
    right = scores[i, j, np.minimum(2 * search, loc + 1)]
    sub = 0.5 * (right - left) / np.maximum(2 * mid - left - right, 1e-6)
    sub = np.where((loc > 0) & (loc < 2 * search), sub, 0)
    gain = np.clip((mid - 0.10) / 0.45, 0, 1)
    step = (loc - search + sub) * pitch
    return (gain * step).swapaxes(0, axis), mid.swapaxes(0, axis)


def _extend(slope, corr, strength, axis):
    # Fit a quadratic bending trend robustly to coherent edges only. Continue
    # this trend across weak strips so the next pass can recover their signal.
    energy = strength.swapaxes(0, axis)
    energy = (0.5 * (energy[1:] + energy[:-1])).swapaxes(0, axis)
    relative = energy / max(3.0, np.percentile(strength, 85))
    conf = np.clip((corr - 0.24) / 0.20, 0, 1) * np.clip((relative - 0.66) / 0.15, 0, 1)
    if conf.mean() > 0.99 or np.count_nonzero(conf > 0.5) < max(20, slope.size // 25):
        return slope
    y, x = np.indices(slope.shape)
    design = np.stack([np.ones_like(slope), y / slope.shape[0] - 0.5, x / slope.shape[1] - 0.5], -1)
    model = design.reshape(-1, 3)
    weight = conf
    for _ in range(3):
        w = weight.ravel()
        mat = model.T @ (model * w[:, None])
        coeff = np.linalg.solve(mat + np.eye(3) * 0.01, model.T @ (w * slope.ravel()))
        fit = design @ coeff
        weight = conf / (1 + ((slope - fit) / 0.8) ** 2)
    local = ndi.gaussian_filter(weight * (slope - fit), 3) / (ndi.gaussian_filter(weight, 3) + 0.04)
    return conf * slope + (1 - conf) * (fit + local)


def _integrate(dy, dx, bend=0):
    """Least-squares edge integration with a hard center and free boundaries."""
    y, x = dy.shape[0] + 1, dx.shape[1] + 1
    rhs = np.zeros((y, x))
    rhs[1:] += dy
    rhs[:-1] -= dy
    rhs[:, 1:] += dx
    rhs[:, :-1] -= dx
    ay = 4 * np.sin(np.arange(y) * np.pi / (2 * y)) ** 2
    ax = 4 * np.sin(np.arange(x) * np.pi / (2 * x)) ** 2
    lap = ay[:, None] + ax
    lap[0, 0] = 1
    h = idctn(dctn(rhs, norm="ortho") / (lap * (1 + bend * lap)), norm="ortho")
    return h - h[y // 2, x // 2]


def _solve(sample, c, basis, n, size):
    step = 4.0
    half = np.ceil((size / 2 + 16) / step).astype(int)
    uv = (np.moveaxis(np.indices(2 * half + 1), 0, -1) - half) * step
    origin = c + uv @ basis
    height = np.zeros(origin.shape[:2])
    for radius, pitch, window, sigma, search in (
        (17, 1.5, 9.5, 1.8, 4),
        (16, 1.0, 6.5, 1.3, 3),
        (11, 1.0, 4.0, 1.0, 2),
    ):
        profiles, strength = _profiles(sample, origin + n * height[..., None], n, radius, pitch)
        slopes = []
        for axis in (0, 1):
            delta, corr = _shift(profiles, axis, pitch, window, sigma, search)
            slope = np.diff(height, axis=axis) + delta
            slope = _extend(slope, corr, strength, axis)
            slopes.append(np.clip(slope, -1.5 * step, 1.5 * step))
        height = _integrate(*slopes, bend=0.45)
    return height, uv, step


def _interp(field, uv, step):
    shape = np.asarray(field.shape[:2])
    q = np.moveaxis(uv / step + (shape - 1) / 2, -1, 0)
    if field.ndim == 2:
        return ndi.map_coordinates(field, q, order=1, mode="nearest")
    return np.stack([ndi.map_coordinates(v, q, order=1, mode="nearest")
                     for v in np.moveaxis(field, -1, 0)], -1)


def _unroll(uv, grad, basis, step):
    """Undo foreshortening by integrating a locally metric-preserving pullback.

    Let M be the tangent metric and g the height gradient. For each point,
    J = I - inv(M) g g.T / (s(s+1)), s = sqrt(1 + g.T inv(M) g),
    satisfies J.T (M + g g.T) J = M. Integrate in least squares because
    incompatible curvature cannot in general be flattened exactly.
    """
    inv = np.linalg.inv(basis @ basis.T)
    projected = uv.copy()
    for _ in range(3):
        g = _interp(grad, projected, step)
        v = g @ inv
        length = np.sqrt(1 + np.sum(v * g, axis=-1))
        corr = -v[..., :, None] * g[..., None, :] * (step / (length * (length + 1)))[..., None, None]
        dy = 0.5 * (corr[1:, :, :, 0] + corr[:-1, :, :, 0])
        dx = 0.5 * (corr[:, 1:, :, 1] + corr[:, :-1, :, 1])
        for k in range(2):
            projected[..., k] = uv[..., k] + _integrate(dy[..., k], dx[..., k])
    # A least-squares compromise on a highly distorted patch must not invert
    # a cell. Back off toward the tangent chart if the projected map folds.
    for _ in range(5):
        a = projected[:-1, :-1]
        b = projected[1:, :-1]
        c = projected[:-1, 1:]
        d = projected[1:, 1:]
        def area(u, v):
            return u[..., 0] * v[..., 1] - u[..., 1] * v[..., 0]
        if all(np.min(area(i, j)) > 0.05 * step**2
               for i in (b - a, d - c) for j in (c - a, d - b)):
            return projected
        projected = (projected + uv) / 2
    return uv


def patch(sample, center, row, col, height, width):
    """Return H×W×3 points and normals with longest side 128, in display order.

    row points down, col right. The sign of the normal follows their cross
    product in ZYX. The center is fixed. The surface must be a single graph
    over its central tangent plane. This does not resolve overhangs.
    """
    c, basis, n, size, chart = _frame(center, row, col, height, width)
    h, uv, step = _solve(sample, c, basis, n, size)
    grad = np.stack(np.gradient(h, step), axis=-1)
    coords = _interp(_unroll(uv, grad, basis, step), chart, step)
    # Keep every requested point inside the CT profile lattice.
    bounds = uv[-1, -1]
    if np.any(np.abs(coords) > bounds):
        change = coords - chart
        fraction = (bounds - np.sign(change) * chart) / np.maximum(np.abs(change), 1e-12)
        coords = chart + np.min(fraction) * change
    p = c + coords @ basis + _interp(h, coords, step)[..., None] * n
    g = _interp(grad, coords, step)
    normals = np.cross(basis[0] + n * g[..., 0:1], basis[1] + n * g[..., 1:2])
    return p, normals / np.linalg.norm(normals, axis=-1, keepdims=True)
