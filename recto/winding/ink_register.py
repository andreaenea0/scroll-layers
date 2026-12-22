# SPDX-License-Identifier: MIT
"""Refine a marked sheet by matching its neighboring CT depth profiles."""

import numpy as np
from scipy import ndimage as ndi, sparse
from scipy.sparse.linalg import spsolve


def profiles(raw, mesh, direction):
    """Sample raw CT on the current grid, every four chart pixels."""
    p = mesh[::2, ::2]
    valid = np.isfinite(p).all(axis=2)
    d = np.arange(-25, 26, dtype="f4")
    pos = np.nan_to_num(p)[..., None, :] + d[:, None] * direction.astype("f4")
    intensity = ndi.map_coordinates(raw, pos.transpose(3, 0, 1, 2),
                                    order=1, mode="nearest", output="f4")
    mass = ndi.gaussian_filter(valid[..., None].astype("f4"), (1.5, 1.5, 0))
    smooth = ndi.gaussian_filter(intensity * valid[..., None], (1.5, 1.5, 0))
    sheet = smooth / np.maximum(mass, 1e-6)
    return valid, d, ndi.gaussian_filter1d(sheet, 1.4, axis=-1)


def shift(a, b, d):
    """Linearized displacement with attenuation in low-gradient neighborhoods."""
    w = np.exp(-0.5 * (d / 7) ** 2)
    gradient = np.gradient((a + b) * 0.5, axis=-1)
    strength = (w * gradient * gradient).sum(-1)
    level = np.median(strength[strength > 0]) if np.any(strength > 0) else 0.0
    flow = -(w * gradient * (b - a)).sum(-1) / (strength + 0.12 * level + 0.1)
    residual = ((b - a + flow[:, None] * gradient) ** 2 * w).sum(-1)
    confidence = 1 - residual / (3 * strength + 0.1)
    return flow.clip(-4, 4), 0.1 + 0.9 * confidence.clip(0, 1)


def step(raw, mesh, direction, rc):
    """Solve for the displacement whose finite differences match local flow."""
    valid, d, stacks = profiles(raw, mesh, direction)
    labels = np.arange(valid.size).reshape(valid.shape)
    edges = []
    for y, x in [(0, 1), (1, 0)]:
        lo = np.s_[:valid.shape[0] - y, :valid.shape[1] - x]
        hi = np.s_[y:, x:]
        use = valid[lo] & valid[hi]
        if use.any():
            u, w = shift(stacks[lo][use], stacks[hi][use], d)
            edges.append((labels[lo][use], labels[hi][use], u, w))
    if not edges:
        return mesh
    i, j, u, w = (np.concatenate(vals) for vals in zip(*edges, strict=True))
    n = valid.size
    e = sparse.csr_matrix(
        (np.tile([-1.0, 1], len(i)), np.stack((i, j), 1).ravel(),
         np.arange(0, 2 * len(i) + 1, 2)), shape=(len(i), n)
    )
    reg = e.T @ e
    system = e.T @ sparse.diags(w) @ e + 0.2 * (reg @ reg) + 0.00015 * sparse.eye(n)
    disp = spsolve(system.tocsc(), e.T @ (w * u)).reshape(valid.shape)
    coords = np.indices(mesh.shape[:2], dtype="f4") / 2
    field = ndi.map_coordinates(disp, coords, order=1, mode="nearest")
    # Anchor using the same bilinear interpolation as the original point trace.
    fixed = ndi.map_coordinates(field, rc.reshape(2, 1), order=1, mode="nearest")[0]
    return (mesh + (1.3 * (field - fixed))[..., None] * direction).astype("f4")


def limit_steps(mesh, move, direction, rc):
    """Bound steep changes without expanding the correction or touching a hole."""
    # The unmodified four vertices around the seed preserve its interpolated depth.
    i, j = np.maximum(0, np.floor(rc).astype(int))
    move[i:i + 2, j:j + 2] = 0
    base = mesh @ direction
    bounds = [np.maximum(0, 3.2 - np.abs(np.diff(base, axis=k))) for k in (0, 1)]
    for _ in range(sum(move.shape)):
        magnitude = np.abs(move)
        for k, cap in enumerate(bounds):
            a, b = (np.s_[:-1, :], np.s_[1:, :]) if k == 0 else (np.s_[:, :-1], np.s_[:, 1:])
            for dst, src in ((a, b), (b, a)):
                room = np.sign(move[dst]) * move[src] + cap
                magnitude[dst] = np.fmin(magnitude[dst], np.maximum(0, room))
        if np.array_equal(magnitude, np.abs(move), equal_nan=True):
            break
        move = np.copysign(magnitude, move)
    return move


def register(chart, seed, mesh):
    """Keep the original seed and topology. Move only along the common depth direction."""
    if not np.isfinite(mesh).all(axis=-1).any():
        return mesh
    rc = chart.coords(np.asarray(seed, dtype=float)[None, :])[0][0] / 2
    direction = chart.ax[2]
    out = mesh
    for _ in range(4):
        out = step(chart.cube, out, direction, rc)
    delta = (out - mesh) @ direction
    # Stay on the existing orthographic line and inside the CT crop.
    limit = np.full(mesh.shape[:2], 24.0)
    for k in range(3):
        if abs(direction[k]) < 1e-8:
            continue
        target = np.where(delta * direction[k] > 0, 254.0, 1.0)
        limit = np.minimum(limit, np.abs((target - mesh[..., k]) / direction[k]))
    move = np.clip(delta, -limit, limit)
    move = limit_steps(mesh, move, direction, rc)
    return (mesh + move[..., None] * direction).astype("f4")
