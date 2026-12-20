"""Recover a bounded gap by tracking relative shifts between CT profiles.

A normal on its own may meet several layers. Align adjacent intensity
profiles, then integrate the estimated shifts with zero displacement on
the observed grid. The same objective supports two calibrated spacings.
"""

import numpy as np
from scipy import ndimage as ndi
from scipy import sparse
from scipy.sparse.linalg import splu

from .dense import interpolate, normals


def _subgrid(seed, k):
    y, x = np.indices(tuple((np.array(seed.shape[:2]) - 1) * k + 1), dtype=np.float64) / k
    return np.stack(
        [
            ndi.map_coordinates(seed[:, :, ch].astype(float), [y, x], order=3, mode="nearest")
            for ch in range(3)
        ],
        axis=-1,
    )


def profiles(seed, mask, read, *, source="m7"):
    """Sample with read(N x D x 3 absolute XYZ) -> N x D native intensities.

    m7 and ct20 use 20-voxel charts, ct2 uses pitch 2. M7 must be the
    native 8-bit surface response in this acquisition.
    """
    if source == "ct2":
        radius = 18
        p = seed.astype(float)
        active = np.ones(mask.shape, bool)
    elif source in ("ct20", "m7"):
        radius = 50
        p = _subgrid(seed, 4)
        active = np.zeros(p.shape[:2], bool)
        active[::4, ::4] = mask
        active = ndi.maximum_filter(active, size=17)
    else:
        raise ValueError("Unknown sampling mode")
    n = normals(p)
    pos, unit = p[active], n[active]
    idx = np.argsort(pos[:, 2], kind="stable")
    y, x = np.where(active)
    offsets = np.arange(-radius, radius + 1)
    result = np.zeros(active.shape + (len(offsets),), dtype=np.float32)
    for indices in np.array_split(idx, max(1, int(np.ceil(len(pos) / 13000)))):
        loc = pos[indices, None, :] + unit[indices, None, :] * offsets[None, :, None]
        values = read(loc)
        if (
            values.shape != loc.shape[:-1]
            or not np.isfinite(values).all()
            or (values < 0).any()
            or (values > 255.001).any()
        ):
            raise ValueError("Expected finite unsigned native samples")
        result[y[indices], x[indices]] = values
    if not result.any():
        raise ValueError("No intensity signal in requested patch")
    return result if source == "ct2" else result.astype(np.float16).astype(np.float32)


def _operators(mask):
    """Fixed-boundary Laplacian and the incidence matrix of the free edges."""
    h, w = mask.shape
    index = np.arange(mask.size).reshape(h, w)
    center = index[1:-1, 1:-1].ravel()
    I = sparse.eye(mask.size, format="csr")
    lap = 4 * I[center] - sum(I[center + s] for s in (-1, 1, -w, w))
    A = lap[:, mask.ravel()]
    pairs = []
    for axis in (0, 1):
        a, b = [(np.s_[:-1, :], np.s_[1:, :]), (np.s_[:, :-1], np.s_[:, 1:])][axis]
        ok = mask[a] | mask[b]
        pairs.append(np.column_stack([index[a][ok], index[b][ok]]))
    edges = np.concatenate(pairs)
    free = I[:, mask.ravel()]
    E = free[edges[:, 1]] - free[edges[:, 0]]
    return (A.T @ A).tocsc(), E, edges


def _mismatch(signal, edges, width, k, xy, z, window):
    """Compare every pair of neighboring profiles over small integer shifts."""
    left = edges[:, 0]
    dy = (edges[:, 1] - left == width)[:, None]
    t = np.arange(k + 1)[None, :]
    y = (left // width)[:, None] * k + dy * t
    x = (left % width)[:, None] * k + (~dy) * t
    values = ndi.gaussian_filter(signal, (xy, xy, z), mode="nearest")[y, x] / 255.0
    a, b = values[:, :-1], values[:, 1:]
    mid = a.shape[-1] // 2
    shifts = np.arange(-window, window + 1)
    distances = np.arange(-mid + window, mid - window + 1)
    cost = np.empty(a.shape[:2] + (len(shifts), len(distances)), np.float32)
    for i, shift in enumerate(shifts):
        start = distances + mid - shift // 2
        diff = a[..., start] - b[..., start + shift]
        cost[:, :, i, :] = np.minimum(diff * diff, 0.42)
    return cost, distances, shifts


def _match(data, h, edges, scale, penalty, amplitude):
    cost, d, shifts = data
    k = cost.shape[1]
    t = (np.arange(k) + 0.5) / k
    z = h.ravel()[edges]
    loc = z[:, 0, None] * (1.0 - t) + z[:, 1, None] * t
    g = np.exp(-0.5 * ((d - loc[..., None]) / scale) ** 2).astype(np.float32)
    g /= g.sum(-1, keepdims=True)
    dist = np.einsum("ijtz,ijz->ijt", cost, g) + penalty * shifts**2
    j = dist.argmin(-1).clip(1, len(shifts) - 2)
    a, b, c = [np.take_along_axis(dist, (j + i)[..., None], axis=-1)[..., 0] for i in (-1, 0, 1)]
    curvature = np.maximum(a + c - 2 * b, 1e-5)
    step = shifts[j] + np.clip(0.5 * (a - c) / curvature, -1.0, 1.0)
    confidence = np.clip((curvature - penalty * 1.7) / (0.005 + 0.4 * b), 0.03, 1.0)
    return amplitude * step.sum(1), confidence.mean(1)


def _integrate(seed, mask, signal, source):
    if source == "ct2":
        k, xy, z, window, scale, penalty, amplitude, reg, robust, iterations = (
            1,
            1.6,
            1.1,
            3,
            4.0,
            0.00006,
            1.0,
            1.0,
            3.0,
            3,
        )
    elif source == "m7":
        k, xy, z, window, scale, penalty, amplitude, reg, robust, iterations = (
            4,
            0.55,
            1.3,
            5,
            5.0,
            0.0016,
            1.15,
            0.22,
            6.0,
            4,
        )
    elif source == "ct20":
        k, xy, z, window, scale, penalty, amplitude, reg, robust, iterations = (
            4,
            0.5,
            1.3,
            5,
            5.0,
            0.00012,
            1.0,
            0.22,
            6.0,
            4,
        )
    else:
        raise ValueError("Unknown source")
    H, E, edges = _operators(mask)
    I = sparse.eye(int(mask.sum()), format="csc")
    field = _mismatch(signal, edges, mask.shape[1], k, xy, z, window)
    h = np.zeros(mask.shape)
    for _ in range(iterations):
        shift, confidence = _match(field, h, edges, scale, penalty, amplitude)
        w = confidence / np.sqrt(1.0 + ((E @ h[mask] - shift) / robust) ** 2)
        A = E.T @ sparse.diags(w) @ E + reg * H + 0.005 * I
        h[mask] = splu(A.tocsc()).solve(E.T @ (w * shift))
    p = seed.copy()
    p[mask] += normals(seed)[mask] * h[mask, None]
    return p


def propose(xyz, missing, read, *, source="m7"):
    """Read only observed XYZ and intensity profiles. Return a new float32 grid.

    Supply a small complete rectangular neighborhood with a Boolean mask of
    missing vertices and at least two rows and columns of fixed rim. Masked
    coordinates are ignored. The result still requires inspection.
    """
    mask = np.asarray(missing)
    if source != "ct2" and (mask.size > 16000 or mask.sum() > 4000):
        raise ValueError("Crop the coarse patch to the nearby intact rim")
    seed = interpolate(xyz, mask)
    u = profiles(seed, mask, read, source=source)
    p = _integrate(seed, mask, u, source)
    if not np.isfinite(p).all() or not np.array_equal(p[~mask], xyz[~mask]):
        raise ValueError("Invalid proposal or altered fixed point")
    return p
