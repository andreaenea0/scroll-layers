"""Anchor a dense normal displacement field to the accepted side of a sheet."""

import numpy as np
from scipy import sparse
from scipy.ndimage import gaussian_filter, gaussian_filter1d
from scipy.sparse.linalg import spsolve


def normals(points):
    """Use the proposal's own grid for the direction of each depth profile."""
    a = gaussian_filter(points.astype(float), (1., 1., 0.), mode="nearest")
    dy, dx = np.gradient(a, axis=(0, 1))
    v = np.cross(dx, dy)
    length = np.linalg.norm(v, axis=-1, keepdims=True)
    if np.min(length) < 1e-6:
        raise ValueError("Degenerate cell in proposal")
    return v / length


def differences(shape, approved_columns):
    """Signed incidence matrix, first vertical edges and then horizontal ones.

    Eliminate the approved variables. Their depth change is exactly zero.
    """
    height, width = shape
    index = np.arange(height * width).reshape(shape)
    src = np.r_[index[:-1].ravel(), index[:, :-1].ravel()]
    dst = np.r_[index[1:].ravel(), index[:, 1:].ravel()]
    data = np.tile([-1., 1.], len(src))
    row = np.arange(len(src)).repeat(2)
    col = np.column_stack((src, dst)).ravel()
    incidence = sparse.csr_matrix((data, (row, col)), shape=(len(src), index.size))
    return incidence[:, index[:, approved_columns:].ravel()]


def derivatives(profiles, use_ct):
    """First-order depth registration for every pair of adjacent profiles."""
    sigma = (1.2, 1.2, 1.5) if use_ct else (.8, .8, 1.2)
    signal = gaussian_filter(profiles.astype(np.float32), sigma, mode="nearest")
    if use_ct:
        background = gaussian_filter1d(signal, 6., axis=-1, mode="nearest")
        signal = (signal - background) / 18.
    else:
        signal = signal / 100.
    slope = np.gradient(signal, axis=2)
    result = []
    for a, b in ((np.s_[:-1, :], np.s_[1:, :]), (np.s_[:, :-1], np.s_[:, 1:])):
        dz = .5 * (slope[a] + slope[b])
        result.append(((signal[a] - signal[b]) * dz, dz * dz))
    return result


def estimate(edges, height, radius, shrink):
    """Estimate relative displacements near the current sheet, with weights."""
    offsets, weights = [], []
    depth = edges[0][0].shape[-1]
    d = np.arange(depth, dtype=np.float32) - depth // 2
    for (a, b), (cross, energy) in zip(
        ((np.s_[:-1, :], np.s_[1:, :]), (np.s_[:, :-1], np.s_[:, 1:])), edges
    ):
        middle = (.5 * (height[a] + height[b]))[..., None].astype(np.float32)
        window = np.exp(-.5 * ((d - middle) / radius) ** 2)
        numerator = np.sum(window * cross, axis=2)
        strength = np.sum(window * energy, axis=2)
        typical = np.median(strength)
        delta = numerator / (strength + typical * shrink + 1e-6)
        offsets.append(np.clip(delta, -3., 3.).ravel())
        weights.append((strength / (typical + 1e-5)).clip(.12, 2.5).ravel())
    return np.concatenate(offsets), np.concatenate(weights)


def integrate(profiles, approved_columns, use_ct):
    """Solve the weighted least-squares problem from wide to narrow support."""
    shape = profiles.shape[:2]
    h = np.zeros(shape, dtype=float)
    if profiles.shape[-1] != 65 or not 1 <= approved_columns < shape[1]:
        raise ValueError("Expected 65 samples per point, a seed and an extension")
    if not np.isfinite(profiles).all():
        raise ValueError("Incomplete depth profiles")
    if use_ct:
        radii, gain, shrink = (20., 12., 8., 5., 3.), 1.13, .04
    else:
        radii, gain, shrink = (12., 7., 4.), 1., .015
    edges = derivatives(profiles, use_ct)
    D = differences(shape, approved_columns)
    for radius in radii:
        delta, weight = estimate(edges, h, radius, shrink)
        system = D.T @ D.multiply(weight[:, None])
        rhs = D.T @ (weight * (gain * delta))
        change = spsolve(system, rhs, use_umfpack=False)
        h[:, approved_columns:] = change.reshape(shape[0], -1)
    if not np.isfinite(h).all():
        raise ValueError("Unstable displacement estimate")
    return h


def correct(points, approved_columns, sample):
    """Return a review proposal and measurements using only the two input strips.

    sample(kind, positions) supplies trilinear native values at (..., 3) XYZ.
    The code never receives the assessment mesh, ink labels or reader scores.
    """
    if points.ndim != 3 or points.shape[2] != 3 or min(points.shape[:2]) < 5:
        raise ValueError("Expected a sheet grid")
    if not np.isfinite(points).all() or np.min(points) <= 0:
        raise ValueError("Use a continuous positive XYZ strip")
    if not 4 <= approved_columns < points.shape[1]:
        raise ValueError("Supply at least four approved columns and a new edge")
    xyz = points.astype(float)
    normal = normals(xyz)
    positions = xyz[..., None, :] + normal[..., None, :] * np.arange(-32., 33.)[:, None]
    m7 = sample("m7", positions)
    support = float(np.mean(m7[:, approved_columns:, 32]))
    # On a severely unsupported walk, switch to raw CT. The branch and all
    # constants were selected in development on PHerc. 139. See README.md.
    use_ct = support < 90.
    profiles = sample("raw", positions) if use_ct else m7
    h = integrate(profiles, approved_columns, use_ct)
    result = (xyz + normal.astype(np.float32) * h[..., None]).astype("<f4")
    dist = np.abs(h[:, approved_columns:])
    return result, {
        "m7_mean": support,
        "profile": "raw CT" if use_ct else "M7",
        "mean_abs_shift": float(dist.mean()),
        "max_abs_shift": float(dist.max()),
        "outside_profile": int((dist > 32).sum()),
    }
