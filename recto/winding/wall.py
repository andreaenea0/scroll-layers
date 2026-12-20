"""Grow a reviewable face along a low-attenuation interval in two registered CT scans.

Array axes are height, tangential position and radial position, all in micrometers.
A result follows the boundary of a void. Touching plies can exchange that boundary.
"""

from dataclasses import dataclass

import numpy as np
from scipy import ndimage as ndi
from scipy import sparse
from scipy.sparse.csgraph import connected_components


@dataclass(frozen=True)
class Settings:
    blur: tuple = (5.0, 5.0, 3.5)
    thresholds: tuple = (60.0, 60.0)
    bridge_um: float = 10.0
    min_gap_um: float = 12.5
    max_gap_um: float = 200.0
    max_step_um: float = 17.5
    disagreement_um: float = 20.0


class Unresolved(ValueError):
    """The selected interval cannot be represented as one supported height field."""


def spacing(axes):
    if len(axes) != 3:
        raise ValueError("Expected three physical coordinate vectors")
    pitch = []
    for a in axes:
        a = np.asarray(a, float)
        if (
            a.ndim != 1
            or len(a) < 2
            or not np.isfinite(a).all()
            or a[1] <= a[0]
            or not np.allclose(np.diff(a), a[1] - a[0], rtol=1.0e-6, atol=1.0e-8)
        ):
            raise ValueError("Coordinate vectors must increase in regular steps")
        pitch.append(a[1] - a[0])
    return np.array(pitch)


def intervals(volume, step, threshold, settings):
    """Keep strictly bounded dark runs after closing thin bright interruptions."""
    val = ndi.gaussian_filter(volume.astype(np.float32), np.array(settings.blur) / step)
    low = val < threshold
    del val
    pitch = step[2]
    k = max(1, int(np.ceil(settings.bridge_um / pitch)))
    if k > 1:
        low = ndi.maximum_filter1d(low, k, axis=2)
        low = ndi.minimum_filter1d(low, k, axis=2, origin=0 if k % 2 else -1)
    y, x, r = np.nonzero(np.diff(low, axis=2))
    falling = low[y, x, r]
    pairs = (~falling[:-1]) & falling[1:] & (y[1:] == y[:-1]) & (x[1:] == x[:-1])
    i = np.flatnonzero(pairs)
    lo, hi = r[i] + 1, r[i + 1]
    thickness = (hi - lo + 1) * pitch
    keep = (
        (thickness >= settings.min_gap_um)
        & (thickness <= settings.max_gap_um)
        & (lo >= k)
        & (hi < volume.shape[2] - k)
    )
    return np.column_stack((y[i], x[i], lo, hi))[keep].astype(np.int32)


def correspond(a, b, shape, limit, offset=(0, 0)):
    """Reciprocal center inclusion on a row, overlap >= half the larger interval."""
    if not len(a) or not len(b):
        return np.array([], int), np.array([], int)
    y, x, lo, hi = a.T
    i, j, l, h = b.T
    yy = y + offset[0]
    xx = x + offset[1]
    center = (lo + hi) // 2
    key = (i.astype(np.int64) * shape[1] + j) * shape[2] + l
    query = (yy.astype(np.int64) * shape[1] + xx) * shape[2] + center
    idx = np.searchsorted(key, query, side="right") - 1
    match = (idx >= 0) & (i[idx] == yy) & (j[idx] == xx) & (h[idx] >= center)
    other = (l[idx] + h[idx]) // 2
    match &= (lo <= other) & (hi >= other)
    match &= np.maximum(abs(l[idx] - lo), abs(h[idx] - hi)) <= limit
    overlap = np.minimum(hi, h[idx]) - np.maximum(lo, l[idx]) + 1
    match &= 2 * overlap >= np.maximum(hi - lo + 1, h[idx] - l[idx] + 1)
    return np.flatnonzero(match), idx[match]


def connections(bands, shape, limit):
    row, col = [correspond(bands, bands, shape, limit, delta) for delta in ((0, 1), (1, 0))]
    i = np.r_[row[0], col[0]]
    j = np.r_[row[1], col[1]]
    return sparse.csr_matrix((np.ones(len(i), np.uint8), (i, j)), shape=(len(bands),) * 2)


@dataclass
class Patch:
    cells: np.ndarray
    low: np.ndarray
    high: np.ndarray
    separation: np.ndarray
    graph: sparse.csr_matrix
    origin: int
    seed_distance: float
    support: np.ndarray

    def position(self, axes, side="high"):
        if side not in ("low", "high"):
            raise ValueError("Select low or high")
        z, t, _ = axes
        return np.column_stack(
            (z[self.cells[:, 0]], t[self.cells[:, 1]], self.high if side == "high" else self.low)
        )


@dataclass
class Network:
    axes: tuple
    gaps: np.ndarray
    disagreement: np.ndarray
    graph: sparse.csr_matrix
    support: np.ndarray

    def grow(self, seed, erosions=3, max_distance=15.0):
        """Start inside a gap. Reject folded components or unsupported chart edges."""
        if not isinstance(erosions, int) or not 0 <= erosions <= 32:
            raise ValueError("Expected 0 to 32 erosions")
        if np.shape(seed) != (3,) or not np.isfinite(seed).all():
            raise ValueError("Use a finite (z, t, radius) seed")
        idx = np.flatnonzero(self.support >= erosions)
        if not len(idx):
            raise Unresolved("No supported gaps")
        z, t, r = self.axes
        y, x, lo, hi = self.gaps[idx].T
        u, w, s = seed
        delta = np.maximum(0, np.maximum(r[lo] - s, s - r[hi]))
        dist = np.hypot(np.hypot(z[y] - u, t[x] - w), delta)
        j = int(np.argmin(dist))
        if dist[j] > max_distance:
            raise Unresolved("No supported interval near the seed")
        _, cc = connected_components(self.graph[idx, :][:, idx], directed=False)
        use = idx[cc == cc[j]]
        v = self.gaps[use]
        key = v[:, 0].astype(np.int64) * len(t) + v[:, 1]
        if len(np.unique(key)) != len(key):
            raise Unresolved("Multiple radii on the same ray")
        g = self.graph[use, :][:, use]
        mask = np.zeros((len(z), len(t)), bool)
        mask[v[:, 0], v[:, 1]] = True
        edges = (mask[1:] & mask[:-1]).sum() + (mask[:, 1:] & mask[:, :-1]).sum()
        if edges != g.nnz:
            raise Unresolved("An unsupported edge would be drawn between neighbors")
        if not (mask[1:, 1:] & mask[:-1, 1:] & mask[1:, :-1] & mask[:-1, :-1]).any():
            raise Unresolved("No complete quadrilateral")
        return Patch(
            v[:, :2],
            r[v[:, 2]],
            r[v[:, 3]],
            self.disagreement[use],
            g,
            int(np.searchsorted(use, idx[j])),
            float(dist[j]),
            self.support[use],
        )


def build(axes, first, second, settings=Settings()):
    """No surface labels enter the graph. Every accepted edge occurs in both scans."""
    axes = tuple(np.asarray(v, float) for v in axes)
    step = spacing(axes)
    shape = tuple(map(len, axes))
    for image in (first, second):
        if image.shape != shape or image.dtype != np.uint8:
            raise ValueError("Expected two registered uint8 ZTR arrays")
    if len(settings.thresholds) != 2 or len(settings.blur) != 3:
        raise ValueError("Specify two thresholds and three blur scales")
    bands = [
        intervals(img, step, q, settings) for img, q in zip((first, second), settings.thresholds)
    ]
    i, j = correspond(*bands, shape, settings.disagreement_um / step[2])
    if not len(i):
        raise Unresolved("The two scans do not agree on any bounded interval")
    a, b = bands[0][i], bands[1][j]
    gap = a.copy()
    gap[:, 2:] = (a[:, 2:] + b[:, 2:] + 1) // 2
    delta = np.abs(a[:, 2:] - b[:, 2:]) * step[2]
    limit = settings.max_step_um / step[2]
    g = connections(a, shape, limit).multiply(connections(b, shape, limit))
    u = g + g.T
    active = np.ones(len(gap), np.int32)
    width = np.zeros(len(gap), np.uint8)
    for _ in range(32):
        active &= (u @ active) == 4
        width += active.astype(np.uint8)
    return Network(axes, gap, delta, g, width)
