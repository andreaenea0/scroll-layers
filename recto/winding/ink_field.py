"""Construct a smooth depth coordinate from a single 256³ crop of a rolled object.

The small lattice is centered at voxel positions 1.5, 5.5, …, 253.5.
Depth is in approximate voxel units. All axes, including the radial hint,
are in NumPy z,y,x order. No reference geometry is read.
"""

import numpy as np
from scipy import ndimage as ndi
from scipy.fft import dctn, idctn


def unit(x):
    return x / np.maximum(np.linalg.norm(x, axis=-1, keepdims=True), 1.0e-6)


def principal(cube, radial, pre=0.95, blur=6.0):
    """Orient local principal axes by a coherence-weighted consensus."""
    # Local spatial gradients, pooled in 4-voxel cells.
    x = ndi.gaussian_filter(cube.astype("f4"), pre)
    origin = 2
    g = np.stack(
        [
            (
                np.roll(x, -1, axis=i)[origin::4, origin::4, origin::4]
                - np.roll(x, 1, axis=i)[origin::4, origin::4, origin::4]
            )
            * 0.5
            for i in range(3)
        ],
        axis=-1,
    )
    # Combine two sample phases before pooling tensor entries.
    h = np.stack(
        [
            (np.roll(x, -1, axis=i)[1::4, 1::4, 1::4] - np.roll(x, 1, axis=i)[1::4, 1::4, 1::4])
            * 0.5
            for i in range(3)
        ],
        axis=-1,
    )
    m = np.empty(g.shape + (3,), dtype="f4")
    for i in range(3):
        for j in range(i + 1):
            t = g[..., i] * g[..., j] + h[..., i] * h[..., j]
            m[..., i, j] = m[..., j, i] = ndi.gaussian_filter(t, blur / 4.0)
    # Use a common sign for a family of approximately parallel layers.
    vals, axes = np.linalg.eigh(m)
    n = axes[..., 2]
    confident = (vals[..., 2] - vals[..., 1]) / np.maximum(vals[..., 2], 0.01)
    weights = confident**2 * (1 - np.exp(-vals[..., 2] / 48.0))
    M = np.einsum("abci,abcj,abc->ij", n, n, weights)
    mean = np.linalg.eigh(M)[1][:, -1]
    if radial is None:
        # Deterministic coordinate frame only. Neither sign is assumed to be recto.
        if mean[np.argmax(np.abs(mean))] < 0:
            mean = -mean
    else:
        if np.dot(mean, radial) < 0:
            mean = -mean
        if np.abs(mean @ radial) < 0.22:
            mean = unit(0.34 * radial + mean)
    n = np.where((n @ mean < 0)[..., None], -n, n)
    # Tilt toward the center radial direction only on low-coherence blocks.
    w = np.clip(weights * 2.7, 0.0, 1.0)[..., None]
    n = unit(w * n + (1.0 - w) * mean)
    e = unit(mean)
    up = [0.0, 1.0, 0.0] if radial is None and abs(e[0]) > 0.99 else [1.0, 0.0, 0.0]
    col = unit(np.cross(e, up))
    row = unit(np.cross(col, e))
    return np.stack([row, col, e]).astype("f4"), n


def cosine_field(d, rate=0.35):
    """Integrate edge targets with free boundaries and a Laplacian penalty."""
    shape = d.shape[:3]
    rhs = np.zeros(shape, dtype="f4")
    freq = np.zeros(shape, dtype="f4")
    for i in range(3):
        u = np.swapaxes(d[..., i], 0, i)
        y = 0.5 * (u[1:] + u[:-1])
        q = np.swapaxes(rhs, 0, i)
        q[1:] += y
        q[:-1] -= y
        k = np.arange(shape[i], dtype="f4")
        np.swapaxes(freq, 0, i)[:] += 4 * np.sin(np.pi * k / (2 * shape[i]))[:, None, None] ** 2
    freq[0, 0, 0] = 1.0
    v = idctn(dctn(rhs, norm="ortho") / (freq * (1.0 + rate * freq)), norm="ortho")
    return v - v.mean()


def depth(n, cycles=5, rate=0.35):
    """Alternate integration and bounded normal stretch, anchored at unit spacing."""
    w = np.ones(n.shape[:3], dtype="f4")
    for j in range(cycles):
        phi = cosine_field(n * w[..., None], rate)
        scale = sum(a * n[..., i] for i, a in enumerate(np.gradient(phi)))
        w = np.clip(0.28 + 0.72 * scale, 0.5, 1.8)
    return 4.0 * phi


def gridshape(ax):
    total = np.ceil(256 * np.abs(ax).sum(axis=1)).astype(int)
    return tuple(((total + 31) // 32 * 32).tolist())


class Leaves:
    """Approximate each iso-depth surface as a height graph in a common frame."""

    def __init__(self, cube, radial):
        if cube.shape != (256, 256, 256) or cube.dtype != np.uint8:
            raise ValueError("Expected uint8 (256,256,256) in z,y,x order")
        if radial is not None:
            radial = np.asarray(radial, dtype=float)
            if (
                radial.shape != (3,)
                or not np.isfinite(radial).all()
                or abs(radial[0]) > 1.0e-9
                or np.linalg.norm(radial) < 1.0e-6
            ):
                raise ValueError("Use (0, y - axis_y, x - axis_x) at the crop center")
            radial = unit(radial)
        ax, n = principal(cube, radial)
        phi = depth(n)
        self.cube = cube
        self.ax = ax
        self.phi = phi
        self.center = (np.array(cube.shape) - 1) * 0.5
        h, w, d = gridshape(ax)
        self.shape = (h, w)
        self.shift = np.array([(h - 1) * 0.5, (w - 1) * 0.5])
        self.du = 4
        i, j = np.indices((h // 4 + 1, w // 4 + 1), dtype="f4") * self.du
        self.base = (
            self.center + np.stack((i - self.shift[0], j - self.shift[1]), -1) @ ax[:2]
        ).astype("f4")
        a = (-self.base) / np.where(np.abs(ax[2]) < 1.0e-6, 1.0e-6, ax[2])
        b = (255 - self.base) / np.where(np.abs(ax[2]) < 1.0e-6, 1.0e-6, ax[2])
        self.lo = np.min(np.stack([a, b]), axis=0).max(-1)
        self.hi = np.max(np.stack([a, b]), axis=0).min(-1)
        self.cross = self.lo < self.hi
        self.fast = ndi.spline_filter(phi, order=3, output="f4", mode="mirror")

        self.i, self.j = np.indices((h, w), dtype="f4")
        self.allbase = (
            self.center + np.stack((self.i - self.shift[0], self.j - self.shift[1]), -1) @ ax[:2]
        ).astype("f4")

    def coords(self, points):
        p = np.asarray(points)
        d = ndi.map_coordinates(
            self.fast, ((p - 1.5) / 4).T, order=3, mode="mirror", prefilter=False
        )
        rc = (p - self.center) @ self.ax[:2].T + self.shift
        return rc, d

    def heights(self, level, iters=7):
        z = np.full(self.lo.shape, level, dtype="f4")
        for _ in range(iters):
            q = np.minimum(np.maximum(z, self.lo), self.hi)
            x = self.base + self.ax[2] * q[..., None]
            value = ndi.map_coordinates(
                self.phi, (x.transpose(2, 0, 1) - 1.5) / 4, order=1, mode="nearest"
            )
            z += 1.03 * (level - (value + z - q))
        ok = self.cross & (z >= self.lo - 3) & (z <= self.hi + 3)
        return z, ok

    def surface(self, level, sigma=1.0):
        """Smooth the inverse map and recompute outward normals at full pitch."""
        z, ok = self.heights(level)
        if ok.sum() < 10:
            return None
        # Derivative from the available field only.
        w = ndi.gaussian_filter(ok.astype("f4"), sigma, mode="constant")
        smooth = ndi.gaussian_filter(z * ok, sigma, mode="constant") / np.maximum(w, 1.0e-6)
        z = np.where(ok, z, smooth)
        y = ndi.gaussian_filter(z, sigma, mode="nearest")
        z = np.where(w > 0.72, y, z)
        h = ndi.map_coordinates(z, [self.i * 0.25, self.j * 0.25], order=3, mode="nearest")
        p = self.allbase + h[..., None] * self.ax[2]
        u, v = np.gradient(h)
        n = unit(self.ax[2] - u[..., None] * self.ax[0] - v[..., None] * self.ax[1])
        valid = ((p >= 0.0) & (p <= 255.0)).all(-1) & (
            ndi.map_coordinates(w, [self.i * 0.25, self.j * 0.25], order=1, mode="nearest") > 0.28
        )
        return p, n, valid

    def slab(self, level, sigma=1.0, offset=0, *, both=False):
        """Sample 17 planes, or their symmetric 18-plane union for both orientations."""
        surf = self.surface(level, sigma)
        if surf is None:
            return
        p, n, ok = surf
        if ok.sum() < 500:
            return
        rows, cols = np.where(ok)
        h, w = self.shape

        def bbox(a, maximum):
            low, high = a.min(), a.max() + 1
            size = min(max(128, int(np.ceil((high - low + 12) / 32)) * 32), maximum)
            b = min(max(0, (low + high - size) // 2), maximum - size)
            return int(b), int(b + size)

        top, bottom = bbox(rows, h)
        left, right = bbox(cols, w)
        use = np.s_[top:bottom, left:right]
        offsets = np.arange(8.5 if both else 7.5, -9, -1) + offset
        block = np.zeros((bottom - top, right - left, len(offsets)), dtype="f4")
        q = p[ok].T
        d = n[ok].T
        z = np.empty((len(offsets), len(rows)), dtype="f4")
        for i, k in enumerate(offsets):
            z[i] = ndi.map_coordinates(
                self.cube, q + d * k, order=1, mode="constant", output=np.float32
            )
        block[ok[use]] = z.T
        return use, block, ok[use]
