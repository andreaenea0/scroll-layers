# SPDX-License-Identifier: MIT
"""Least-squares metric flattening of a height graph with a two-dimensional rotation."""
import numpy as np
from scipy import ndimage as ndi


def jacobian(u, pitch):
    return np.stack(np.gradient(u, pitch, axis=(0, 1)), axis=-1)


def determinant(y, x):
    return y[..., 0] * x[..., 1] - y[..., 1] * x[..., 0]


def minimum_area(q):
    y, x = np.diff(q, axis=0), np.diff(q, axis=1)
    return min(determinant(a, b).min() for a in (y[:, :-1], y[:, 1:]) for b in (x[:-1], x[1:]))


def flatten(f, h, steps=6):
    # The metric square root has singular values 1 and sqrt(1+|grad h|^2).
    g = np.stack(np.gradient(h.astype(float), f.step), axis=-1)
    s = np.sqrt(1.0 + np.sum(g * g, axis=-1))
    u = np.eye(2) + g[..., None, :] * g[..., :, None] / (s + 1.0)[..., None, None]
    r = u
    for _ in range(steps):
        corr = (r - np.eye(2)) * f.step
        dy = 0.5 * (corr[1:, :, :, 0] + corr[:-1, :, :, 0])
        dx = 0.5 * (corr[:, 1:, :, 1] + corr[:, :-1, :, 1])
        q = f.uv + np.stack([f.solve(dy[..., k], dx[..., k], bend=0.1) for k in (0, 1)], axis=-1)
        # Rotation minimizing local squared error between the two Jacobians.
        a = jacobian(q, f.step) @ u
        theta = np.arctan2(a[..., 1, 0] - a[..., 0, 1], a[..., 0, 0] + a[..., 1, 1])
        theta -= theta.mean()
        c, d = np.cos(theta), np.sin(theta)
        r = np.stack([c, -d, d, c], axis=-1).reshape(u.shape) @ u
    for i in range(8):
        if minimum_area(q) > 0.05 * f.step**2:
            return q
        q = 0.5 * (q + f.uv)
    raise ValueError("Flattening produced a folded cell")


def pull(field, ix, order=1):
    if field.ndim == 2:
        return ndi.map_coordinates(field, np.moveaxis(ix, -1, 0), order=order, mode="nearest")
    return np.stack([pull(x, ix, order) for x in np.moveaxis(field, -1, 0)], axis=-1)


class Map:
    def __init__(self, f, h):
        self.f = f
        self.h = h.astype("f8")
        self.p = f.mesh(h)
        self.flat = flatten(f, h)
        self.lo = np.floor(self.flat.min(axis=(0, 1))).astype(int)
        self.shape = tuple((np.ceil(self.flat.max(axis=(0, 1))).astype(int) - self.lo + 1).tolist())
        u, v = np.gradient(self.h, f.step)
        n = f.axes[2] - u[..., None] * f.axes[0] - v[..., None] * f.axes[1]
        self.normal = n / np.linalg.norm(n, axis=-1, keepdims=True)
        self.residual = self.flat - f.uv
        self.J = jacobian(self.flat, f.step).reshape(*f.shape, 4)
        self.limit = np.array(f.shape) - 1

    def inverse(self, pixels):
        # Extrapolate the last displacement outside the rectangular domain for
        # initialization. Only converged positions inside the grid are used.
        x = pixels + self.lo
        f = self.f
        ix = (x - f.lo) / f.step
        for k in range(7):
            d = (x - f.lo - pull(self.residual, ix)) / f.step - ix
            du, dv = np.moveaxis(d, -1, 0)
            a, b, c, e = np.moveaxis(pull(self.J, ix), -1, 0)
            delta = np.stack([e * du - b * dv, a * dv - c * du], -1)
            ix += delta / np.maximum(a * e - c * b, 0.1)[..., None]
            if np.max(abs(delta)) < 1e-5:
                break
        diff = pull(self.flat, ix) - x
        ok = ((ix >= -1e-6) & (ix <= self.limit + 1e-6)).all(-1) & (np.max(abs(diff), axis=-1) < 0.01)
        return ix, ok

    def at(self, pixels):
        ix, good = self.inverse(pixels)
        p = pull(self.p, ix)
        n = pull(self.normal, ix)
        n /= np.maximum(np.linalg.norm(n, axis=-1, keepdims=True), 1.0e-10)
        return p, n, good

    def project(self, zyx):
        ix = ((zyx - self.f.center) @ self.f.axes[:2].T - self.f.lo) / self.f.step
        ok = ((ix >= 0) & (ix <= self.limit)).all(-1)
        result = pull(self.flat, ix) - self.lo
        return np.where(ok[..., None], result, np.nan)

    def audit(self):
        a = []
        for axis in (0, 1):
            e = np.linalg.norm(np.diff(self.flat, axis=axis), axis=-1)
            r = np.linalg.norm(np.diff(self.p, axis=axis), axis=-1)
            a.append(np.abs(e / r - 1).ravel())
        rng = np.random.default_rng(20261222)
        ix = rng.random((8192, 2)) * self.limit
        q = pull(self.flat, ix) - self.lo
        loc, ok = self.inverse(q)
        return dict(
            shape=self.shape,
            origin=self.lo.tolist(),
            min_cell_jacobian=float(minimum_area(self.flat) / self.f.step**2),
            stretch_abs_q50_95_99_max=np.percentile(np.concatenate(a), [50, 95, 99, 100]).tolist(),
            samples=len(q),
            solved=int(ok.sum()),
            max_roundtrip=float(np.max(abs(loc - ix))) * self.f.step,
        )
