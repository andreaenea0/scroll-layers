# SPDX-License-Identifier: MIT
"""Request a second mark and propagate its measured correction over a sheet."""
import numpy as np
from scipy import ndimage as ndi

from .ink_field import Leaves
from .ink_trace import anchored, coarse
from .ink_register import register


def sample(a, p):
    """Piecewise linear interpolation along the exported quad diagonal."""
    p = np.asarray(p, float)
    shape = np.array(a.shape[:2])
    if not np.isfinite(p).all():
        raise ValueError("Check chart coordinates")
    ij = np.clip(np.floor(p).astype(int), 0, shape - 2)
    i, j = np.moveaxis(ij, -1, 0)
    u, v = np.moveaxis(p - ij, -1, 0)
    out = ((1-np.maximum(u, v))*a[i, j] + np.maximum(u-v, 0)*a[i+1, j]
           + np.minimum(u, v)*a[i+1, j+1] + np.maximum(v-u, 0)*a[i, j+1])
    ok = np.all((p >= 0) & (p <= shape-1), axis=-1)
    return np.where(ok, out, np.nan)


def quad(mask):
    return mask[1:, 1:] & mask[:-1, 1:] & mask[1:, :-1] & mask[:-1, :-1]


def keep_seed(mask, anchor):
    lives, _ = ndi.label(quad(mask))
    rc = np.clip(np.floor(anchor).astype(int), 0, np.array(lives.shape)-1)
    k = lives[tuple(rc)]
    out = np.zeros_like(mask, dtype=bool)
    if k:
        for i, j in np.ndindex(2, 2):
            out[i:i+lives.shape[0], j:j+lives.shape[1]] |= lives == k
    return out


class Guide:
    """A two-voxel graph in a 256-cubed local CT context. All points use ZYX."""

    def __init__(self, raw, seed):
        chart = Leaves(raw, None)
        wide = coarse(chart)
        mesh = anchored(wide, seed)
        if not quad(np.isfinite(mesh).all(-1)).any():
            raise ValueError("No sheet at the initial mark")
        self.build(wide, seed, mesh, anchored(chart, seed), register(wide, seed, mesh))

    def build(self, chart, seed, mesh, fine, aligned):
        self.chart = chart
        self.seed = np.asarray(seed, float)
        self.anchor = self.project(self.seed)
        self.mesh = mesh
        self.normal = chart.ax[2]
        self.loc = np.moveaxis(np.indices(mesh.shape[:2]), 0, -1).astype(float)
        self.base = (mesh-chart.center) @ self.normal
        self.valid = np.isfinite(mesh).all(-1)
        self.interior = self.valid & (np.abs(mesh-127.5).max(-1) < 96)
        if not np.isfinite(sample(self.base, self.anchor)):
            raise ValueError("No valid face at the first mark")
        alt = []
        for m in (fine, aligned):
            d = (m-mesh) @ self.normal
            ok = np.isfinite(d)
            mass = ndi.gaussian_filter(ok.astype(float), 3.)
            y = ndi.gaussian_filter(np.where(ok, np.clip(d, -16, 16), 0.), 3.)
            d = y/np.maximum(mass, 0.2)
            alt.append(d - sample(d, self.anchor))
        self.diff = np.stack(alt, -1)

    def project(self, point):
        return ((point-self.chart.center) @ self.chart.ax[:2].T + self.chart.shift)/2.

    def kernel(self, loc, target):
        # A smooth sheet error pinned to zero at the initial mark, plus
        # two local modes for coherent disagreements between the traces.
        def k(a, b):
            return np.exp(-np.sum((a-b)**2, axis=-1)/(2*44.**2))
        d = self.diff[tuple(np.moveaxis(loc.astype(int), -1, 0))]
        w = np.stack([sample(c, target) for c in np.moveaxis(self.diff, -1, 0)], -1)
        pair = k(loc, target)
        return 6.25*(pair-k(loc, self.anchor)*k(self.anchor, target)) + pair*np.sum(d*w, axis=-1)

    def choices(self):
        # The same directions and distances are available to both policies.
        a = np.arange(16) * np.pi/8
        directions = np.column_stack((np.sin(a), np.cos(a)))
        q = np.rint(self.anchor + np.array([24, 36, 48])[:, None, None]*directions).reshape(-1, 2)
        q = q[np.isfinite(sample(self.base, q))]
        q = q[self.interior[tuple(q.astype(int).T)]]
        if not len(q):
            return q, np.zeros(0)
        domain = self.loc[::4, ::4][self.interior[::4, ::4]]
        k = self.kernel(domain[:, None, :], q[None, :, :])
        gain = np.sum(k*k, axis=0)/np.maximum(self.kernel(q, q), 1e-8)
        return q, gain

    def request(self):
        q, gain = self.choices()
        if not len(q):
            return None
        return self.mesh[tuple(q[gain.argmax()].astype(int))].astype(float)

    def apply(self, mark):
        mark = np.asarray(mark, float)
        if mark.shape != (3,) or not np.isfinite(mark).all() or np.any((mark < 1) | (mark > 254)):
            raise ValueError("Check the second mark in the crop")
        q = self.project(mark)
        delta = (mark-self.chart.center) @ self.normal - sample(self.base, q)
        if not np.isfinite(delta) or abs(delta) > 24 or np.linalg.norm(q-self.anchor) < 8:
            raise ValueError("Choose a separated mark within 24 voxels of the proposed surface")
        y = self.kernel(self.loc, q)
        y -= sample(y, self.anchor)
        gain = sample(y, q)
        if not np.isfinite(gain) or gain < 1e-6:
            raise ValueError("Degenerate constraints")
        # Clip only the multiplier outside both constraints. Pin again
        # after clipping to respect triangle interpolation off lattice.
        scale = np.clip(y/gain, -1.5, 1.5)
        scale -= sample(scale, self.anchor)
        scale /= sample(scale, q)
        first = (self.seed-self.chart.center) @ self.normal - sample(self.base, self.anchor)
        z = first + scale*(delta-first)
        grid = self.mesh + z[..., None]*self.normal
        ok = self.valid & np.all((grid >= 1) & (grid <= 254), axis=-1)
        ok = keep_seed(ok, self.anchor)
        field = np.where(ok[..., None], grid, np.nan)
        height = (field-self.chart.center) @ self.normal
        if not np.isfinite(sample(height, q)):
            raise ValueError("No connected path to the confirmation")
        for a in (0, 1):
            d = np.linalg.norm(np.diff(field, axis=a), axis=-1)
            if np.any(d > 6):
                raise ValueError("A corrected edge exceeds six voxels")
        return field
