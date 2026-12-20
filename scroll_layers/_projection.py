"""Intersect the normal at a filled vertex with an independently traced sheet.

An XYZ nearest-neighbor query only initializes the two chart coordinates.
The returned normal distances must pass local coherence and rim checks.
"""
import numpy as np
from scipy.spatial import cKDTree


def dot(a, b):
    return np.einsum("...i,...i->...", a, b)


def unit(x):
    return x/np.maximum(np.linalg.norm(x, axis=-1, keepdims=True), 1.e-10)


def normals(p):
    return unit(np.cross(*np.gradient(p, axis=(0, 1))))


def _coeff(t):
    """Catmull-Rom interpolation weights on a regular one-dimensional chart."""
    return np.stack((-.5*t*(1.-t)**2,
                     1.+t*t*(-2.5+1.5*t),
                     .5*t*(1.+t*(4.-3.*t)),
                     -.5*t*t*(1.-t)), -1)


def _evaluate(mesh, y, x, cubic):
    """Interpolate at fractional mesh indices. Approximate the Jacobian bilinearly."""
    i = np.clip(y.astype(int), 0, mesh.shape[0]-2)
    j = np.clip(x.astype(int), 0, mesh.shape[1]-2)
    v, u = y-i, x-j
    a, b = mesh[i, j], mesh[i+1, j]
    c, d = mesh[i, j+1], mesh[i+1, j+1]
    twist = a-b-c+d
    dy, dx = b-a+u[:, None]*twist, c-a+v[:, None]*twist
    p = a+v[:, None]*(b-a)+u[:, None]*dx
    valid = (((a >= 0) & (b >= 0) & (c >= 0) & (d >= 0)).all(-1) &
             (u >= -1.e-5) & (u <= 1.00001) & (v >= -1.e-5) & (v <= 1.00001))
    if cubic:
        offset = np.arange(-1, 3)
        ends = (i > 0) & (j > 0) & (i < mesh.shape[0]-2) & (j < mesh.shape[1]-2)
        row = np.clip(i[:, None, None]+offset[None, :, None], 0, mesh.shape[0]-1)
        col = np.clip(j[:, None, None]+offset[None, None, :], 0, mesh.shape[1]-1)
        patch = mesh[row, col]
        supported = ends & (patch >= 0).all((1, 2, 3))
        q = np.einsum("ijkf,ij,ik->if", patch, _coeff(v), _coeff(u))
        p = np.where(supported[:, None], q, p)
    return p, dy, dx, valid


class Donor:
    """Reusable index of fully observed quads in one donor TIFXYZ."""

    def __init__(self, mesh):
        p = np.asarray(mesh)
        if (p.ndim != 3 or p.shape[-1] != 3 or min(p.shape[:2]) < 2 or
                p.dtype.kind != "f" or not np.isfinite(p).all() or np.max(abs(p)) > 2**23):
            raise ValueError("Check donor XYZ coordinates")
        self.mesh = mesh = p.astype(float, copy=True)
        good = (mesh >= 0).all(-1)
        mesh[~good] = -1.
        i, j = np.where(good[1:, 1:] & good[:-1, 1:] & good[1:, :-1] & good[:-1, :-1])
        if len(i) == 0:
            raise ValueError("Donor contains no observed face")
        self.ij = np.c_[i, j]+.5
        centers = .25*(mesh[i, j]+mesh[i+1, j]+mesh[i, j+1]+mesh[i+1, j+1])
        self.tree = cKDTree(centers)

    def distances(self, points):
        return self.tree.query(points)[0]

    def project(self, p, normal):
        """Return depth, signed normal cosine, validity and donor indices.

        Solve for D(y,x) = p + depth * n by projecting out the depth.
        Start on the bilinear surface. Switch to cubic interpolation in
        the interior. Only accept a converged, near-transverse intersection.
        """
        sites, n = p.reshape(-1, 3), normal.reshape(-1, 3)
        _, index = self.tree.query(sites)
        y, x = self.ij[index].T
        for turn in range(7):
            a, dy, dx, valid = _evaluate(self.mesh, y, x, turn >= 2)
            step = sites-a
            if turn == 6:
                break
            iy, ix = np.cross(dx, n), np.cross(n, dy)
            det = dot(dy, iy)
            inv = np.divide(1., det, out=np.zeros_like(det), where=np.abs(det) > 10.)
            y = y+np.clip(dot(iy, step)*inv, -1., 1.)
            x = x+np.clip(dot(ix, step)*inv, -1., 1.)
        depth = dot(n, -step)
        residual = np.linalg.norm(step+depth[:, None]*n, axis=-1)
        alignment = dot(unit(np.cross(dy, dx)), n)
        ok = valid & (residual < .005) & (np.abs(alignment) > .35) & (np.abs(depth) < 40.)
        shape = p.shape[:-1]
        return (depth.reshape(shape), alignment.reshape(shape), ok.reshape(shape),
                np.stack([y, x], 1).reshape(*shape, 2))
