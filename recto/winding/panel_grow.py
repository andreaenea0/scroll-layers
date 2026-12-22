# SPDX-License-Identifier: MIT
"""Same one-mark propagation and readout on the HTC682 panels.

Requires the external unmodified qsurf.py in AndreasHad04/herculaneum-core-peel
a343a510b47ebb95caf5cc0138b147ad630c0159 (MIT, Andreas Hadjinicolaou).
Every public entry point here uses local native ZYX, as in Ink Slope.
The CT arm is a control for propagation. Only the WSM arm uses genuine Q.
"""
import hashlib
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree


def pinned_qsurf():
    import qsurf

    digest = hashlib.sha256(Path(qsurf.__file__).read_bytes()).hexdigest()
    if digest != "ee0eed78f75be575ae5ddc03cdcc4d1133a2af9fe181d49d5d013a3509da5e20":
        raise ValueError("Check qsurf.py at a343a510b47ebb95caf5cc0138b147ad630c0159")
    return qsurf


class CTField:
    """Supply CT structure tensors or the Ink Tie depth gradient to qsurf.grow.

    Trace-normalized tensors have gap 1 for a rank-one tensor and gap 0 in a
    locally isotropic region. Subtracting I/3 has no effect on a gap or axis.
    This arm uses neither WSM nor a learned confidence calibration.
    """

    def __init__(self, obj, vol4=None, *, blur=8):
        self.obj = obj
        if vol4 is None:
            self.gradient = np.gradient(obj.phi, 8)
            self.vol = None
        else:
            if vol4.shape != (*tuple(obj.size // 4), 6):
                raise ValueError("Expected packed gradient products at pitch four")
            self.vol = np.empty_like(vol4, dtype="f4")
            for k in range(6):
                ndi.gaussian_filter(
                    vol4[..., k], blur / 4, mode="nearest", output=self.vol[..., k]
                )

    def inside(self, p):
        return self.obj.support(2.0 * p + 0.5, rim=10) >= 0

    def normals(self, p, normal):
        if normal == "flat":
            return np.repeat(self.flat_n[None], len(p), axis=0), np.ones(len(p), bool)
        if normal == "phase" and self.vol is None:
            loc = (2.0 * p.T - 3.0) / 8.0
            gradient = np.column_stack(
                [ndi.map_coordinates(v, loc, order=1, mode="nearest") for v in self.gradient]
            )
            norm = np.linalg.norm(gradient, axis=-1)
            return gradient / np.maximum(norm[:, None], 1e-9), norm > 1e-3
        if normal != "q" or self.vol is None:
            raise ValueError("Use phase without vol4 or q/flat with vol4")
        a = np.empty((len(p), 3, 3), "f4")
        loc = (2.0 * p.T - 1.0) / 4.0
        for k, (i, j) in enumerate(zip(*np.triu_indices(3))):
            a[:, i, j] = a[:, j, i] = ndi.map_coordinates(
                self.vol[..., k], loc, order=1, mode="nearest"
            )
        w, v = np.linalg.eigh(a)
        gap = (w[:, 2] - w[:, 1]) / np.maximum(w.sum(1), 1e-8)
        return v[:, :, 2], gap > 0.05


def wsm_field(obj, q, band=None):
    """Use qsurf's own eigenvector handling. Q and band are at half scale.

    Q order is zz, yy, zy, zx, yx. Use the int8 Q from Villa, or an unpacked
    floating-point tensor. Band is a float32 half-grid with values in [0,1].
    Coordinates 2*i+0.5 are relative to the origin of the native CT tiles.
    """
    core = pinned_qsurf()
    n = np.asarray(obj.size) // 2
    if np.any(np.asarray(obj.base) % 2) or np.any(np.asarray(obj.size) % 2):
        raise ValueError("Panel origin and extent must align to the half-resolution field")
    if q.shape != (5, *n) or q.dtype not in (np.int8, np.float32, np.float64):
        raise ValueError("Expected five Q entries for every half-resolution voxel")
    if band is not None and (band.shape != tuple(n) or band.dtype != np.float32):
        raise ValueError("Expected a float32 band likelihood at half scale")

    class Panel(core.Fields):
        def __init__(self):
            self.q, self.n, self.flat_n = q, n, None

        def band(self):
            if band is None:
                raise ValueError("A band field is required to use the centroid snap")
            return band

        def inside(self, p):
            return super().inside(p) & (obj.support(2.0 * p + 0.5, rim=10) >= 0)

    return Panel()


def grow(field, mark, radius, *, normal="q", snap=0.0):
    """Run unmodified growth, preserving its original four-voxel sample pitch."""
    core = pinned_qsurf()
    if normal not in {"q", "flat", "phase"} or int(radius) != radius or radius < 1:
        raise ValueError("Check mode and radius")
    mark = np.asarray(mark, dtype=float)
    if mark.shape != (3,) or not np.isfinite(mark).all():
        raise ValueError("Expected one finite ZYX position")
    seed = (mark - 0.5) / 2.0
    if not field.inside(seed[None])[0]:
        raise ValueError("The point must have native CT support")
    if snap != 0 and (normal != "q" or not hasattr(field, "band")):
        raise ValueError("Snap needs WSM Q and band")
    grid = core.grow(field, seed, int(radius), normal, snap)
    return 2.0 * grid + 0.5


def dense(mesh, pitch):
    """Sample calibrated triangular charts at one native voxel nominal pitch."""
    if pitch not in (2, 4) or min(mesh.shape[:2]) < 2:
        raise ValueError("Expected a chart at pitch two or four")
    p = int(pitch)
    size = p * (np.asarray(mesh.shape[:2]) - 1) + 1
    out = np.empty((*size, 3), "f4")
    j = np.minimum(np.arange(size[1]) // p, mesh.shape[1] - 2)
    v = (np.arange(size[1]) / p - j)[..., None]
    for r in range(size[0]):
        i = min(r // p, mesh.shape[0] - 2)
        u = r / p - i
        out[r] = (
            (1 - np.maximum(u, v)) * mesh[i, j]
            + np.maximum(u - v, 0) * mesh[i + 1, j]
            + np.minimum(u, v) * mesh[i + 1, j + 1]
            + np.maximum(v - u, 0) * mesh[i, j + 1]
        )
    return out


def distances(obj, mesh, pitch, q):
    """Common Euclidean diagnostic. Recompute this for *both* methods.

    The native query set includes all known sites from trial.base.panel_cases.
    This differs from Ink Tie's chart projection and Core Peel's X5c test.
    The returned length-n distance vector can feed trial.geometry directly.
    """
    base = np.asarray(obj.base, "f4")
    exported = (mesh.astype(float) + base).astype("f4") - base
    p = dense(exported, pitch)
    a, b = np.gradient(p, axis=(0, 1))
    good = (obj.support(p, rim=10) >= 0) & (np.linalg.norm(np.cross(a, b), axis=-1) > 1e-6)
    if not good.any():
        return np.full(len(q), np.inf)
    return cKDTree(p[good]).query(q)[0]
