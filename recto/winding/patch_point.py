# SPDX-License-Identifier: MIT
"""Orient a square on papyrus using one native point, the CT and a scroll convention."""

import numpy as np
from scipy import ndimage as ndi

from .patch_reader import render


def local_frame(sample, center, shape, down_z=-1, inward=True):
    """ZYX axes. Round once and use a 49 cubed gradient tensor."""
    if down_z not in (-1, 1):
        raise ValueError("Choose +1 or -1 for the down direction")
    shape = np.asarray(shape)
    c = np.rint(np.asarray(center, dtype=float))
    if (shape.shape != (3,) or c.shape != (3,) or not np.isfinite(c).all() or
            not ((c >= 24) & (c < shape - 24)).all()):
        raise ValueError("A native CT point at least 24 voxels inside the scan is required")
    offsets = np.indices((49,)*3).reshape(3, -1).T - 24
    raw = np.asarray(sample(c + offsets), dtype="f4").reshape((49,)*3)
    if not np.isfinite(raw).all() or raw.max() <= raw.min():
        raise ValueError("No CT structure")
    grad = np.stack(np.gradient(ndi.gaussian_filter(raw, 1.25)), -1).reshape(-1, 3)
    weight = np.exp(-0.5 * (offsets**2).sum(1) / 10**2)
    tensor = grad.T @ (grad * weight[:, None])
    values, vectors = np.linalg.eigh(tensor)
    normal = vectors[:, -1]
    strength = float((values[-1] - values[-2]) / max(values[-1], 1e-12))
    toward = (shape - 1) * 0.5 - c
    toward[0] = 0
    if not inward:
        toward *= -1
    if toward @ normal < 0:
        normal = -normal
    row = np.array([down_z, 0.0, 0.0])
    row -= (row @ normal) * normal
    if np.linalg.norm(row) < 0.1:
        raise ValueError("Page orientation is ambiguous near horizontal papyrus")
    row /= np.linalg.norm(row)
    col = np.cross(row, normal)
    return c, np.stack([row, col]), strength


def square(sample, center, shape, side=448, down_z=-1, inward=True):
    c, axes, strength = local_frame(sample, center, shape, down_z, inward)
    return dict(center=c.tolist(), axes=axes.tolist(), size=[side, side]), strength


def read_point(sample, read, center, shape, *, side=448, down_z=-1, inward=True):
    mark, strength = square(sample, center, shape, side, down_z, inward)
    ink, zyx = render(mark, sample, read)
    return ink, zyx, mark, strength
