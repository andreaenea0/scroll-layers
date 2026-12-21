"""Equal-guide controls for single-plane contour transport experiments."""

import cv2
import numpy as np
from scipy import ndimage as ndi

from . import carry, folio


def optical(window):
    """Farneback on successive XY images, three-voxel averaging in Z."""
    nx, ny = (window.hi - window.lo + 11) // 12
    shifts = np.empty((len(window.zs) - 1, ny, nx, 2), "f")
    last = None
    for i, z in enumerate(window.zs):
        patch = np.zeros((ny * 4, nx * 4), "f")
        for shift, w in [(-1, 0.25), (0, 0.5), (1, 0.25)]:
            p = window.read(int(z + shift))
            p = cv2.copyMakeBorder(
                p, 0, int(12 * ny - p.shape[0]), 0, int(12 * nx - p.shape[1]), cv2.BORDER_REPLICATE
            )
            patch += w * cv2.resize(p, (int(nx * 4), int(ny * 4)), interpolation=cv2.INTER_AREA)
        if last is not None:
            v = cv2.calcOpticalFlowFarneback(last, patch, None, 0.5, 3, 15, 3, 5, 1.3, 0)
            shifts[i - 1] = cv2.resize(v, (int(nx), int(ny)), interpolation=cv2.INTER_AREA) * 0.75
        last = patch
    window.held = None
    return ndi.gaussian_filter1d(
        np.pad(shifts, ((8, 8), (0, 0), (0, 0), (0, 0)), mode="edge"), 0.8, axis=0, mode="nearest"
    )


def normal_velocity(window, field, p, z):
    q = p[None].astype("f")
    n = folio.normal(ndi.gaussian_filter1d(q, 2.0, axis=1))
    u = folio.sample(field, window.start, np.array([z]), q, n)
    a = ndi.gaussian_filter1d(u[..., 2], 4.0, axis=1)
    b = ndi.gaussian_filter1d((u[..., :2] * n).sum(-1), 4.0, axis=1)
    speed = -a / np.maximum(b, 0.35)
    d = np.clip(speed, -1.8, 1.8)[..., None] * n
    return d[0]


def normal_steps(window, field, base, row):
    q = np.empty((len(window.zs), len(base), 2), "f")
    q[row] = base
    for sign in (-1, 1):
        for i in range(row, 0 if sign == -1 else len(q) - 1, sign):
            z = window.zs[i]
            v = normal_velocity(window, field, q[i], z)
            pred = q[i] + (2 * sign) * v
            cur = q[i] + (4 * sign) * normal_velocity(window, field, pred, z + 2 * sign)
            q[i + sign] = carry.redistribute(cur)
    return q


def methods(w, first, pins, row, field, velocity, flow):
    for name in ("copy", "normal", "farneback", "carry"):
        if name == "copy":
            q = np.broadcast_to(first, (len(w.zs), *first.shape)).copy()
            yield name, q, q, 0
            continue
        if name == "normal":
            q = normal_steps(w, field, first, row)
        else:
            q = carry.transport(first, flow if name == "farneback" else velocity, row, len(w.zs))
        out, sign = carry.refine(w, q, row, pins)
        yield name, q, out, sign
