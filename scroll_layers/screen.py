"""Separate geometric acceptance from a native CT observation policy.

A dark inclusion may be an intensity clipped by the scanner. Its size alone
cannot prove this. Only use bounded modes on a reconstruction where such
zeros are expected. Strict mode counts every zero corner as unobserved.
"""
from itertools import product

import numpy as np
from scipy import ndimage as ndi

from ._geometry import normal, quadrilaterals, sample, unit
from .lattice import _keep, _parts
from .span import _window


def levels(image, points):
    from ._enclosure import levels as classify
    p = np.ascontiguousarray(points, dtype=np.float64)
    if p.ndim < 2 or p.shape[-1] != 3:
        raise ValueError("Expected an array of XYZ points")
    return classify(image, p.reshape(-1, 3)).reshape(p.shape[:-1])


def interior(vol, grid):
    base = grid[:-1, :-1]
    u, v = grid[:-1, 1:]-base, grid[1:, :-1]-base
    twist = grid[1:, 1:]-base-u-v
    a, b = np.meshgrid(np.linspace(0., 1., 5), np.linspace(0., 1., 5))
    a, b = a.reshape(-1, 1), b.reshape(-1, 1)
    points = base[..., None, :]+u[..., None, :]*a+v[..., None, :]*b+twist[..., None, :]*(a*b)
    return levels(vol, points).max(axis=2)


def _probe(vol, grid, limits):
    n = normal(grid, .6)
    points = grid[:, :, None]+np.arange(-7., 8.)[None, None, :, None]*n[:, :, None]
    along = unit(np.cross(n, np.gradient(grid, axis=1)))
    across = unit(np.cross(n, along))
    totals = np.zeros((4,)+points.shape[:-1], dtype=np.float32)
    count = np.zeros(totals.shape[:-1], dtype=np.uint8)
    for i, j in product((-4., -2., 0., 2., 4.), repeat=2):
        probe = points+(i*along+j*across)[:, :, None, :]
        code = levels(vol, probe).max(axis=2)
        if i == 0. and j == 0.:
            center = code
        observed = sample(vol, probe)
        for k in range(1+max(limits)):
            group = code == k
            totals[k][group] += observed[group]
            count[k] += group
    count = count.cumsum(axis=0)
    mean = totals.cumsum(axis=0)/np.maximum(count[..., None], 1)
    # Require independent contrast in complete nonzero profiles. A zero
    # inclusion cannot by itself turn a flat image into measured structure.
    strict = np.ptp(mean[0], axis=2)
    result = {}
    for k in limits:
        available = (center <= k) & (count[k] >= 13) & (count[0] >= 3)
        contrast = np.minimum(strict, np.ptp(mean[k], axis=2))
        strength = ndi.gaussian_filter(np.where(available, contrast, 0.), (.65, 1.3), mode="nearest")
        result[k] = available & (strength >= 4.)
    return result, interior(vol, grid)


def _exclude(valid, rejected, pinned):
    """Cover every unsupported face by invalidating at least one of its vertices."""
    keep = valid.copy()
    rows, cols = rejected.shape
    live = quadrilaterals(keep)
    # An exclusion can only delete faces. Prefer covering several failures
    # at once and losing fewer supported neighbors. Final order is row-major.
    for r, c in np.argwhere(live & rejected):
        if not live[r, c]:
            continue
        def penalty(a, b):
            area = np.s_[max(0, a-1):a+1, max(0, b-1):b+1]
            active = live[area]
            bad = rejected[area]
            return (int(pinned[a, b]), int((active & ~bad).sum()), -int((active & bad).sum()), a, b)
        *_, i, j = min(penalty(r+a, c+b) for a, b in np.ndindex(2, 2))
        keep[i, j] = False
        live[max(0, i-1):i+1, max(0, j-1):j+1] = False
    if np.any(quadrilaterals(keep) & rejected):
        raise ArithmeticError("Unscreened face")
    return keep


def observations(scan, grid, limits=(0,)):
    """Screen the assembled full grid, including every tile boundary."""
    if not limits or any(type(k) is not int or k not in range(4) for k in limits):
        raise ValueError("Unknown observation policy")
    shape = np.asarray(scan.shape)
    p = np.asarray(grid, dtype=float)
    if (p.ndim != 3 or p.shape[2] != 3 or min(p.shape[:2]) < 3 or not np.isfinite(p).all()
            or np.any(p < -512.) or np.any(p > shape[::-1]+512.)):
        raise ValueError("Unexpected surface")
    out = {k: np.zeros(p.shape[:2], bool) for k in limits}
    faces = np.full((len(p)-1, p.shape[1]-1), 255, np.uint8)
    records = []
    for (a, b, c, d), region, core, keys in _parts(p, shape):
        win = _window(scan, keys)
        support, mask = _probe(win.image, p[region]-win.origin, limits)
        for k in limits:
            out[k][a:b, c:d] = support[k][core]
        faces[a:b, c:d] = mask[core]
        records.append(dict(phase="screen", rows=[a, b-1], cols=[c, d-1],
                            blocks=len(keys), ct_sha256=win.sha256))
        del win
    if np.any(faces > 4):
        raise ArithmeticError("Incomplete face screening")
    return out, faces, records


def accepted(grid, prior, eligible, levels, limit, pinned):
    if (type(limit) is not int or limit not in range(4)
            or eligible.dtype.kind != "b" or eligible.shape != pinned.shape
            or levels.shape != (len(eligible)-1, eligible.shape[1]-1)):
        raise ValueError("Invalid eligibility, landmarks or policy")
    keep = _exclude(eligible, levels > limit, pinned)
    return _keep(grid, prior, keep, pinned)
