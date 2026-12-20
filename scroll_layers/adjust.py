"""Translate a small number of confirmed positions into a local sheet revision."""
import numpy as np
from scipy import ndimage as ndi
from scipy.sparse.linalg import spsolve
from scipy.spatial import cKDTree

from ._geometry import quadrilaterals
from .screen import accepted, observations


RADIUS = 9.
LIMIT = 32.


def suggestions(valid, risk, fixed, count=16, *, policy="mixed"):
    """Prioritize a spread of valid, movable, high-risk positions.

    Even-numbered requests under mixed use the farthest open vertex in
    the UV chart. Odd-numbered requests also use smoothed CT risk.
    """
    if (valid.ndim != 2 or valid.shape != risk.shape or valid.shape != fixed.shape
            or valid.dtype != np.bool_ or fixed.dtype != np.bool_ or not fixed.any()
            or not np.isfinite(risk).all() or type(count) is not int or not 1 <= count <= 64
            or policy not in ("mixed", "uniform", "risk")):
        raise ValueError("Invalid suggestion inputs")
    distance = ndi.distance_transform_edt(~fixed)
    possible = valid & ~fixed
    score = ndi.gaussian_filter(np.maximum(0., risk)*valid, 2.)
    if possible.any():
        median = max(.01, float(np.median(score[possible])))
        upper = max(.1, float(np.percentile(score[possible], 95))-median)
        score = .6+np.clip((score-median)/upper, -.25, 2.1)
    r, c = np.indices(fixed.shape)
    out = []
    while len(out) < count and possible.any():
        if policy == "uniform" or (policy == "mixed" and len(out) % 2 == 1):
            weights = distance
        else:
            weights = score*distance**(.6 if policy == "mixed" else 1.)
        selection = np.where(possible, weights, -np.inf)
        i, j = np.unravel_index(selection.argmax(), selection.shape)
        distance = np.minimum(distance, np.hypot(i-r, j-c))
        possible[i, j] = False
        out.append((int(i), int(j)))
    return np.array(out, dtype=int).reshape(-1, 2)


def _kernel(a, b):
    # Wendland C2 in the discrete two-dimensional surface chart.
    matrix = a.sparse_distance_matrix(b, RADIUS, output_type="coo_matrix")
    t = np.minimum(1., matrix.data/RADIUS)
    matrix.data = (1.-t)**4*(4.*t+1.)
    return matrix.tocsr()


def interpolate(grid, sites, new, fixed):
    """Apply native-vector displacements. Each supplied landmark stays put.

    A second radial taper forces the displacement to zero outside the union
    of nine-pitch disks, even where an anchor's basis would reach farther.
    The input grid must have the same float32 values as its TIFXYZ.
    """
    sites, new = np.asarray(sites), np.asarray(new)
    if (fixed.ndim != 2 or fixed.dtype != np.bool_ or grid.shape != fixed.shape+(3,)
            or sites.ndim != 2 or sites.shape[1] != 2 or sites.dtype.kind not in "iu"
            or new.shape != (len(sites), 3) or new.dtype.kind not in "iuf"
            or not 1 <= len(sites) <= 64 or len(np.unique(sites, axis=0)) != len(sites)
            or np.any(sites < 0) or np.any(sites >= fixed.shape)
            or not np.isfinite(grid).all() or not np.array_equal(grid, grid.astype("<f4"))
            or not np.isfinite(new).all() or np.any(new < 0.) or np.any(new > 2**30)):
        raise ValueError("Invalid correction request")
    loc = tuple(sites.T)
    if fixed[loc].any():
        raise ValueError("A supplied landmark cannot be moved")
    revised = new.astype("<f4").astype(float)
    shift = revised-grid[loc]
    if np.any(np.linalg.norm(shift, axis=1) > LIMIT):
        raise ValueError("Correction exceeds 32 native voxels. Rebuild the guides for this region.")
    anchors = np.argwhere(fixed)
    controls = cKDTree(np.vstack((sites, anchors)))
    values = np.vstack((shift, np.zeros((len(anchors), 3))))
    beta = spsolve(_kernel(controls, controls), values, permc_spec="MMD_AT_PLUS_A")
    delta = np.zeros_like(grid, dtype=float)
    marked = np.zeros_like(fixed)
    marked[loc] = True
    distance = ndi.distance_transform_edt(~marked)
    change = (distance < RADIUS) & ~fixed
    taper = np.clip((RADIUS-distance[change])/(RADIUS*.4), 0., 1.)
    taper = taper*taper*(3.-2.*taper)
    active = np.argwhere(change)
    # Bound temporary matrix size on densely guided sheets.
    for i in range(0, len(active), 1024):
        q = active[i:i+1024]
        weight = _kernel(cKDTree(q), controls)
        delta[tuple(q.T)] = (weight@beta)*taper[i:i+len(q), None]
    result = (grid+delta).astype("<f4").astype(float)
    result[loc] = revised
    if (not np.isfinite(result).all() or not np.array_equal(result[fixed], grid[fixed])
            or not np.array_equal(result[~change], grid[~change])):
        raise ArithmeticError("Correction escaped its neighborhood")
    return result


def revise(scan, xyz, prior, valid, fixed, sites, new, *, limit=0):
    """Recheck CT, orientation and attachment. Rejected vertices stay rejected."""
    if (type(limit) is not int or limit not in (0, 2) or valid.shape != fixed.shape
            or valid.dtype != np.bool_ or xyz.shape != prior.shape):
        raise ValueError("Different surface layouts or unknown observation policy")
    adjusted = interpolate(xyz, sites, new, fixed)
    loc = tuple(np.asarray(sites).T)
    if not valid[loc].all():
        raise ValueError("Only points on the proposed surface can be corrected")
    if np.any(adjusted[loc] > np.array(scan.shape)[::-1]-1):
        raise ValueError("Correction outside the scan")
    pinned = fixed.copy()
    pinned[loc] = True
    eligibility, faces, records = observations(scan, adjusted, (limit,))
    keep = accepted(adjusted, prior, valid & eligibility[limit], faces, limit, pinned)
    if (keep & ~valid).any() or np.any(quadrilaterals(keep) & (faces > limit)):
        raise ArithmeticError("An unsupported face was admitted")
    return adjusted, keep, pinned, records
