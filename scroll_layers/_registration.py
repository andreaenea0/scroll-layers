"""Short-range CT profile registration at fixed curves or a bounded hole."""

import numpy as np
from scipy import sparse
from scipy.interpolate import CubicSpline
from scipy.sparse.linalg import spsolve

from ._geometry import blur, dot, normal, sample, spatial
from ._offset import _stencils


def _upsample(grid, scale):
    x = grid.astype(float)
    for axis in (0, 1):
        t = np.arange(x.shape[axis])
        positions = np.linspace(0, t[-1], t[-1]*scale+1)
        x = CubicSpline(t, x, axis=axis, bc_type="natural")(positions)
    return x


def _flow(image, grid, normals):
    """Match neighboring profiles in both mesh directions.

    For a proposed step d compare overlapping samples centered near the
    midpoint. Robust costs give strong outliers bounded influence. Profile
    contrast and scan support determine the weight of the edge constraint.
    """
    z = np.arange(-17, 18, dtype=np.float32)
    points = grid[:, :, None]+z[None, None, :, None]*normals[:, :, None]
    signal = sample(image, points.astype(np.float32))
    active = (signal > 0.).mean(2)
    a = spatial(blur(signal, .94, 2), .45)
    a = .92*a+.08*np.clip(a, 25., 175.)
    a -= .54*blur(a, 6., 2)
    w = np.exp(-.5*(z[5:-5]/5.4)**2).astype(np.float32)
    w /= w.sum()
    offsets = np.arange(-5., 6., dtype=np.float32)
    predictions, weights = [], []
    for axis in (0, 1):
        x, y = (a[:-1], a[1:]) if axis == 0 else (a[:, :-1], a[:, 1:])
        valid = active[:-1]*active[1:] if axis == 0 else active[:, :-1]*active[:, 1:]
        costs = []
        for d in range(-5, 6):
            i = (d+1)//2
            j = i-d
            diff = x[:, :, 5+j:30+j]-y[:, :, 5+i:30+i]
            loss = diff*diff
            costs.append((loss/(loss+180.)) @ w)
        costs = spatial(np.stack(costs, -1), .8)
        contrast = costs.max(2)-costs.min(2)
        energy = costs+.002*offsets**2
        dist = np.exp(-46.*(energy-energy.min(2, keepdims=True)))
        delta = (dist @ offsets)/dist.sum(2)
        strength = (contrast/(contrast+.075))**2*valid
        predictions.append(delta.ravel())
        weights.append(strength.ravel())
    return np.concatenate(predictions), np.concatenate(weights)


def register(image, seed, *, free=None, passes=2):
    """Return a pitch-20 proposal. The caller must still check CT and topology.

    By default the first and last curves stay fixed. For hole repair, free
    identifies the missing grid points and every measured location stays
    fixed. Each solve estimates a signed displacement along the current
    normal, using the same two-axis graph as the other profile fits.
    """
    if seed.ndim != 3 or seed.shape[-1] != 3 or min(seed.shape[:2]) < 2:
        raise ValueError("Expected a complete XYZ grid")
    if not np.isfinite(seed).all() or passes not in (1, 2, 3, 4):
        raise ValueError("Invalid coordinates or registration iterations")
    scale = 3
    x = _upsample(seed, scale)
    _, _, edges, curve, penalty, middle = _stencils(x.shape[:2])
    fixed = np.zeros(x.shape[:2], dtype=bool)
    lock = np.zeros(x.shape[:2])
    lock[[0, -1]] = 4.
    if free is None:
        fixed[[0, -1]] = True
        lock[[0, -1], ::3*scale] = 100.
        smooth = .64
    else:
        if free.shape != seed.shape[:2] or free.dtype.kind != "b":
            raise ValueError("Expected a boolean footprint matching the seed")
        fixed[::scale, ::scale] = ~free
        lock[:, [0, -1]] = 4.
        lock[fixed] = 250.
        smooth = .57
    anchor = x.copy()
    for _ in range(passes):
        n = normal(x, 1.1)
        flow, trust = _flow(image, x, n)
        bend = dot(curve @ x.reshape(-1, 3), n.reshape(-1, 3)[middle])
        cost = trust/(1.+(.28*flow)**2)
        excursion = dot(x-anchor, n).ravel()
        if free is None:
            tether = np.clip(.003+.0008*abs(excursion), .003, .009)
            cap = 2.5
        else:
            tether = np.clip(.001+.00015*abs(excursion), .001, .007)
            cap = 2.45
        tether += lock.ravel()
        system = edges.T @ sparse.diags(cost) @ edges+smooth*penalty+sparse.diags(tether)
        force = edges.T @ (flow*cost)-smooth*.39*(curve.T @ bend)-tether*excursion
        change = spsolve(system.tocsr(), force, permc_spec="MMD_AT_PLUS_A").reshape(x.shape[:2])
        x = x+n*(cap*np.tanh(change/cap))[..., None]
        x[fixed] = anchor[fixed]
    result = x[::scale, ::scale].copy()
    if free is None:
        result[[0, -1]] = seed[[0, -1]]
    else:
        result[~free] = seed[~free]
    if not np.isfinite(result).all():
        raise ArithmeticError("Non-finite registration")
    return result
