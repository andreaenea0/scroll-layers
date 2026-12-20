"""Follow the radial CT signal in a fixed chart through measured XYZ points.

These functions estimate the geometry of a draft. Always check native CT
support and attachment to the landmarks before exporting a surface.
"""
import numpy as np
from scipy import ndimage as ndi, sparse
from scipy.sparse.linalg import spsolve

from ._offset import _stencils
from ._profiles import SCALE, SIDE, sample_stack


def _whiten(raw):
    """Suppress the regional baseline while preserving signed fluctuations."""
    def radial(x, width):
        return ndi.gaussian_filter1d(x, width, axis=-1, mode="nearest", truncate=3.)

    def smooth(x):
        return ndi.gaussian_filter(x.astype("f"), (.85, .85, .71), mode="nearest", truncate=3.)

    support = smooth(raw > 0)
    data = smooth(raw)
    mean = radial(data, 5.)/np.maximum(.05, radial(support, 5.))
    x = (data-support*mean)*np.clip((support-.67)/.28, 0., 1.)
    x /= np.sqrt(20.+radial(x*x, 6.))
    return np.clip(x, -2.5, 2.5), support


def _motion(x, valid):
    """Estimate depth increments in the first tangential direction.

    Each entry describes one dense step. The 21 tested initial depths are
    separated by two radial samples. Matching uses a 21-sample window at
    every depth. Neither dark nor bright peaks have a prescribed meaning.
    """
    a = x[:-1, ::SCALE].copy()
    b = x[1:, ::SCALE].copy()
    m = valid[:-1, ::SCALE]*valid[1:, ::SCALE]
    z = np.arange(SIDE-20, SIDE+21, 2)

    def average(data):
        filtered = ndi.uniform_filter1d(data, 21, axis=-1, mode="nearest")
        return filtered[..., z-2]

    strength = average(m[..., 2:-2])
    scores = []
    end = a.shape[-1]-2
    for d in range(-4, 5):
        h = d//2
        left = a[..., 2-h:end-h]
        right = b[..., 2+d-h:end+d-h]
        energy = average(left*left+right*right)
        cross = 2*average(left*right)
        if d % 2:
            # Odd shifts have two possible half-sample centers. Include
            # both so flipping the normal cannot change the matching rule.
            left = a[..., 1-h:end-1-h]
            right = b[..., 1+d-h:end-1+d-h]
            energy = .5*(energy+average(left*left+right*right))
            cross = .5*(cross+2*average(left*right))
        score = cross/(energy+.12)
        scores.append(ndi.gaussian_filter1d(score, .99, axis=0, mode="nearest"))
    similarity = np.stack(scores, -1)
    peak = similarity.max(-1)
    shifts = np.arange(-4, 5, dtype="f")
    score = similarity-.0025*shifts**2
    j = score.argmax(-1)

    def at(index):
        return np.take_along_axis(score, index[..., None], axis=-1)[..., 0]

    center = at(j)
    left = at(np.maximum(j-1, 0))
    right = at(np.minimum(j+1, len(shifts)-1))
    other = np.abs(shifts-shifts[j][..., None]) >= 2
    alternative = np.max(np.where(other, similarity, -2), axis=-1)
    denom = np.maximum(2*center-left-right, 1.e-6)
    delta = np.clip(.5*(right-left)/denom, -.5, .5)
    velocity = shifts[j]+delta*((j > 0) & (j < 8))

    # Favor a unique peak with enough measured CT behind it.
    weight = (np.clip((peak-.12)/.65, 0., 1.) *
              (.25+.75*np.clip((peak-alternative)/.30, 0., 1.)) *
              np.clip((strength-.45)/.45, 0., 1.))
    weight = ndi.gaussian_filter(weight, (1.05, .34, .65), mode="nearest")
    confidence = ndi.gaussian_filter(weight, (.8, .29, .45), mode="nearest")
    velocity = ndi.gaussian_filter(velocity*weight, (.8, .29, .45), mode="nearest")
    return velocity/np.maximum(confidence, .075), confidence


def _compose(flow, w, step, depth):
    """Integrate both directions by midpoint steps between adjacent mesh nodes."""
    if (flow.shape != w.shape or flow.ndim != 3 or flow.shape[2] != 21 or
            flow.shape[:2] != ((depth.shape[0]-1)*SCALE, depth.shape[1])):
        raise ValueError("Surface edges and flow samples disagree")

    def sample(field, p):
        u = np.clip(p/step*.5+10., 0., 20.)
        k = np.minimum(u.astype(int), 19)
        i, j = np.indices(k.shape)
        a, b = field[i, j, k], field[i, j, k+1]
        return a+(u-k)*(b-a)

    def walk(first, sign):
        u = first.copy()
        q = 0.
        for i in range(SCALE):
            sl = slice(i if sign == 1 else SCALE-1-i, None, SCALE)
            mid = u+sign*.5*step*sample(flow[sl], u)
            u += sign*step*sample(flow[sl], mid)
            q += sample(w[sl], mid)
        return sign*(u-first), q/SCALE

    a, qa = walk(depth[:-1], 1)
    b, qb = walk(depth[1:], -1)
    return .5*(a+b), .5*(qa+qb)/(1.+((a-b)/4.)**2)


def _edges(inputs, step, depth):
    """Match the exact row-major edge order of _offset._stencils."""
    (dy, wy), (dx, wx) = (_compose(*flow, step, h) for flow, h in zip(inputs, (depth, depth.T)))
    # Column transport used a transposed chart. Restore the original order
    # before flattening and combining with the row edges.
    return np.r_[dy.ravel(), dx.T.ravel()], np.r_[wy.ravel(), wx.T.ravel()]


def _solve(inputs, fixed, step):
    """Robust iterated least squares with bending and fixed landmark depths."""
    if step == 2:
        bend, tether, turns, cap, adjust = 4., .004, 4, 7., 1.
    else:
        bend, tether, turns, cap, adjust = 2.8, .001, 5, 9., 1.32
    src, dst, edge, _, penalty, _ = _stencils(fixed.shape)
    h = np.zeros(fixed.shape)
    anchor = np.full(h.size, tether)
    anchor[fixed.ravel()] = 1.e3
    for _ in range(turns):
        delta, strength = _edges(inputs, step, h)
        desired = delta*adjust
        residual = edge@h.ravel()-desired
        weight = strength/np.sqrt(1.+(residual/6.)**2)
        lhs = edge.T@sparse.diags(weight)@edge+bend*penalty+sparse.diags(anchor)
        rhs = edge.T@(weight*desired)
        fit = spsolve(lhs.tocsr(), rhs, permc_spec="MMD_AT_PLUS_A").reshape(h.shape)
        h += cap*np.tanh((fit-h)/cap)
        h = np.clip(h, -20*step, 20*step)
        h[fixed] = 0.
    if not np.isfinite(h).all():
        raise ArithmeticError("Inconsistent transport field")

    # Score the unsatisfied edge constraints and unreliable CT measurements.
    # This is an ordering for inspection. It has no probability interpretation.
    error = np.abs(edge@h.ravel()-desired)
    cost = np.minimum(error, 10.)+4.*np.maximum(0., 1.-strength)
    risk = np.bincount(np.r_[src, dst], weights=np.tile(cost, 2))
    degree = np.bincount(np.r_[src, dst])
    return h, (risk/degree).reshape(h.shape)


def _gain(prior, step):
    if step == 1:
        return 1.38
    # Larger chord shortening suggests more curvature between landmarks.
    # Include endpoints even on charts smaller than twelve grid pitches.
    rows, cols = (np.r_[np.arange(0, length-1, 12), length-1] for length in prior.shape[:2])
    nodes = prior[np.ix_(rows, cols)]
    steps = np.r_[(np.linalg.norm(np.diff(nodes, axis=0), axis=2)/np.diff(rows)[:, None]).ravel(),
                  (np.linalg.norm(np.diff(nodes, axis=1), axis=2)/np.diff(cols)[None, :]).ravel()]
    return float(np.clip(.5+(19.4-np.percentile(steps, 10))*1.5, .5, 1.3))


def _depth(raw, prior, fixed, step):
    shape = tuple((size-1)*SCALE+1 for size in fixed.shape)
    if (step not in (1, 2) or raw.dtype != np.uint8 or raw.shape != shape+(2*SIDE+1,) or
            prior.shape != fixed.shape+(3,) or fixed.dtype.kind != "b" or not fixed.any()):
        raise ValueError("Expected uint8 normal stack, native grid and fixed vertices")
    x, valid = _whiten(raw)
    inputs = [_motion(x, valid), _motion(x.swapaxes(0, 1), valid.swapaxes(0, 1))]
    h, risk = _solve(inputs, fixed, step)
    gain = _gain(prior, step)
    return gain*h, risk, gain


def proposal(scan, lattice, voxel_um):
    """Estimate a full working grid. This includes unscreened vertices."""
    raw, prior, n, fixed, step, info = sample_stack(scan, lattice, voxel_um)
    h, risk, gain = _depth(raw, prior, fixed, step)
    grid = (prior+h[..., None]*n).astype("<f4")
    if not np.array_equal(grid[fixed], lattice.xyz.reshape(-1, 3).astype("<f4")):
        raise ArithmeticError("Moved fixed position")
    sampling = dict(step=step, gain=gain, windows=info)
    return grid, prior.astype("<f4"), risk.astype("<f4"), fixed, sampling
