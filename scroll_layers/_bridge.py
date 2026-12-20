"""Bidirectional continuation between two curves in native XYZ voxels.

The numerical lattice has four-voxel pitch. All operations in this module
are local to a single cropped CT window. There is no mesh reader here.
"""

import numpy as np
from scipy import ndimage as ndi

from . import _kernels
from ._front import FRONTS
from ._geometry import blur, dot, normal, orthogonal, spatial, tangent, unit
from ._offset import BALANCED, _texture, _transport, relax
from .trace import _evidence


def _walk(image, guide, front):
    """Advance with CT steering and capped corrections to in-plane drift."""
    x = guide[0].copy()
    v = orthogonal(blur(unit(guide[1]-guide[0]), 2.2), tangent(x, 2.4))
    points = [x]
    for i, target in enumerate(guide[1:]):
        t = tangent(x, 2.5)
        v = orthogonal(v, t)
        n = unit(np.cross(v, t))
        turn = front.turn(image, x, v, n)[:, None]
        # The first heading comes from interpolation. Give the first
        # several measurements from the CT more influence on it.
        theta = np.clip(turn*(1.+.5*np.exp(-i*.5)), -.6, .6)
        next_v = v*np.cos(theta)+n*np.sin(theta)
        advance = 4.*next_v
        error = target-x
        along = blur(dot(error-advance, v), 1.5)
        advance += np.clip(along*.8, -.25, .25)[:, None]*v
        across = blur(dot(error-advance, t), 1.5)
        advance += np.clip(across*.5, -.35, .35)[:, None]*t
        x = x+advance
        bias = blur(x, front.curve_scale)-x
        x += front.tension*np.clip(dot(bias, n), -2., 2.)[:, None]*n
        steering = (1.-front.relax)*v+front.relax*next_v
        v = orthogonal(blur(steering, 1.05), tangent(x, 2.5))
        points.append(x)
    return np.stack(points)


def _paths(image, guide):
    n = normal(guide, 1.5)

    def displacement(path):
        # Intersection of the guide normal with the local tangent plane
        # of the measured path. Limit amplification at shallow angles.
        m = normal(path, 1.45)
        return dot(path-guide, m)/np.maximum(.65, dot(n, m))

    offsets = []
    for arm in (0, 3, 5):
        front = FRONTS[arm]
        down = _walk(image, guide, front)
        up = _walk(image, guide[::-1], front)[::-1]
        offsets.append([displacement(down), displacement(up)])
    offsets = np.asarray(offsets)
    f, b = np.median(offsets, axis=0)
    w = np.linspace(0., 1., len(guide))[:, None]
    fused = guide+((1.-w)*f+w*b)[..., None]*n
    spread = np.max(abs(offsets-np.stack((f, b))[None]), axis=0)
    disagreement = (1.-w)*spread[0]+w*spread[1]
    return guide+f[..., None]*n, guide+b[..., None]*n, fused, disagreement


def _align(image, guide, fused):
    """Jointly select normal offsets, with fixed curves on both ends."""
    n = normal(fused, 1.6)
    h = unit(np.cross(n, [0., 0., 1.]))
    v = unit(np.cross(n, h))
    stack = _kernels.profiles(image, fused, n, h, v, 24)
    slope, stiffness = _transport(stack[0], BALANCED)
    offsets = np.arange(-24., 25., dtype=np.float32)
    cost = .09*(np.sqrt(offsets**2+4.)-2.) - _texture(stack, BALANCED)
    del stack
    row = np.arange(len(guide), dtype=np.float32)
    edge = np.minimum(row, row[::-1])
    cost += np.exp(-edge/3.)[:, None, None]*.25*offsets[None, None, :]**2
    cost[[0, -1]] += 30.*offsets**2
    energy = _kernels.propagate(cost, slope*1.6, stiffness*1.6, 6, 3)
    del cost, slope, stiffness
    energy -= energy.min(axis=2, keepdims=True)
    near = abs(np.arange(len(offsets))-energy.argmin(axis=2)[..., None]) <= 2
    weights = np.exp(-energy/3.)*near
    weights /= weights.sum(axis=2, keepdims=True)
    result = fused+(weights @ offsets)[..., None]*n
    result += n*dot(spatial(result, .67)-result, n)[..., None]
    result[[0, -1]] = guide[[0, -1]]
    for _ in range(3):
        result = relax(image, result)
        result[[0, -1]] = guide[[0, -1]]
    return result


def _weight(image, grid, separation):
    """Estimate the strength of the profile fit for one gap.

    Use the supplied end curves to estimate how much the fitted texture
    resembles the chosen side of the sheet. Use the disagreement between
    opposed walks to estimate the need for a second fit.
    """
    n = normal(grid, .5)
    h = unit(np.cross(n, [0., 0., 1.]))
    v = unit(np.cross(n, h))
    probes = _kernels.profiles(image, grid, n, h, v, 20)
    end_response = float(_texture(probes, BALANCED)[[0, -1], :, 20].mean())
    distance = float(np.median(separation))
    return float(np.clip(.22*(end_response-1.)+.11*(distance-4.), 0., 1.))


def bridge(image, guide, *, fit="full"):
    """Return all four stages, local evidence and a diagnostic on a pitch-20 grid."""
    f, b, fused, spread = _paths(image, guide)
    thin = np.s_[::5, ::5]
    extent = np.linalg.norm(f[thin]-b[thin], axis=2)
    if fit in ("auto", "register"):
        weight = _weight(image, guide[thin], extent)
    elif fit in ("full", "none"):
        weight = float(fit == "full")
    else:
        raise ValueError("Choose fit from full, auto, register and none")
    grid = fused[thin]
    if weight:
        corrected = _align(image, guide, fused)[thin]
        grid = corrected if weight == 1. else grid+weight*(corrected-grid)
    if fit == "register":
        from ._registration import register
        grid = register(image, grid)
    if not np.isfinite(grid).all():
        raise ArithmeticError("Non-finite CT result")
    # Large corrections to a fused prediction, or competing fronts which
    # reach different depths, deserve inspection. The score is a heuristic.
    distance = np.linalg.norm(grid-fused[thin], axis=2)
    score = distance+.12*extent.clip(0., 25.)+.3*spread[thin].clip(0., 12.)
    risk = ndi.gaussian_filter(score, (1.7, 1.7), mode="nearest")
    if fit == "register":
        from .review import priority
        risk = priority(grid, guide[thin], f[thin], b[thin], risk)
    support = _evidence(image, grid)
    support[-2] &= support[-1]
    stages = {"spline": guide[thin], "forward": f[thin], "backward": b[thin],
              "fused": fused[thin], "solution": grid}
    return stages, support, risk, weight
