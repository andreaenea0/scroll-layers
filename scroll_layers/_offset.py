"""Coupled normal-offset search and subvoxel profile alignment."""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from . import _kernels
from ._geometry import blur, dot, normal, sample, spatial, unit


@dataclass(frozen=True)
class Fit:
    stiffness: float
    transport: float
    tether: float
    ridge: float
    fiber: float
    anchor: float = .36
    scale: float = 1.
    clip: float = 18.
    high_pass: float = .20


BALANCED = Fit(14., .83, .33, 1., 2.7, scale=.8, clip=23., high_pass=.28)
TEXTURE = Fit(18., 1., .65, .45, 4.)
LOOSE = Fit(18., .63, .28, .8, 3., anchor=.13)
FITS = (BALANCED, TEXTURE, LOOSE, BALANCED, TEXTURE, BALANCED)


def _texture(stack, fit):
    # The recto often has stronger variation across the horizontal fibers
    # than along them. Use the same signed contrast at two physical scales.
    p, h1, v1, h2, v2, a1, b1, a2, b2, h, v = stack

    def cap(x):
        return np.minimum(x, 45.)

    d1 = cap(v1)-cap(h1)
    d2 = cap(v2)-cap(h2)
    c1 = cap(b1*1.6)-cap(a1*1.6)
    c2 = cap(b2*1.5)-cap(a2*1.5)
    texture = blur(.35*d1+.23*d2+.12*c1+.30*c2, 1.1, 2)
    fiber = texture-.65*blur(texture, 5., 2)
    intensity = blur((.50*p+.25*h+.25*v).clip(55., 150.), 1., 2)
    ridge = intensity-blur(intensity, 4., 2)
    signal = fit.ridge*ridge + fit.fiber*fiber + .15*np.clip(intensity-106., -28., 27.)
    signal = spatial(signal, fit.scale)
    local = signal-blur(signal, 6., 2)*fit.high_pass
    return fit.clip*np.tanh(local/fit.clip)


def _transport(profiles, fit):
    """Estimate tilt from brightness constancy on each neighboring pair."""
    image = blur(spatial(profiles, .55), 1.25, 2)
    gradient = np.gradient(image, axis=2)
    slope, stiffness = [], []
    for axis in (0, 1):
        # The last row/column along this axis is padding. The native solver
        # only visits actual lattice edges and never wraps around.
        g = (np.roll(gradient, -1, axis=axis)+gradient)*.5
        diff = image-np.roll(image, -1, axis=axis)
        w = 1./(1.+diff**2*.0012+g**2*.0015)
        strength = blur(g**2*w, 4., 2)
        shift = blur(g*diff*w, 4., 2)/(strength+3.)
        conf = strength/(strength+8.)
        slope.append(shift.clip(-2.2, 2.2)*conf)
        stiffness.append(.30+.7*conf)
    return fit.stiffness*fit.transport*np.stack(slope), fit.stiffness*np.stack(stiffness)


def correct(volume, xyz, fit, radius=28):
    """Fit one offset label per point along the current local normal."""
    n = normal(xyz, 1.5)
    h = unit(np.cross(n, [0., 0., 1.]))
    v = unit(np.cross(n, h))
    profiles = _kernels.profiles(volume, xyz, n, h, v, radius)
    slope, stiffness = _transport(profiles[0], fit)
    offsets = np.arange(-radius, radius+1, dtype=np.float32)
    k = np.abs(offsets)
    energy = (np.sqrt(k*k+4.)-2.)*(fit.tether+.012*k) - _texture(profiles, fit)
    start = np.exp(-np.arange(len(xyz))/7.)
    energy += start[:, None, None]*(fit.anchor*offsets*offsets)[None, None]
    energy[0, ::15] += 4.*offsets*offsets
    cost = _kernels.propagate(energy, slope, stiffness, 4, 3)
    cost -= cost.min(2, keepdims=True)

    # Read a local mean around the best offset. A second mode several
    # voxels away may be a different physical sheet.
    best = cost.argmin(-1)
    local = np.abs(np.arange(len(offsets))-best[..., None]) <= 2
    weights = np.exp(-cost/3.)*local
    weights /= weights.sum(2, keepdims=True)
    label = weights @ offsets
    result = xyz+label[..., None]*n
    result += n*dot(spatial(result, .67)-result, n)[..., None]
    result[0, ::15] = xyz[0, ::15]
    return result


@lru_cache(maxsize=4)
def _stencils(shape):
    nodes = np.arange(np.prod(shape)).reshape(shape)
    src = np.r_[nodes[:-1].ravel(), nodes[:, :-1].ravel()]
    dst = np.r_[nodes[1:].ravel(), nodes[:, 1:].ravel()]
    triples = np.vstack([
        np.column_stack([a[:-2].ravel(), a[1:-1].ravel(), a[2:].ravel()])
        for a in (nodes, nodes.T)
    ])

    def matrix(indices, coefficients):
        count, width = indices.shape
        data = np.tile(coefficients, count)
        ptr = np.arange(0, width*count+1, width)
        return sparse.csr_matrix((data, indices.ravel(), ptr), shape=(count, nodes.size))

    first = matrix(np.column_stack([src, dst]), [-1., 1.])
    second = matrix(triples, [1., -2., 1.])
    return src, dst, first, second, second.T @ second, triples[:, 1]


def relax(volume, xyz):
    """Align the fused profiles while penalizing changes in sheet curvature.

    A single linearized least-squares solve transports the local estimates
    over both axes. Displacements are limited to 2.4 voxels.
    """
    shape = xyz.shape[:2]
    src, dst, edges, curvature, penalty, middle = _stencils(shape)
    n = normal(xyz, 1.35)
    offsets = np.arange(-14., 15., dtype=np.float32)
    points = xyz[:, :, None]+n[:, :, None]*offsets[None, None, :, None]
    image = sample(volume, points.astype(np.float32))
    profiles = blur(spatial(image, .4), .85, 2).reshape(-1, len(offsets))
    a, b = profiles[src], profiles[dst]
    grad = (b[:, 2:]+a[:, 2:]-a[:, :-2]-b[:, :-2])*.25
    diff = a[:, 1:-1]-b[:, 1:-1]
    weight = np.exp(-.5*(offsets[1:-1].astype(float)/5.)**2)
    weight = weight/weight.sum()/(1.+.5*(grad**2+diff**2)/625.)
    contrast = (grad**2*weight).sum(1)
    delta = ((grad*diff*weight).sum(1)/(contrast+3.)).clip(-2.2, 2.2)
    strength = contrast/(contrast+12.)
    bend = dot(curvature @ xyz.reshape(-1, 3), n.reshape(-1, 3)[middle])
    anchor = np.zeros(shape)
    anchor[0] = 1.
    lhs = (edges.T @ sparse.diags(strength) @ edges + penalty*1.5
           + sparse.diags(anchor.ravel()+.005))
    rhs = edges.T @ (strength*delta) - 1.5*.55*(curvature.T @ bend)
    move = spsolve(lhs.tocsr(), rhs, permc_spec="MMD_AT_PLUS_A").reshape(shape)
    adjusted = xyz+n*move.clip(-2.4, 2.4)[..., None]
    adjusted[0, ::15] = xyz[0, ::15]
    return adjusted
