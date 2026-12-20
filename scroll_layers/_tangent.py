"""Measure sheet slopes and radial appearance around a provisional fill."""
import numpy as np
from scipy import ndimage as ndi, sparse
from scipy.sparse.linalg import spsolve

from ._offset import _stencils
from ._profiles import SCALE, SIDE
from .transport import _edges


def _tensor(raw):
    """Dominant direction of paired CT gradients along both chart axes.

    Consecutive profiles are about four voxels apart. At each candidate
    depth measure the tangent and radial derivatives across the pair and
    estimate a normal from their smoothed 2 x 2 second moment matrix.
    """
    y = raw[..., SIDE-26:SIDE+27].astype("f")
    size = (.86, .86, 1.5)
    support = ndi.gaussian_filter((y > 0).astype("f"), size, mode="nearest", truncate=3.)
    data = ndi.gaussian_filter(y, size, mode="nearest", truncate=3.)/np.maximum(support, .1)
    radial = np.gradient(data, axis=2)
    result = []
    for axis in (0, 1):
        a, b, observed = (v.swapaxes(0, axis) for v in (data, radial, support))
        v = .5*(b[:-1]+b[1:])
        u = a[1:]-a[:-1]
        q = np.clip((observed[1:]*observed[:-1]-.5)*2.1, 0., 1.)

        def average(product):
            # Keep one dense direction. The orthogonal direction is only
            # needed at mesh lines. Sample depths -20, -18, ... 18, 20.
            field = ndi.gaussian_filter1d(product*q, 1., axis=1, mode="nearest", truncate=3.)
            return ndi.gaussian_filter(field[:, ::SCALE], (1., 0., 6.), mode="nearest",
                                       truncate=3.)[:, :, 6:-5:2]

        aa, ab, bb = average(v*v), average(u*v), average(u*u)
        diff = aa-bb/16.
        component = .5*(diff+np.sqrt(diff**2+4.*(ab/4.)**2))
        slope = -ab/(1.5+component)
        residual = (bb-ab*ab/(aa+.2))/(aa*4.+.5)
        strength = aa/(aa+8.)*(.25+.75*np.clip(1.-residual, 0., 1.))
        result.append((np.clip(slope, -4., 4.), strength))
    return result


def _appearance(raw, gap):
    """Compare local normal profiles to the observed collar at zero depth."""
    size = (1.2, 1.2, .8)
    data = ndi.gaussian_filter(raw.astype("f"), size, mode="nearest")[::SCALE, ::SCALE]
    seen = ndi.gaussian_filter((raw > 0).astype("f"), size, mode="nearest")[::SCALE, ::SCALE]
    data = data/np.maximum(seen, .18)
    depth = np.arange(SIDE-18, SIDE+19)
    window = np.arange(-6, 7)
    index = depth[:, None]+window[None, :]
    profiles = data[..., index]
    w = np.exp(-.6*(window/6.)**2)
    w /= w.sum()
    center = np.sum(profiles*w, axis=-1, keepdims=True)
    profiles = (profiles-center)*np.sqrt(w)
    power = np.sum(profiles**2, axis=-1)
    profiles /= np.sqrt(20.+power)[..., None]
    valid = np.clip((np.sum(seen[..., index]*w, axis=-1)-.65)/.3, 0., 1.)
    profiles *= valid[..., None]
    template = profiles[~gap, 18, :].mean(0)
    strength = float(np.linalg.norm(template))
    direction = template/max(strength, .15)
    return np.sum(direction*profiles, axis=-1)*min(1., strength/.38)


def _depth_target(score, h, gap):
    """A local expectation, debiased where the trace is known."""
    z = np.arange(-18, 19)
    weights = np.exp(6.*score-.5*((z-h[..., None])/2.4)**2)
    target = np.sum(weights*z, axis=-1)/np.sum(weights, axis=-1)
    offset = ndi.gaussian_filter(np.where(gap, 0., target-h), 3.)
    count = ndi.gaussian_filter((~gap).astype(float), 3.)
    return target-offset/np.maximum(.05, count)


def correction(raw, gap, p, n):
    """Return signed adjustments in voxels. All observed depths stay zero."""
    flows = _tensor(raw)
    score = _appearance(raw, gap)
    _, _, gradient, second, penalty, middle = _stencils(gap.shape)
    idx = np.flatnonzero(gap.ravel())
    curvature = np.einsum("ij,ij->i", second@p.reshape(-1, 3), n.reshape(-1, 3)[middle])
    eye = sparse.eye(len(idx))
    bend = .5*penalty[idx, :][:, idx]+.005*eye
    force = .5*.8*(second.T@curvature)[idx]
    edge = gradient[:, idx]
    h = np.zeros(gap.shape)
    for i in range(7):
        delta, strength = _edges(flows, 1., h)
        desired = delta*.95
        weight = strength/np.sqrt(1.+((edge@h[gap]-desired)/5.)**2)
        lhs = edge.T@sparse.diags(weight)@edge+bend
        rhs = edge.T@(desired*weight)-force
        if i:
            lhs += .18*eye
            rhs += .18*_depth_target(score, h, gap)[gap]
        x = spsolve(lhs.tocsc(), rhs)
        h[gap] += 10.*np.tanh((x-h[gap])/10.)
        h = np.clip(h, -14., 14.)
    if not np.isfinite(h).all():
        raise ArithmeticError("Nonfinite signed adjustment")
    return h
