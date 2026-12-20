"""Two ways to advance a sampled curve across grayscale CT.

The first four fronts measure optical disagreement on parallel chords.
The last two measure the dominant local gradient in the advance/normal
plane. This gives independent evidence when a broad gap or nearby sheet
can attract the whole curve.
"""
from dataclasses import dataclass

import numpy as np

from . import _kernels
from ._geometry import blur, dot, initial_line, orthogonal, sample, tangent, unit


@dataclass(frozen=True)
class Chord:
    width: float
    depth: float
    radius: int
    half_length: float
    contrast: float
    temperature: float
    tension: float
    derivative: float = .25
    gain: float = 1.
    penalty: float = .015
    smoothing: float = .5
    relax: float = .86
    curve_scale: float = 1.3

    def turn(self, volume, p, v, n):
        # The chord midpoint lies halfway through the next 4-voxel step.
        angles = np.linspace(-.6, .6, 13, dtype=np.float32)
        d = np.arange(-self.radius, self.radius+1, dtype=np.float32)
        weight = np.exp(-.5*(d/self.depth)**2)
        loss = _kernels.chords(
            volume, p+2.*v, n, v, np.cos(angles), np.sin(angles),
            weight/weight.sum(), self.half_length, 1./self.contrast**2,
            self.smoothing, self.derivative,
        )
        cost = blur(loss, self.width/4.) + self.penalty*angles[None, :]**2
        w = np.exp((cost.min(1, keepdims=True)-cost)/self.temperature)
        theta = (w @ angles)/w.sum(1)
        return np.clip(self.gain*theta, -.54, .54)


@dataclass(frozen=True)
class Tensor:
    width: float
    depth: float
    saturation: float
    kernel: float
    tension: float
    relax: float
    ridge: float = 0.
    curve_scale: float = 1.2

    def turn(self, volume, p, v, n):
        d = np.arange(-13., 14.)
        x = np.arange(-4., 10., 2.)
        xyz = (p[:, None, None] + v[:, None, None]*x[None, :, None, None]
               + n[:, None, None]*d[None, None, :, None])
        image = blur(blur(sample(volume, xyz), self.kernel, 2), .6, 1)
        normal_grad = (image[:, 1:-1, 2:] - image[:, 1:-1, :-2])*.5
        forward_grad = (image[:, 2:, 1:-1] - image[:, :-2, 1:-1])*.25
        weight = (np.exp(-.5*(d[1:-1]/self.depth)**2)
                  * np.exp(-.5*((x[1:-1]-2.)[:, None]/3.5)**2))
        w = (weight/weight.sum()).astype(np.float32)
        w = w/(1.+self.saturation*(normal_grad**2+forward_grad**2)/400.)
        products = (normal_grad**2, normal_grad*forward_grad, forward_grad**2)
        structure = np.stack([(m*w).sum((1, 2)) for m in products], axis=1)
        nn, nf, ff = blur(structure, self.width/4.).T
        theta = np.clip(.5*np.arctan2(-2.*nf, nn-ff+1.5), -.52, .52)
        if self.ridge:
            # One tensor front has a weak brightness prior so that featureless
            # interiors and sharp air interfaces affect the two differently.
            a = blur(image[:, 4], self.width/4.)
            shift = d[8:21]-1.
            u = a[:, 8:21]-.26*shift**2
            weights = np.exp((u-u.max(1, keepdims=True))/6.)
            h = (weights*shift).sum(1)/weights.sum(1)
            theta = theta + self.ridge*np.clip(h-4.*theta, -1.7, 1.7)/4.
        return theta


# Fixed settings, in voxel units, independent of scroll and coordinates.
FRONTS = (
    Chord(21., 10., 15, 4., 15., .013, .07),
    Chord(15., 8., 13, 3., 18., .005, .10, derivative=.75, gain=1.15),
    Chord(26., 8., 13, 3.5, 20., .021, .05, derivative=.55, gain=1.4, smoothing=.3),
    Chord(23., 8., 14, 3., 28., .008, .05, derivative=.35, gain=1.2, penalty=.05),
    Tensor(17., 12., .6, 1.1, .12, .60, ridge=.04),
    Tensor(23., 7., 1.8, .8, .05, .86),
)


def _redistribute(curve):
    arc = np.r_[0., np.linalg.norm(np.diff(curve, axis=0), axis=1).cumsum()]
    center = np.linspace(0., arc[-1], len(arc))
    span = 4.*(len(arc)-1)
    target = center+(4.*np.arange(len(arc))-center+(arc[-1]-span)*.5)*.11
    s = arc+np.clip((target-arc)*.28, -.75, .75)
    return np.stack([np.interp(s, arc, x) for x in curve.T], axis=1)


def march(volume, seed, advance, front, steps=60):
    """Advance the whole curve, controlling lateral drift at each step."""
    p, v = initial_line(seed, advance)
    rows = [p]
    for _ in range(steps):
        t = tangent(p, 2.6)
        v = orthogonal(v, t)
        n = unit(np.cross(v, t))
        theta = front.turn(volume, p, v, n)[:, None]
        new_v = v*np.cos(theta) + n*np.sin(theta)
        q = p+4.*new_v
        # Apply tension only along the current normal. In-plane smoothing
        # would steadily shorten the moving edge.
        bias = blur(q, front.curve_scale)-q
        q += front.tension*np.clip(dot(bias, n), -2., 2.)[:, None]*n
        q = _redistribute(q)
        steering = (1.-front.relax)*v+front.relax*new_v
        v = orthogonal(blur(steering, .95), tangent(q, 2.6))
        rows.append(q)
        p = q
    return np.stack(rows)
