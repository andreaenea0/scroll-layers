"""An optional higher-precision mask based on the CT texture of whole faces.

This is a post-fit filter. It never adds a face and never moves a point.
The full-resolution scan supplies the texture. No model or target mesh enters
this calculation. The score is a relative risk index, not a probability.
"""

import numpy as np
from scipy import ndimage as ndi

from . import _kernels
from ._geometry import quadrilaterals, unit
from .trace import DEFAULT_LIMIT, Trace


FIBER_LIMIT = 9.


def _contrast(volume, grid, valid):
    """Average 15 probes per quad, each spanning 33 normal offsets."""
    keep = quadrilaterals(valid)
    out = np.zeros(keep.shape, dtype=np.float32)
    rows, cols = np.nonzero(keep)
    if not len(rows):
        return out
    # Uniform centers of a 5 x 3 subdivision in local bilinear coordinates.
    i, j = np.meshgrid((.1, .3, .5, .7, .9), (1./6, .5, 5./6))
    i, j = i.reshape(1, -1, 1), j.reshape(1, -1, 1)
    offsets = np.arange(-16., 17., dtype=np.float32)

    def smooth(signal, width):
        w = np.exp(-.5*(offsets/width)**2)
        return signal @ (w/w.sum())

    # Bound temporary storage even if called on a wide patch.
    for start in range(0, len(rows), 768):
        r, c = rows[start:start+768], cols[start:start+768]
        a = grid[r, c][:, None]
        u = grid[r, c+1][:, None]-a
        v = grid[r+1, c][:, None]-a
        twist = grid[r+1, c+1][:, None]-a-u-v
        p = a+u*j+v*i+twist*i*j
        n = unit(np.cross(v+twist*j, u+twist*i))
        h = unit(np.cross(n, [0., 0., 1.]))
        w = unit(np.cross(n, h))
        probes = _kernels.profiles(volume, p, n, h, w, 16)
        brightness = probes[0].mean(1)
        h1, v1, h2, v2, a1, b1, a2, b2 = probes[1:9].clip(0., 42.)
        fiber = ((v1-h1)*.35 + (v2-h2)*.23 + (b1-a1)*.192 + (b2-a2)*.4).mean(1)
        # Peaks on the sheet center are more useful than absolute brightness.
        ridge = smooth(brightness, .8)-smooth(brightness, 5.)
        anisotropy = smooth(fiber, 1.8)-smooth(fiber, 7.5)
        out[r, c] = anisotropy+.09*ridge
    return out


def _vertices(faces):
    shape = (faces.shape[0]+1, faces.shape[1]+1)
    result = np.zeros(shape, dtype=np.float32)
    for row in (0, 1):
        for col in (0, 1):
            result[row:row+faces.shape[0], col:col+faces.shape[1]] += faces
    return result


def _risk(disagreement, support, contrast):
    def neighborhood(faces):
        return ndi.gaussian_filter(_vertices(faces), (1.7, 4.8), mode="nearest")

    weight = neighborhood(support.astype(np.float32))
    evidence = neighborhood(contrast*support)/np.maximum(.001, weight)
    local = ndi.gaussian_filter(disagreement, (1.3, 4.), mode="nearest")
    broad = ndi.gaussian_filter(disagreement, (2., 10.), mode="nearest")
    base = disagreement+.3*(local-disagreement).clip(-3., 4.)
    base += .16*(broad-disagreement).clip(-5., 5.)
    return base-3.5*evidence.clip(-.7, 2.4)


def _attached(candidate):
    cells, count = ndi.label(quadrilaterals(candidate))
    take = np.zeros(count+1, dtype=bool)
    take[cells[0]] = True
    take[0] = False
    valid = _vertices(take[cells]) > 0
    valid[0] = candidate[0]
    return valid


def filter_fibers(volume, patch, *, origin=(0., 0., 0.)):
    """Keep the texture-supported part of a default single-step Trace.

    Use the same uint8 CT block and XYZ origin as in trace(). Horizontal fiber
    contrast is a prior for these scans. Reoriented volumes and the opposite
    papyrus face may have different texture and need independent validation.
    """
    image = np.asarray(volume)
    origin = np.asarray(origin, dtype=float)
    if image.ndim != 3 or image.dtype != np.uint8 or min(image.shape) < 2:
        raise ValueError("Expected a ZYX block of uint8 CT")
    if origin.shape != (3,) or not np.isfinite(origin).all():
        raise ValueError("Expected a finite XYZ block origin")
    if (patch.limit != DEFAULT_LIMIT or patch.xyz.shape != (13, 37, 3)
            or patch.valid.shape != (13, 37) or patch.disagreement.shape != (13, 37)):
        raise ValueError("Apply the fiber filter to a default single-step trace")
    grid = patch.xyz-origin
    clicks = grid[0, ::6]
    if not np.isfinite(clicks).all() or (clicks < 0.).any() or (clicks > np.array(image.shape[::-1])-1).any():
        raise ValueError("Seed points outside the CT block")
    contrast = _contrast(np.ascontiguousarray(image), grid, patch.valid)
    risk = _risk(patch.disagreement, patch.faces, contrast)
    supported = patch.valid & (risk <= FIBER_LIMIT)
    supported[0] = patch.valid[0]
    valid = _attached(supported)
    return Trace(np.where(valid[..., None], patch.xyz, -1.), valid, risk, FIBER_LIMIT)
