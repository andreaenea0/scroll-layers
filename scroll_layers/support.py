"""An explicit observation mask for scans whose real values include zero.

Only use this entry point when the source provides missing-data information
independent of intensity. The usual trace() is conservative for masked S3
volumes whose fill and unobserved background are both encoded as zero.
"""

import numpy as np
from scipy import ndimage as ndi

from ._agreement import solve
from ._geometry import connected, export_grid, normal, quadrilaterals, sample
from .trace import DEFAULT_LIMIT, Trace, _cell_support, _observed, validate


def _support(volume, observed, xyz):
    n = normal(xyz, .6)
    points = xyz[:, :, None]+np.arange(-7., 8.)[None, None, :, None]*n[:, :, None]
    available = _observed(observed, points).all(axis=2)
    profiles = sample(volume, points)
    # For this use case the trace should still follow measurable material.
    # A pitch-20 node must sample a nonzero center and more than half of
    # the 15 positions on its normal must have positive raw intensity.
    material = (profiles[:, :, 7] > 0) & ((profiles > 0).sum(axis=2) >= 8)
    contrast = np.where(available, np.ptp(profiles, axis=2), 0.)
    activity = ndi.gaussian_filter(contrast, (.65, 1.3), mode="nearest")
    ok = available & material & (activity >= 4.)
    bad = quadrilaterals(ok) & ~_cell_support(observed, xyz)
    for i, j in np.ndindex(2, 2):
        ok[i:i+bad.shape[0], j:j+bad.shape[1]] &= ~bad
    ok[1] &= ok[0]
    return ok


def trace_observed(volume, observed, seed, advance, *, origin=(0., 0., 0.), limit=DEFAULT_LIMIT):
    """Trace real uint8 data with an independent, same-shape boolean ZYX mask.

    Only True means the corresponding voxel was observed. Unobserved voxels
    are ignored, including any nonzero bytes stored there. The image used
    by the geometric solver retains every measured intensity unchanged.
    """
    image, mask = np.asarray(volume), np.asarray(observed)
    if image.ndim != 3 or image.dtype != np.uint8 or min(image.shape) < 2:
        raise ValueError("Expected a ZYX block of uint8 CT")
    if mask.dtype != np.bool_ or mask.shape != image.shape:
        raise ValueError("Supply an independent boolean observation mask matching the CT")
    if not np.isscalar(limit) or not np.isfinite(limit) or limit < 0:
        raise ValueError("Invalid disagreement limit")
    offset = np.asarray(origin, dtype=float)
    if offset.shape != (3,) or not np.isfinite(offset).all():
        raise ValueError("Expected a finite XYZ block origin")
    p, v = validate(seed, advance)
    local = p-offset
    if np.any(local < 0.) or np.any(local > np.asarray(image.shape[::-1])-1):
        raise ValueError("Starter lies outside the supplied CT block")
    image = np.ascontiguousarray(np.where(mask, image, np.uint8(0)))
    dense, score = solve(image, local, v)
    grid = export_grid(dense)
    if not np.isfinite(grid).all() or not np.isfinite(score).all():
        raise ArithmeticError("Non-finite CT trace")
    absolute = grid+offset
    absolute[0, ::6] = p
    if (absolute[0] < 0.).any():
        raise ValueError("Interpolated seed curve extends outside native coordinates")
    valid = _support(image, mask, grid) & (absolute >= 0.).all(2)
    valid = connected(absolute, valid & (score <= limit))
    return Trace(np.where(valid[..., None], absolute, -1.), valid, score, float(limit))
