"""Extend a sampled rim into an adjacent, unknown CT region."""

from dataclasses import dataclass

import numpy as np
from scipy import ndimage as ndi

from ._agreement import solve
from ._geometry import connected, dot, export_grid, normal, quadrilaterals, sample, unit


DEFAULT_LIMIT = 17.5


@dataclass(frozen=True)
class Trace:
    """One traced portion of a sheet. All output XYZ coordinates are absolute.

    The first row contains the seed edge. Every sixth vertex in this row is
    an original click. Entries outside the accepted surface have XYZ = -1.
    Disagreement is a geometric score, smaller is better. It is not a
    calibrated probability of tracking the correct sheet.
    """
    xyz: np.ndarray
    valid: np.ndarray
    disagreement: np.ndarray
    limit: float

    @property
    def faces(self):
        return quadrilaterals(self.valid)

    def save(self, directory, *, voxel_um=None, metadata=None):
        """Write pitch 10 across and 20 forward, verified by re-reading TIFXYZ."""
        from .tifxyz import write_tifxyz
        if not self.faces.any():
            raise ValueError("No complete faces were accepted")
        return write_tifxyz(directory, self.xyz, self.valid, pitch=(10., 20.),
                            voxel_um=voxel_um, metadata=metadata)


def validate(seed, advance):
    """Check that the prompt specifies a usable curve and growth direction."""
    p = np.asarray(seed, dtype=np.float64)
    v = np.asarray(advance, dtype=np.float64)
    if p.shape != (7, 3) or v.shape != (7, 3):
        raise ValueError("Expected seven XYZ points and seven XYZ advance vectors")
    if not np.isfinite(p).all() or not np.isfinite(v).all() or (p < 0.).any():
        raise ValueError("Expected finite prompt values and non-negative XYZ locations")
    chord = np.linalg.norm(np.diff(p, axis=0), axis=1)
    if (chord < 1.).any() or (chord > 90.).any():
        raise ValueError("Distinct starter points must be about 60 voxels apart along the rim")
    tangent = unit(np.gradient(p, axis=0))
    direction = unit(v)
    perp = direction-tangent*dot(tangent, direction)[:, None]
    if (np.linalg.norm(perp, axis=1) < .05).any():
        raise ValueError("Each advance vector must have a component across the rim")
    return p, v


def _observed(volume, points):
    """Require every contributing trilinear corner to be inside non-fill CT."""
    q = np.asarray(points)[..., ::-1]
    good = np.isfinite(q).all(axis=-1)
    good &= ((q >= 0.) & (q <= np.array(volume.shape)-1)).all(axis=-1)
    safe = np.where(good[..., None], q, 0.)
    lo, hi = np.floor(safe).astype(np.intp), np.ceil(safe).astype(np.intp)
    for i, j, k in np.ndindex(2, 2, 2):
        corners = (lo, hi)
        good &= volume[corners[i][..., 0], corners[j][..., 1], corners[k][..., 2]] != 0
    return good


def _cell_support(volume, xyz):
    """Screen for missing slabs at and between vertices, on a 5 by 5 grid per cell."""
    p = xyz[:-1, :-1]
    u, v = xyz[:-1, 1:]-p, xyz[1:, :-1]-p
    twist = xyz[1:, 1:]-p-u-v
    a, b = np.meshgrid(np.linspace(0., 1., 5), np.linspace(0., 1., 5))
    a, b = a.reshape(-1, 1), b.reshape(-1, 1)
    q = p[..., None, :]+u[..., None, :]*a+v[..., None, :]*b+twist[..., None, :]*(a*b)
    return _observed(volume, q).all(axis=2)


def _evidence(volume, xyz):
    """Check local contrast separately from the agreement of the geometric paths.

    Exclude masked voxels before any smoothing. Probe the normal at a small
    neighborhood of tangential positions as a guard against low-level
    uncorrelated noise. This screen alone cannot identify a papyrus sheet.
    """
    n = normal(xyz, .6)
    d = np.arange(-7., 8.)
    points = xyz[:, :, None]+d[None, None, :, None]*n[:, :, None]
    available = _observed(volume, points).all(axis=2)
    if not available.any():
        return available
    # Use a tangent obtained from the grid itself, even at a horizontal sheet.
    along = unit(np.cross(n, np.gradient(xyz, axis=1)))
    across = unit(np.cross(n, along))
    mean = np.zeros(points.shape[:-1], dtype=np.float32)
    count = np.zeros_like(mean)
    # A missing flank cannot create a contrast peak in the mean profile.
    for i in (-4., -2., 0., 2., 4.):
        for j in (-4., -2., 0., 2., 4.):
            probe = points+(i*along+j*across)[:, :, None, :]
            samples = sample(volume, probe)
            use = _observed(volume, probe).all(axis=2)[..., None]
            mean += np.where(use, samples, 0.)
            count += use
    mean /= np.maximum(1., count)
    available &= count[:, :, 0] >= 13
    contrast = np.where(available, np.ptp(mean, axis=2), 0.)
    activity = ndi.gaussian_filter(contrast, (.65, 1.3), mode="nearest")
    ok = available & (activity >= 4.)
    # A missing corner already excludes its cell. Do not erode its supported neighbors twice.
    bad = quadrilaterals(ok) & ~_cell_support(volume, xyz)
    for i, j in np.ndindex(2, 2):
        ok[i:i+bad.shape[0], j:j+bad.shape[1]] &= ~bad
    ok[1] &= ok[0]
    return ok


def trace(volume, seed, advance, *, origin=(0., 0., 0.), limit=DEFAULT_LIMIT):
    """Trace up to 240 voxels from seven points, sampling the CT directly.

    Parameters
    ----------
    volume
        Grayscale native-resolution uint8 CT block, indexed [z, y, x].
        Cropping to the local workspace avoids a copy of a large scan.
    seed
        Seven absolute [x, y, z] points spaced by 60 voxels of arc length.
    advance
        Seven forward vectors in XYZ coordinates. Only orientation is used.
    origin
        Absolute XYZ of volume[0, 0, 0].
    limit
        Maximum tolerated disagreement. A lower value is more conservative.

    The 13 x 37 output has nominal pitch 20 along growth and 10 across.
    """
    image = np.asarray(volume)
    if image.ndim != 3 or image.dtype != np.uint8 or min(image.shape) < 2:
        raise ValueError("Expected a ZYX block of uint8 CT intensities")
    if not np.isscalar(limit) or not np.isfinite(limit) or limit < 0.:
        raise ValueError("Expected a finite nonnegative disagreement limit")
    offset = np.asarray(origin, dtype=float)
    if offset.shape != (3,) or not np.isfinite(offset).all():
        raise ValueError("Expected a finite XYZ block origin")
    seed, advance = validate(seed, advance)
    local = seed-offset
    if (local < 0).any() or (local > np.asarray(image.shape[::-1])-1).any():
        raise ValueError("Starter lies outside the supplied CT block")

    image = np.ascontiguousarray(image)
    dense, score = solve(image, local, advance)
    grid = export_grid(dense)
    if not np.isfinite(grid).all() or not np.isfinite(score).all():
        raise ArithmeticError("Non-finite CT trace")
    absolute = grid+offset
    absolute[0, ::6] = seed
    support = _evidence(image, grid)
    support &= (absolute >= 0.).all(2)
    if (absolute[0] < 0.).any():
        raise ValueError("Interpolated seed curve extends outside native coordinates")
    valid = connected(absolute, (score <= limit) & support)
    return Trace(np.where(valid[..., None], absolute, -1.), valid, score, float(limit))
