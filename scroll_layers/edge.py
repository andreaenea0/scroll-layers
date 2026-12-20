"""Take a seed from an existing TIFXYZ edge using only two adjacent lines."""
from dataclasses import dataclass

import numpy as np

from .tifxyz import read_tifxyz
from .trace import validate


@dataclass(frozen=True)
class Edge:
    xyz: np.ndarray
    advance: np.ndarray
    arc: np.ndarray
    reverse: bool = False

    def sample(self, lengths):
        """Linearly interpolate along the rim in units of CT voxels."""
        s = np.asarray(lengths, dtype=float)
        if (s.ndim != 1 or not np.isfinite(s).all()
                or (s < 0.).any() or (s > self.arc[-1]+1.e-6).any()):
            raise ValueError(f"Outside the {self.arc[-1]:.3f} voxel rim")

        def at(a):
            return np.stack([np.interp(s, self.arc, v) for v in a.T], axis=1)
        return at(self.xyz), at(self.advance)

    def prompt(self, offset=0.):
        """Return the seven-point prompt beginning offset voxels along this edge."""
        p, v = self.sample(float(offset)+60.*np.arange(7))
        # Measure the offset in increasing source indices, then preserve the
        # input normal in the new (outward, along-edge) parameterization.
        if self.reverse:
            p, v = p[::-1].copy(), v[::-1].copy()
        return validate(p, v)


def _oriented(xyz, valid, side, index):
    if side in ("left", "right"):
        xyz, valid = xyz.swapaxes(0, 1), valid.T
    elif side not in ("top", "bottom"):
        raise ValueError("Expected top, bottom, left or right")
    step = 1 if side in ("bottom", "right") else -1
    if index is None:
        index = len(xyz)-1 if step > 0 else 0
    if not (0 <= index < len(xyz) and 0 <= index-step < len(xyz)):
        raise ValueError("Choose a line with a previous line on the sheet")
    ok = valid[index] & valid[index-step]
    return xyz[index], xyz[index-step], ok


def rim(xyz, valid, *, side="bottom", index=None, start=0, stop=None):
    """Extract a contiguous edge from an existing quad mesh.

    index is the seed row (top or bottom) or column (left or right), in the
    original grid. start:stop selects columns along a row, or rows along a
    column, in increasing order for both directions. stop is exclusive.
    The preceding line lies one step inside the surface. To avoid silently
    crossing a hole, both lines must be complete over the selected interval.
    """
    xyz = np.asarray(xyz)
    valid = np.asarray(valid)
    if valid.ndim != 2 or xyz.shape != valid.shape+(3,) or valid.dtype != np.bool_:
        raise ValueError("Expected an XYZ grid and a matching Boolean mask")
    edge, interior, good = _oriented(xyz, valid, side, index)
    if stop is None:
        stop = len(edge)
    if not 0 <= start < start+1 < stop <= len(edge):
        raise ValueError("Select at least two consecutive rim vertices")
    if not good[start:stop].all():
        raise ValueError("A hole intersects the chosen interval on one of the two lines")
    p, before = (np.array(a[start:stop], dtype=float, copy=True) for a in (edge, interior))
    if (not np.isfinite([p, before]).all() or (p < 0.).any() or (before < 0.).any()):
        raise ValueError("Invalid coordinates on the rim")
    delta = p-before
    lengths = np.linalg.norm(np.diff(p, axis=0), axis=1)
    for length in (lengths, np.linalg.norm(np.diff(before, axis=0), axis=1),
                   np.linalg.norm(delta, axis=1)):
        if (length < 1.e-4).any() or (length >= 54.).any():
            raise ValueError("Repeated points or a tear in the rim")
    return Edge(p, delta, np.r_[0., lengths.cumsum()], side in ("top", "right"))


def read_edge(directory, **kwargs):
    """Load a VC3D TIFXYZ and detach the selected edge."""
    xyz, valid, _ = read_tifxyz(directory)
    return rim(xyz, valid, **kwargs)
