"""Sample normal profiles in the fixed chart of a cubic landmark surface."""
import numpy as np
from scipy.interpolate import CubicSpline

from ._geometry import normal, sample
from .span import _window
from .volume import _check_shape

SCALE = 5
SIDE = 34


def spacing(voxel_um):
    if (voxel_um is None or isinstance(voxel_um, (bool, np.bool_)) or
            not np.isfinite(voxel_um) or not 1. <= voxel_um <= 20.):
        raise ValueError("Provide the native voxel spacing in micrometers")
    return 2 if voxel_um < 4. else 1


def spline(g):
    rows, cols = g.rows-g.rows[0], g.cols-g.cols[0]
    ys = np.arange(rows[-1]*SCALE+1)/SCALE
    xs = np.arange(cols[-1]*SCALE+1)/SCALE
    base = CubicSpline(rows, g.xyz, axis=0, bc_type="natural")(ys)
    xyz = CubicSpline(cols, base, axis=1, bc_type="natural")(xs)
    xyz[np.ix_(rows*SCALE, cols*SCALE)] = g.xyz
    pin = np.zeros(g.shape, bool)
    pin[np.ix_(rows, cols)] = True
    return xyz, normal(xyz, 1.5), pin


def _keys(xyz, n, depth, shape):
    """Bound every trilinear stencil with boxes no more than eight voxels apart."""
    steps = max(1, int(np.ceil(depth/4.)))
    p = xyz[:, :, None, :]+n[:, :, None, :]*np.linspace(-depth, depth, steps+1)[:, None]
    p = p.reshape(-1, 3)[:, ::-1]
    dims = (shape+127)//128
    lower = np.floor((p-5.01)/128).astype(int)
    upper = np.floor((p+5.01)/128).astype(int)
    cols = np.flatnonzero(np.any(lower != upper, axis=1))
    codes = []

    def include(a):
        use = ((a >= 0) & (a < dims)).all(1)
        codes.append(np.ravel_multi_index(a[use].T, dims))

    include(lower)
    for v in list(np.ndindex(2, 2, 2))[1:]:
        include(np.where(np.asarray(v)[None, :], upper[cols], lower[cols]))
    which = np.unique(np.concatenate(codes))
    return tuple(map(tuple, np.stack(np.unravel_index(which, dims), axis=1).tolist()))


def sample_stack(scan, g, voxel_um):
    """Return uint8 profiles, the prior surface, its normals and landmark mask.

    Profiles are trilinearly interpolated, then rounded to native gray levels.
    Missing and out-of-volume samples are zero. Support is checked separately
    on the actual native corners after fitting.
    """
    shape = _check_shape(scan.shape)
    if np.any(shape > 2**23) or np.any(g.xyz > shape[::-1]-1):
        raise ValueError("Check native coordinates and volume dimensions")
    if np.prod(g.shape) > 16000:
        raise ValueError("Split this draft into regions of at most 16,000 positions")
    step = spacing(voxel_um)
    xyz, n, pin = spline(g)
    axis = np.arange(-SIDE, SIDE+1, dtype=float)*step
    stack = np.empty(xyz.shape[:2]+(len(axis),), dtype=np.uint8)
    info = []

    def tile(a, b, c, d):
        sl = np.s_[a:b, c:d]
        keys = _keys(xyz[sl], n[sl], SIDE*step, shape)
        if not keys:
            raise ValueError("Profile chart outside the native scan")
        if np.prod(np.ptp(keys, axis=0)+1, dtype=object) > 160:
            if max(b-a, d-c) < 8:
                raise ValueError("Check landmark spacing or reduce the region")
            if b-a >= d-c:
                mid = (a+b)//2
                tile(a, mid, c, d)
                tile(mid, b, c, d)
            else:
                mid = (c+d)//2
                tile(a, b, c, mid)
                tile(a, b, mid, d)
            return
        block = _window(scan, keys)
        pts = (xyz[sl]-block.origin)[:, :, None, :]+n[sl][:, :, None, :]*axis[:, None]
        stack[sl] = np.rint(sample(block.image, pts.astype(np.float32)))
        info.append(dict(rows=[a, b-1], cols=[c, d-1], blocks=len(keys), ct_sha256=block.sha256))

    height, width = xyz.shape[:2]
    for i in range(0, height, 80):
        for j in range(0, width, 80):
            tile(i, min(i+80, height), j, min(j+80, width))
    pick = np.s_[::SCALE, ::SCALE]
    return stack, xyz[pick].copy(), n[pick].copy(), pin, step, info
