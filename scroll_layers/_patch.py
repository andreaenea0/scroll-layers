"""Propose a bounded patch using only a two-vertex collar and raw CT.

The unconstrained proposals returned by fit_patch are for measurement
and screening. Only a separate contact check can see the rest of the mesh.
"""
import numpy as np
from scipy import ndimage as ndi
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from ._geometry import dot
from ._registration import register
from .span import _window
from .trace import _cell_support, _evidence
from .volume import _check_shape


_BOX = np.ones((3, 3), bool)


class _Reject(Exception):
    pass


def _norm(x):
    return np.linalg.norm(x, axis=-1)


def _quad(a):
    return np.stack((a[:-1, :-1], a[:-1, 1:], a[1:, 1:], a[1:, :-1]), axis=2)


def _extend(z, known, hole):
    """Minimize the squared five-point Laplacian, including around the rim.

    Known rim points contribute equations which transfer information about
    boundary slopes. Other missing points contribute no measurements.
    """
    y, x = np.where(ndi.binary_dilation(hole))
    w = hole.shape[1]
    k = (y*w+x)[:, None]+np.array([0, -w, w, -1, 1])
    good = (known | hole).ravel()[k].all(1)
    if good.mean() < .85:
        raise _Reject("insufficient boundary")
    k = k[good]
    coef = np.array([-4., 1., 1., 1., 1.])
    f = hole.ravel()
    ids = np.cumsum(f)-1
    i, j = np.where(f[k])
    a = coo_matrix((coef[j], (i, ids[k[i, j]])), shape=(len(k), int(f.sum()))).tocsr()
    b = -np.einsum("ijk,j->ik", z.reshape(-1, 3)[k], coef)
    z[hole] = spsolve((a.T @ a).tocsc(), a.T @ b).reshape(-1, 3)



def components(valid):
    """Eight-connected components of missing vertices away from the border."""
    if valid.ndim != 2 or valid.dtype != np.bool_ or valid.size == 0:
        raise ValueError("Expected a nonempty boolean mask")
    labels, _ = ndi.label(~valid, structure=_BOX)
    outside = set(np.r_[labels[0], labels[-1], labels[:, 0], labels[:, -1]])
    for idx, bounds in enumerate(ndi.find_objects(labels), 1):
        if idx not in outside:
            yield bounds, labels[bounds] == idx


def _keys(grid, shape):
    """Read the union of +/- 34 voxel neighborhoods about the initial fit."""
    q = grid.reshape(-1, 3)
    margin = np.array([[x, y, z] for x in (-34., 34.) for y in (-34., 34.)
                       for z in (-34., 34.)])
    blocks = np.unique(np.floor((q[:, None]+margin)[..., ::-1]/128.).astype(int)
                       .reshape(-1, 3), axis=0)
    blocks = blocks[((blocks >= 0) & (128*blocks < shape)).all(axis=1)]
    if not len(blocks) or np.prod(np.ptp(blocks, axis=0)+1, dtype=object) > 576:
        raise _Reject("invalid window")
    return tuple(map(tuple, blocks.tolist()))


def _blend(base, second, fourth, hole):
    """Limit normal motion near the rim, keep persistent interior updates."""
    depth = ndi.distance_transform_edt(hole)
    short = second-base
    extra = fourth-second
    change = _norm(short)
    progress = np.clip(dot(short, extra)/np.maximum(.3, change**2), 0., 1.)
    weight = np.clip(.16+.27*depth+.13*progress+.06*change, .2, 1.05)
    acceleration = np.clip((depth-1.6)*.28+.3*(progress-.40), 0., .45)
    out = base+weight[..., None]*short+acceleration[..., None]*extra
    out[~hole] = base[~hole]
    return out


def _check(grid, hole):
    if (grid.ndim != 3 or grid.shape[2] != 3 or grid.dtype.kind != 'f'
            or grid.shape[:2] != hole.shape or hole.dtype.kind != 'b' or not hole.any()):
        raise ValueError("Expected floating XYZ and a nonempty boolean hole")
    if (hole[:2].any() or hole[-2:].any() or hole[:, :2].any() or hole[:, -2:].any()
            or ndi.label(hole, structure=_BOX)[1] != 1):
        raise ValueError("Supply one interior component with a two-vertex collar")
    if hole.sum() > 500 or hole.size > 8192:
        raise _Reject("too large")
    if not np.isfinite(grid[~hole]).all() or (grid[~hole] < 0.).any():
        raise _Reject("incomplete context")


def fit_patch(scan, grid, hole):
    """Return bending, two-step and adaptive candidates plus support.

    Only grid[~hole] is observed. All missing values are discarded before
    the linear system, the CT window and the boundary conditions are built.
    """
    grid, hole = np.asarray(grid), np.asarray(hole)
    _check(grid, hole)
    shape = _check_shape(scan.shape)
    base = np.zeros(grid.shape, dtype=np.float64)
    base[~hole] = grid[~hole]
    if np.any(base[~hole] > shape[::-1]-1):
        raise _Reject("collar outside CT")
    _extend(base, ~hole, hole)
    if not np.isfinite(base).all() or (base < 0.).any() or (base > shape[::-1]-1).any():
        raise _Reject("invalid initial patch")
    keys = _keys(base, shape)
    window = _window(scan, keys)
    local = base-window.origin
    second = register(window.image, local, free=hole, passes=2)+window.origin
    fourth = register(window.image, local, free=hole, passes=4)+window.origin
    adaptive = _blend(base, second, fourth, hole)
    for proposal in (second, adaptive):
        proposal[~hole] = base[~hole]
    # Check the final on-disk float32 coordinates including cell interiors.
    rounded = adaptive.astype(np.float32).astype(float)
    support = _evidence(window.image, rounded-window.origin)
    steps = _norm(adaptive[hole]-base[hole])
    interior = _cell_support(window.image, rounded-window.origin)
    info = dict(blocks=len(keys), ct_sha256=window.sha256,
                interior_observed=bool(interior[_quad(hole).any(2)].all()),
                max_update=float(steps.max()), supported=int(support[hole].sum()))
    return dict(bend=base, ct2=second, adaptive=adaptive), support, info
