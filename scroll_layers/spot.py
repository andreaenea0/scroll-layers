"""Identify a single location to check before accepting a proposed extension."""
import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

from .proposals import _cells


def _dot(x, y):
    return np.einsum("...i,...i->...", x, y)


def _patches(geom, band):
    p, mask = geom
    valid = _cells(p, mask)
    if band:
        central = np.zeros_like(valid)
        central[4:10, 4:32] = valid[4:10, 4:32]
        valid = central
    r, c = np.nonzero(valid)
    cells = p[r[:, None]+[0, 0, 1, 1], c[:, None]+[0, 1, 0, 1]].astype(float)
    return r, c, cells


def _separation(x, other):
    """Distance to nearby bilinear patches, initialized from their centers.

    The approximation here is only used to prioritize a review point.
    Fixed tie-breaking and a separate exact metric are used in evaluation.
    """
    centers = other.mean(1)
    ids = cKDTree(centers).query(x, k=min(4, len(other)))[1].reshape(len(x), -1)
    corners = other[ids]
    a = corners[:, :, 0]-x[:, None]
    b = corners[:, :, 1]-corners[:, :, 0]
    c = corners[:, :, 2]-corners[:, :, 0]
    twist = corners[:, :, 3]-corners[:, :, 2]-b
    u = np.full(a.shape[:2], .5)
    v = u.copy()
    for _ in range(3):
        du = b+v[..., None]*twist
        dv = c+u[..., None]*twist
        r = a+u[..., None]*b+v[..., None]*dv
        aa, bb, ab = _dot(du, du), _dot(dv, dv), _dot(du, dv)
        da, db = _dot(du, r), _dot(dv, r)
        det = np.maximum(aa*bb-ab*ab, 1.e-5)
        u = np.clip(u-(bb*da-ab*db)/det, 0., 1.)
        v = np.clip(v-(aa*db-ab*da)/det, 0., 1.)
    delta = a+u[..., None]*b+v[..., None]*(c+u[..., None]*twist)
    i = _dot(delta, delta).argmin(axis=1)
    return delta[np.arange(len(x)), i]


def locations(proposal, other):
    """List review sites, in row-major order, without using a reference mesh."""
    r, c, q = _patches(proposal, True)
    _, _, witness = _patches(other, False)
    center = q.mean(1)
    u = (q[:, 1]-q[:, 0])+(q[:, 3]-q[:, 2])
    v = (q[:, 2]-q[:, 0])+(q[:, 3]-q[:, 1])
    normal = np.cross(v, u)
    normal /= np.maximum(np.linalg.norm(normal, axis=-1, keepdims=True), 1.e-10)
    if len(r) and len(witness):
        delta = _separation(center, witness)
        distance = np.linalg.norm(delta, axis=1)
        separation = np.abs(_dot(delta, normal))
        priority = np.log1p(distance/5.)+.35*np.log1p(separation/3.)
    else:
        priority = np.zeros(len(r))
        distance = separation = np.full(len(r), np.nan)
    return r, c, center, priority, distance, separation


def pick(sites):
    """Break ties near the middle of the far edge. An empty band has no marker."""
    r, c, _, priority, _, _ = sites
    if not len(r):
        return None
    tied = np.flatnonzero(priority >= priority.max()-1.e-7)
    loss = (9-r[tied])**2+.25*(17.5-c[tied])**2
    return int(tied[loss.argmin()])


def trim(proposal, row, col):
    """Remove a 70-voxel neighborhood in the nominal grid after a rejection.

    Keep only faces connected to the initial edge. No point is moved.
    This does not certify the remaining material or the rest of the sheet.
    """
    p, mask = proposal
    cells = _cells(p, mask)
    if (not 4 <= row < min(10, len(cells)) or not 4 <= col < 32 or not cells[row, col]):
        raise ValueError("Check a complete central cell")
    y, x = np.indices(mask.shape)
    distance_sq = (20.*(y-row-.5))**2+(10.*(x-col-.5))**2
    keep = mask & (distance_sq > 70.**2)
    while True:
        valid = _cells(p, keep)
        ids, n = ndi.label(valid)
        anchor = np.zeros(n+1, bool)
        anchor[ids[0]] = True
        anchor[0] = False
        linked = anchor[ids]
        free = valid & ~linked
        attached = np.zeros_like(keep)
        remove = np.zeros_like(keep)
        for i, j in np.ndindex(2, 2):
            sl = np.s_[i:i+valid.shape[0], j:j+valid.shape[1]]
            attached[sl] |= linked
            remove[sl] |= free
        new = keep & attached & ~remove
        new[0] = mask[0]
        if np.array_equal(new, keep):
            return p.copy(), new
        keep = new
