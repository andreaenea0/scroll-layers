"""Refine a completed gap using another trace of the same sheet.

All arrays use absolute XYZ in a common coordinate system. Callers must
identify the correct scan, level and winding. The distance screens below
can reject a bad alignment but cannot establish sheet identity.
"""
import numpy as np
from scipy import ndimage as ndi, sparse
from scipy.sparse.linalg import spsolve

from ._offset import _stencils
from ._patch import components, _quad
from ._projection import Donor, dot, normals, unit
from .holes import _collisions


class _Skip(Exception):
    pass


def _extend(form, unknown, x):
    """Minimize a quadratic energy with the measured values held exactly fixed."""
    i = np.where(unknown.ravel())[0]
    out = x.ravel().copy()
    out[i] = 0.
    if len(i):
        rhs = -(form@out)[i]
        out[i] = spsolve(form[i, :][:, i].tocsc(), rhs)
    if not np.isfinite(out).all():
        raise ArithmeticError("Nonfinite normal field")
    return out.reshape(x.shape)


def _depth(gap, depth, ok, fraction):
    """Extend donor shape and estimate its offset relative to the known trace."""
    _, _, gradient, _, _, _ = _stencils(gap.shape)
    slope = gradient.T@gradient
    bend = slope@slope
    identity = sparse.eye(gap.size)

    # Fill short breaks in the normal intersections, with a weak prior
    # towards zero displacement. This temporary field includes the collar.
    d = _extend(bend+.15*slope+.02*identity, ~ok, depth)
    # The donor need not pass through the original vertices. Learn its
    # local offset from the observed collar and subtract it inside the gap.
    bias = _extend(bend+.1*identity, gap, d)
    x = np.where(gap, d-bias, 0.)
    # Where intersections were missing, extend the corrected changes
    # directly from their neighbors instead of keeping the synthetic depths.
    x = _extend(bend+.25*slope, gap & ~ok, x)

    # A shift that continues a large signed rim discrepancy can follow a
    # different winding. Suppress it if the bias has the same sign.
    u = np.clip(np.abs(bias)/1.5, 0., 1.)
    x *= np.where(x*bias > 0., 1.-u*u*(3.-2.*u), 1.)
    return x*np.clip((fraction-.65)/.15, 0., 1.)


def _corners(p):
    u = p[1:, :-1]-p[:-1, :-1]
    v = p[:-1, 1:]-p[:-1, :-1]
    s = p[1:, 1:]-p[:-1, 1:]
    t = p[1:, 1:]-p[1:, :-1]
    return unit(np.stack([np.cross(u, v), np.cross(s, t),
                          np.cross(u, t), np.cross(s, v)], axis=2))


def _limit(p, n, x, gap, pitch):
    """Limit rotation and stretch on all touched triangles, including seams."""
    touched = _quad(gap).any(2)
    old = _corners(p)
    lengths = []
    for axis in (0, 1):
        m = gap.swapaxes(axis, 0)
        use = m[1:] | m[:-1]
        edges = np.diff(p.swapaxes(axis, 0), axis=0)[use]
        size = np.linalg.norm(edges, axis=1)
        if size.min() < .4*pitch or size.max() > 1.7*pitch:
            raise _Skip("irregular original fill")
        lengths.append((axis, use, size))
    if (dot(old, old[:, :, :1])[touched] < .4).any():
        raise _Skip("folded original fill")

    # A few steep edges should not shrink the entire patch. Redistribute
    # their changes within the four incident corners, leaving the rim fixed.
    for _ in range(6):
        trial = _corners(p+n*x[..., None])
        steep = touched & (dot(trial, old).min(2) < np.cos(np.deg2rad(29.5)))
        if not steep.any():
            break
        vertices = np.zeros_like(gap)
        for i, j in np.ndindex(2, 2):
            vertices[i:i+steep.shape[0], j:j+steep.shape[1]] |= steep
        x = np.where(vertices & gap, x+.12*ndi.laplace(x), x)
    for amplitude in (1., .85, .7, .5, .35, .2):
        test = (p+n*(x*amplitude)[..., None]).astype("<f4").astype(float)
        if not np.isfinite(test).all() or test.min() < 0 or test.max() > 2**23:
            continue
        new = _corners(test)
        cosine = float(dot(new, old)[touched].min())
        if cosine < np.cos(np.deg2rad(30.)) or (dot(new, new[:, :, :1])[touched] < .45).any():
            continue
        ratio = np.concatenate([
            np.linalg.norm(np.diff(test.swapaxes(axis, 0), axis=0)[use], axis=1)/size
            for axis, use, size in lengths
        ])
        if ratio.min() < .8 or ratio.max() > 1.2:
            continue
        shift = float(np.linalg.norm(test[gap]-p[gap], axis=1).max())
        if shift > 1.25*pitch:
            continue
        if shift < .05:
            raise _Skip("negligible change")
        record = dict(amplitude=amplitude, max_shift=shift,
                      max_rotation_deg=float(np.rad2deg(np.arccos(np.clip(cosine, -1., 1.)))),
                      min_length_ratio=float(ratio.min()), max_length_ratio=float(ratio.max()))
        return test, record
    raise _Skip("rotation or stretch")


def _alignment(p, n, gap, donor, rim, pitch):
    # Discard distant patches cheaply before attempting any intersections.
    dist = donor.distances(p[rim])
    if np.median(dist) > 1.25*pitch:
        raise _Skip("no nearby trace")
    d, cosine, ok, uv = donor.project(p, n)
    border = ok & rim
    inside = ok & gap
    overlap = float(inside.sum()/gap.sum())
    observed = float(border.sum()/rim.sum())
    if observed < .75 or overlap < .6:
        raise _Skip("partial overlap")
    if float(ndi.distance_transform_edt(~ok)[gap].max()) > 4.:
        raise _Skip("long gap in donor")
    use = inside | border
    sign = np.sign(np.median(cosine[border]))
    if (sign*cosine[use] < .65).any():
        raise _Skip("inconsistent normals")
    # Detect a projection that jumps to a distant part of the donor chart.
    for axis in (0, 1):
        valid = use.swapaxes(axis, 0)
        delta = np.diff(uv.swapaxes(axis, 0), axis=0)[valid[1:] & valid[:-1]]
        if (np.linalg.norm(delta, axis=1) > 2.25).any():
            raise _Skip("discontinuous projection")

    residual = np.abs(d[border])
    fraction = float(np.mean(residual <= 2.))
    median = float(np.median(residual))
    if fraction <= .65 or median > 1.5:
        raise _Skip("rim disagreement")
    info = dict(inliers=fraction, rim_coverage=observed, coverage=overlap,
                rim_median=median, rim_p90=float(np.percentile(residual, 90)),
                intersections=int(inside.sum()))
    x = _depth(gap, d, ok, fraction)
    candidate, limits = _limit(p, n, x, gap, pitch)
    return candidate, dict(**info, **limits)


def _choose(p, gap, donors, pitch, rec):
    n = normals(p)
    rim = ndi.binary_dilation(gap, np.ones((3, 3), bool)) & ~gap
    proposals = []
    reasons = []
    for index, donor in enumerate(donors):
        try:
            q, info = _alignment(p, n, gap, donor, rim, pitch)
        except _Skip as exc:
            reasons.append(str(exc))
            continue
        # Always prefer a close rim with a large observed overlap.
        rank = info["rim_median"]+2.*(1.-info["inliers"])+1.-info["coverage"]
        proposals.append((rank, index, q, info))
    rec["tested"] = len(donors)
    rec["eligible"] = len(proposals)
    if not proposals:
        raise _Skip(reasons[0] if len(set(reasons)) == 1 else "no compatible donor")
    proposals.sort(key=lambda t: (t[0], t[1]))
    _, choice, best, info = proposals[0]
    for _, _, other, _ in proposals[1:]:
        distance = np.linalg.norm(best[gap]-other[gap], axis=1)
        if np.percentile(distance, 95) > 4. or distance.max() > 8.:
            raise _Skip("conflicting donors")
    rec.update(donor=choice, **info)
    return best


def _valid(p):
    return (p >= 0.).all(axis=-1)


def _grid(a):
    p = np.asarray(a)
    if (p.ndim != 3 or p.shape[-1] != 3 or min(p.shape[:2]) < 2 or
            p.dtype != np.float32 or not np.isfinite(p).all() or np.max(abs(p)) > 2**23):
        raise ValueError("Expected finite float32 XYZ positions")
    valid = _valid(p)
    if np.any(p[~valid] != -1.):
        raise ValueError("Use (-1,-1,-1) for missing positions")
    return p, valid


def refine(original, fill, donors, *, pitch=20.):
    """Preserve every original vertex and refine complete enclosed fills only.

    The output contains the original grid plus the supplied fills, including
    unmodified baseline proposals where the method abstains. The list of
    decisions distinguishes still-unreviewed fills from updated ones.
    Unbounded or partly filled holes stay entirely absent.
    """
    base, known = _grid(original)
    filled, present = _grid(fill)
    if (base.shape != filled.shape or not known.any() or not np.isfinite(pitch)
            or not 16. <= pitch <= 22. or np.any(known & ~present)):
        raise ValueError("Check original and filled grids, validity and pitch")
    if not 1 <= len(donors) <= 16 or any(not isinstance(d, Donor) for d in donors):
        raise ValueError("Supply between one and sixteen indexed donor surfaces")

    unchanged = base.copy()
    jobs, review = [], []
    for i, (bounds, mask) in enumerate(components(known), 1):
        available = present[bounds][mask]
        if not available.any():
            continue
        rec = dict(id=i, bbox_rc=[[int(s.start), int(s.stop)] for s in bounds],
                   vertices=int(mask.sum()))
        review.append(rec)
        if not available.all():
            rec["status"] = "partial fill omitted"
            continue
        unchanged[bounds][mask] = filled[bounds][mask]
        try:
            if rec["vertices"] > 500 or max(mask.shape) > 36:
                raise _Skip("large gap")
            if any(s.start < 3 or s.stop+3 > size for s, size in zip(bounds, known.shape)):
                raise _Skip("short collar")
            sl = tuple(slice(s.start-3, s.stop+3) for s in bounds)
            gap = np.pad(mask, 3)
            if not np.all(known[sl] | gap):
                raise _Skip("incomplete collar")
            p = unchanged[sl].astype(float)
            q = _choose(p, gap, donors, float(pitch), rec)
            rec["status"] = "refined"
            jobs.append((sl, gap, rec, q))
        except _Skip as exc:
            rec["status"] = str(exc)
    output = unchanged.copy()
    for sl, gap, rec, q in jobs:
        output[sl][gap] = q[gap]
    valid = _valid(output)
    # A fallback changes which surfaces are nearby. Recheck the remaining
    # jobs until no more changes are reverted.
    while jobs:
        _collisions(output, valid, [(s, m, r) for s, m, r, _ in jobs], .1*pitch)
        kept = []
        for sl, gap, rec, q in jobs:
            if rec["status"] == "refined":
                kept.append((sl, gap, rec, q))
            else:
                output[sl][gap] = unchanged[sl][gap]
        if len(kept) == len(jobs):
            break
        jobs = kept
    if not np.array_equal(output[known], base[known]):
        raise ArithmeticError("Modified an original point")
    return output, valid, review
