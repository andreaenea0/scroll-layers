"""Use bounded gaps to propose additions to an existing pitch-20 TIFXYZ.

Never change a measured vertex. Every component passes or is withheld as a
whole, including its contact with the rest of the supplied mesh.
"""
import numpy as np
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

from ._geometry import consistent_faces
from ._patch import _BOX, _Reject, _norm, _quad, components, fit_patch


def _chord_error(z, known, hole, normal, pitch):
    """Check continuation from opposing tangents along each line of the grid."""
    height = z @ normal
    worst, covered = 0., 0
    for v, m, h in ((height, known, hole), (height.T, known.T, hole.T)):
        change = np.diff(h.astype(np.int8), axis=1)
        y, left = np.where(change == 1)
        _, right = np.where(change == -1)
        right += 1
        ok = m[y, left-1] & m[y, right+1]
        y, left, right = y[ok], left[ok], right[ok]
        span = right-left
        covered += int((span-1).sum())
        a, b = v[y, left], v[y, right]
        slope = (a-v[y, left-1])+(v[y, right+1]-b)
        err = np.abs(b-a-.5*span*slope)
        worst = max(worst, (err/(pitch*(.20+.07*span))).max(initial=0))
    if covered < hole.sum():
        raise _Reject("insufficient opposing slopes")
    return float(worst)


def _audit(z, known, hole, pitch, shift, rec, level):
    touch = _quad(hole).any(2)
    rim = ndi.binary_dilation(touch, structure=_BOX) & ~touch
    full = _quad(known | hole).all(2)
    if not full[touch].all() or not rim.any() or full[rim].mean() < .75:
        raise _Reject("incomplete rim")
    use = (touch | rim) & full
    if not consistent_faces(z)[touch].all():
        raise _Reject("inverted or irregular face")
    q = _quad(z)[use]
    core = touch[use]
    edges = np.roll(q, -1, axis=1)-q
    length = _norm(edges)
    if length.min() < 1.e-6*pitch:
        raise _Reject("collapsed edge")
    unit = edges/length[..., None]
    cross = np.cross(unit, np.roll(unit, -1, axis=1))
    sine = _norm(cross)
    if sine.min() < 1.e-6:
        raise _Reject("collapsed corner")
    normals = cross/sine[..., None]
    ref = np.median(normals[~core].reshape(-1, 3), axis=0)
    if _norm(ref) < .5:
        raise _Reject("incoherent rim")
    ref /= _norm(ref)
    local = np.median(length[~core], axis=0)
    metrics = {
        "pitch": np.max(np.abs(length/pitch-1))/.55,
        "stretch": np.max(np.abs(length[core]/local-1))/.40,
        "shear": (1.-sine.min())/.50,
        "normal": (1.-(normals @ ref).min())/.35,
        "spread": _chord_error(z, known, hole, ref, pitch),
        "ct_shift": shift/(.25*pitch),
    }
    rec["metrics"] = {k: float(v) for k, v in metrics.items()}
    limits = dict.fromkeys(metrics, 1.)
    if level != "strict":
        limits.update(normal=2., spread=2. if level == "standard" else 3., ct_shift=1.43)
    ratios = {k: v/limits[k] for k, v in metrics.items()}
    rec["risk"] = float(max(ratios.values()))
    if not all(np.isfinite(v) for v in ratios.values()) or rec["risk"] > 1.:
        raise _Reject(max(ratios, key=ratios.get))


def _unresolved(a, b, gap):
    """Seek a separating projection for every pair of convex hulls.

    A gap between projections bounds 3D separation from below. Reject
    candidates with unresolved pairs after the finite search budget.
    """
    d = a.mean(0)-b.mean(1)
    for _ in range(24):
        ap = a[(d @ a.T).argmin(1)]
        j = np.einsum("nki,ni->nk", b, d).argmax(1)
        v = ap-b[np.arange(len(b)), j]
        keep = (v*d).sum(1) <= gap*_norm(d)+1.e-9
        if not keep.any():
            return False
        b, d, v = b[keep], d[keep], v[keep]
        t = v-d
        alpha = -(d*t).sum(1)/np.maximum((t*t).sum(1), 1.e-24)
        d += np.clip(alpha, 0, 1)[:, None]*t
    return True


def _collisions(g, valid, jobs, gap):
    w = g.shape[1]-1
    keys = np.flatnonzero(_quad(valid).any(2))

    def points(k):
        y, x = np.divmod(k, w)
        idx = (y[:, None]+[0, 0, 1, 1], x[:, None]+[0, 1, 1, 0])
        q, ok = g[idx].astype(float), valid[idx]
        first = q[np.arange(len(k)), ok.argmax(1)]
        return np.where(ok[..., None], q, first[:, None])

    centers = np.empty((len(keys), 3))
    radius = np.empty(len(keys))
    for start in range(0, len(keys), 65536):
        sl = slice(start, start+65536)
        q = points(keys[sl])
        centers[sl] = q.mean(1)
        radius[sl] = _norm(q-centers[sl, None]).max(1)
    tree = cKDTree(centers)
    largest = radius.max()
    for sl, h, rec in jobs:
        y, x = np.where(_quad(h).any(2))
        affected = (y+sl[0].start)*w+x+sl[1].start
        for i in np.searchsorted(keys, affected):
            near = tree.query_ball_point(centers[i], radius[i]+largest+gap)
            j = np.asarray(near, dtype=np.intp)
            y0, x0 = divmod(keys[i], w)
            yy, xx = np.divmod(keys[j], w)
            remote = (np.abs(yy-y0) > 1) | (np.abs(xx-x0) > 1)
            close = _norm(centers[j]-centers[i]) <= radius[i]+radius[j]+gap
            k = keys[j[remote & close]]
            if len(k) and _unresolved(points(keys[i:i+1])[0], points(k), gap):
                rec["status"] = "remote collision risk"
                break


def assess(patch, hole, support, info, level):
    """Apply local geometry and native CT screens without reading the target."""
    if level not in ("strict", "standard", "wide"):
        raise ValueError("Expected strict, standard or wide")
    result = dict(info)
    try:
        if not support[hole].all() or not info["interior_observed"]:
            raise _Reject("unsupported CT")
        if not np.isfinite(patch).all() or (patch < 0.).any():
            raise _Reject("invalid candidate")
        _audit(patch, ~hole, hole, 20., info["max_update"], result, level)
        result["status"] = "proposed"
    except _Reject as exc:
        result["status"] = str(exc)
    return result


def repair_holes(scan, xyz, valid, *, level="standard", max_vertices=500, clearance=5.):
    """Return a float32 TIFXYZ proposal, its boolean validity and an audit list.

    Input scale must be 0.05 on both axes in this scan's voxel coordinates.
    These checks apply only to geometry present in the supplied mesh. A
    separate neighboring surface can still attract the fit. Inspect the result.
    """
    g, m = np.asarray(xyz), np.asarray(valid)
    if m.ndim != 2 or g.shape != m.shape+(3,) or not m.size or m.dtype.kind != "b":
        raise ValueError("Expected (R,C,3) coordinates and (R,C) boolean mask")
    if g.dtype != np.float32 or not np.isfinite(g[m]).all() or (g[m] < 0).any():
        raise ValueError("Valid XYZ must be finite nonnegative float32 points")
    if (not isinstance(max_vertices, (int, np.integer)) or not 1 <= max_vertices <= 500
            or not np.isfinite(clearance) or clearance < 0):
        raise ValueError("Invalid vertex limit or clearance")
    if level not in ("strict", "standard", "wide"):
        raise ValueError("Expected strict, standard or wide")
    out, filled = g.copy(), m.copy()
    review, jobs = [], []
    for i, (bounds, mask) in enumerate(components(m), 1):
        rec = {"id": i, "vertices": int(mask.sum()),
               "bbox_rc": [[s.start, s.stop] for s in bounds]}
        review.append(rec)
        try:
            if rec["vertices"] > max_vertices:
                raise _Reject("too large")
            if any(s.start < 2 or s.stop+2 > n for s, n in zip(bounds, m.shape)):
                raise _Reject("too near edge")
            sl = tuple(slice(s.start-2, s.stop+2) for s in bounds)
            h = np.pad(mask, 2)
            if not (m[sl] | h).all():
                raise _Reject("incomplete context")
            proposals, support, info = fit_patch(scan, g[sl], h)
            z = proposals["adaptive"].astype(np.float32).astype(float)
            rec.update(assess(z, h, support, info, level))
            if rec["status"] == "proposed":
                out[sl][h], filled[sl][h] = z[h], True
                jobs.append((sl, h, rec))
        except _Reject as exc:
            rec["status"] = str(exc)
    if jobs:
        _collisions(out, filled, jobs, float(clearance))
        for sl, h, rec in jobs:
            if rec["status"] != "proposed":
                out[sl][h], filled[sl][h] = g[sl][h], False
    return out, filled, review
