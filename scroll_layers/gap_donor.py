"""Direct proposals for empty gaps with complete support in a second trace."""
import numpy as np

from ._patch import _extend, _Reject, components
from .holes import _collisions
from .overlap import Donor, _choose, _grid, _Skip


def _check(info):
    # No external fill exists to fall back to. Require intersections at
    # every missing position and nearly all of the observed one-ring.
    return (info["coverage"] == 1. and info["rim_coverage"] >= .95 and
            info["inliers"] >= .90 and info["rim_median"] <= .8)


def propose(original, donors, *, pitch=20.):
    """Offer complete enclosed patches and keep every rejected gap empty.

    Supply the original float32 coordinates with (-1,-1,-1) for missing
    vertices and Donor indexes for other traces of the same acquisition,
    level and winding. The returned grid and validity mask include all
    original positions. Decisions refer to eight-connected bounded holes.
    """
    base, known = _grid(original)
    if not known.any() or not np.isfinite(pitch) or not 16. <= pitch <= 22.:
        raise ValueError("Check original and pitch")
    if not 1 <= len(donors) <= 16 or any(not isinstance(d, Donor) for d in donors):
        raise ValueError("Supply between one and sixteen indexed donor surfaces")

    # The temporary extension supplies directions for intersecting the
    # donor. No vertex from a rejected extension goes into the output.
    output = base.copy()
    valid = known.copy()
    decisions, jobs = [], []
    for i, (bounds, mask) in enumerate(components(known), 1):
        rec = dict(id=i, bbox_rc=[[int(s.start), int(s.stop)] for s in bounds],
                   vertices=int(mask.sum()))
        decisions.append(rec)
        try:
            if rec["vertices"] > 500 or max(mask.shape) > 36:
                raise _Skip("large gap")
            if any(s.start < 3 or s.stop+3 > d for s, d in zip(bounds, known.shape)):
                raise _Skip("short collar")
            sl = tuple(slice(s.start-3, s.stop+3) for s in bounds)
            gap = np.pad(mask, 3)
            if not np.all(known[sl] | gap):
                raise _Skip("incomplete collar")
            p = base[sl].astype(float)
            p[gap] = 0.
            _extend(p, ~gap, gap)
            p = p.astype("<f4").astype(float)
            if not np.isfinite(p).all() or p.min() < 0. or p.max() > 2**23:
                raise _Skip("invalid temporary patch")
            q = _choose(p, gap, donors, float(pitch), rec)
            if not _check(rec):
                raise _Skip("insufficient donor support")
            rec["status"] = "refined"
            output[sl][gap] = q[gap]
            valid[sl][gap] = True
            jobs.append((sl, gap, rec))
            delta = np.where(gap, np.linalg.norm(q-p, axis=2), -1.)
            y, x = np.unravel_index(delta.argmax(), gap.shape)
            rec["peak_rc"] = [int(y+sl[0].start), int(x+sl[1].start)]
        except (_Skip, _Reject) as exc:
            rec["status"] = str(exc)
    if jobs:
        _collisions(output, valid, jobs, .1*pitch)
    for sl, gap, rec in jobs:
        if rec["status"] != "refined":
            del rec["peak_rc"]
            output[sl][gap] = -1.
            valid[sl][gap] = False
    if not np.array_equal(output[known], base[known]):
        raise ArithmeticError("Modified an original point")
    return output, valid, decisions
