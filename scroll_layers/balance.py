"""Reduce the magnitude of a refit according to the original Inpaint support."""
import numpy as np
from scipy import ndimage as ndi

from ._patch import _quad, components
from .holes import _collisions
from .overlap import _grid, _limit, _Skip
from .screen import observations


def _weight(gap, support):
    """Keep half of the proposed motion at a supported point.

    Ramp up to 80 percent over three grid steps in the other parts of
    the gap. A missing support value is treated conservatively.
    """
    reliable = gap & ((support == 1) | (support == 0))
    if not reliable.any():
        return np.full(gap.shape, .8)
    d = ndi.distance_transform_edt(~reliable)
    return .5+.3*np.minimum(d/3., 1.)


def validate_support(layer, shape):
    flags = np.asarray(layer)
    if (flags.shape != shape or flags.dtype.kind not in "ui" or
            flags.min() < 0 or flags.max() > 3):
        raise ValueError("Expected 0 to 3 Inpaint support codes on the same grid")
    return flags


def balance(scan, original, fill, result, layer, *, pitch, support="strict"):
    """Damp an existing refit and repeat geometry, CT and collision checks.

    Use the original inpaint_support.tif layer. A changed coordinate
    cannot be introduced at a location untouched by the original refit.
    If the damped output fails, restore the input fill for that component.
    """
    if support not in ("strict", "compact") or not 16. <= pitch <= 22.:
        raise ValueError("Invalid screen or pitch")
    level = 0 if support == "strict" else 2
    base, known = _grid(original)
    filled, present = _grid(fill)
    initial, valid, rows = result
    initial, checked = _grid(initial)
    if (base.shape != initial.shape or filled.shape != base.shape or
            not np.array_equal(valid, checked) or not np.array_equal(initial[known], base[known])
            or np.any(valid & ~present)):
        raise ValueError("Original, fill and refit disagree")
    layer = validate_support(layer, known.shape)
    out = initial.copy()
    decisions = [dict(row) for row in rows]
    requested = {r["id"]: r for r in decisions if r["status"] == "refined"}
    active = []
    for i, (bounds, mask) in enumerate(components(known), 1):
        if i not in requested:
            continue
        row = requested.pop(i)
        if (row["vertices"] != int(mask.sum()) or not valid[bounds][mask].all() or
                any(s.start < 3 or s.stop+3 > d for s, d in zip(bounds, known.shape))):
            raise ValueError("Unexpected refit component")
        sl = tuple(slice(s.start-3, s.stop+3) for s in bounds)
        gap = np.pad(mask, 3)
        if not np.all(known[sl] | gap):
            raise ValueError("Unexpected collar")
        prior = base[sl].astype(float)
        prior[gap] = filled[sl][gap]
        motion = initial[sl].astype(float)-prior
        length = np.linalg.norm(motion, axis=2)
        moved = gap & (length > 0.)
        direction = motion/np.maximum(length[:, :, None], 1.e-10)
        before = {k: row.pop(k) for k in ("amplitude", "max_shift", "max_rotation_deg",
                                          "min_length_ratio", "max_length_ratio", "peak_rc")}
        row["undamped"] = before
        try:
            if not moved.any():
                raise _Skip("no changed vertices")
            q, limits = _limit(prior, direction, length*_weight(gap, layer[sl]), moved, pitch)
            if (np.linalg.norm(q-prior, axis=2)[moved] > .8*length[moved]+.002).any():
                raise _Skip("motion exceeds damping limit")
            observed, faces, records = observations(scan, q, (level,))
            row["balanced_checks"] = records
            if (not observed[level][moved].all() or
                    (faces[_quad(moved).any(2)] > level).any()):
                raise _Skip("insufficient CT after damping")
            out[sl][gap] = q[gap]
            delta = np.where(moved, np.linalg.norm(q-prior, axis=2), -1.)
            peak = np.unravel_index(delta.argmax(), gap.shape)
            row.update(limits, peak_rc=[int(x+s.start) for x, s in zip(peak, sl)])
            active.append((sl, gap, row))
        except _Skip as exc:
            out[sl][gap] = filled[sl][gap]
            row["status"] = str(exc)
    if requested:
        raise ValueError("Unmatched proposed components")
    while active:
        _collisions(out, valid, active, .1*pitch)
        kept = []
        for sl, gap, row in active:
            if row["status"] == "refined":
                kept.append((sl, gap, row))
            else:
                del row["peak_rc"]
                out[sl][gap] = filled[sl][gap]
        if len(kept) == len(active):
            break
        active = kept
    unchanged = known | (initial == filled).all(axis=2)
    if not np.array_equal(out[unchanged], initial[unchanged]):
        raise ArithmeticError("Changed a protected position")
    return out, valid, decisions
