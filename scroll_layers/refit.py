"""Refit complete bounded Inpaint proposals against raw CT, preserving the rim."""
from types import SimpleNamespace
import numpy as np
from scipy import ndimage as ndi

from ._patch import components
from ._profiles import sample_stack
from ._tangent import correction
from .holes import _collisions
from .overlap import _grid, _limit, _Skip
from .screen import observations
from .volume import _check_shape


def _supported(scan, p, n, gap, h, pitch, levels, info):
    """Keep the supplied fill at unsupported vertices and incident faces.

    Shrinking a correction near a rejected region changes the remaining
    geometry. Recompute native evidence after every change, or abstain.
    """
    shape = np.asarray(scan.shape)
    work = {k: gap.copy() for k in levels}
    checks = []
    accepted = {}
    for trial in range(4):
        shared = {}
        for k, active in list(work.items()):
            if active.sum() < .5*gap.sum():
                del work[k]
                continue
            key = active.tobytes()
            if key not in shared:
                weight = 1.
                if trial:
                    # Reach full amplitude two steps from a blocked vertex.
                    d = ndi.distance_transform_edt(~(gap & ~active))
                    weight = np.minimum(d*.5, 1.)
                try:
                    move = np.where(active, h*weight, 0.)
                    q, metrics = _limit(p, n, move, active, pitch)
                except _Skip:
                    del work[k]
                    continue
                if np.any(q > shape[::-1]-1):
                    del work[k]
                    continue
                support, faces, records = observations(scan, q, levels)
                checks.extend(records)
                shared[key] = (q, metrics, support, faces)
            q, metrics, support, faces = shared[key]
            usable = support[k].copy()
            for y, x in np.ndindex(2, 2):
                usable[y:y+len(faces), x:x+faces.shape[1]] &= faces <= k
            if (active & ~usable).any():
                work[k] = active & usable
                continue
            delta = np.where(active, np.linalg.norm(q-p, axis=2), -1.)
            peak = np.unravel_index(delta.argmax(), gap.shape)
            record = dict(**metrics, profiles=info, checks=list(checks),
                          supported=int(active.sum()), rounds=trial+1)
            accepted[k] = q, peak, record
            del work[k]
        if not work:
            break
    return accepted


def _fit(scan, p, gap, pitch, voxel_um, levels):
    shape = _check_shape(scan.shape)
    if np.any(p > shape[::-1]-1):
        raise _Skip("outside CT")
    for axis in (0, 1):
        if (np.linalg.norm(np.diff(p, axis=axis), axis=-1) > 2.*pitch).any():
            raise _Skip("discontinuous patch")
    chart = SimpleNamespace(shape=gap.shape, xyz=p, rows=np.arange(len(p)),
                            cols=np.arange(p.shape[1]))
    raw, initial, n, _, step, info = sample_stack(scan, chart, voxel_um)
    if step != 1 or not np.array_equal(initial, p):
        raise ArithmeticError("Wrong chart scale")
    if np.mean(raw[:, :, 22:47] == 0) > .15:
        raise _Skip("missing CT")
    h = correction(raw, gap, p, n)
    return _supported(scan, p, n, gap, h, pitch, levels, info)


def _joint(scan, original, fill, pitch, voxel_um, levels):
    """Reuse the fit when testing two observation policies on the same scan."""
    base, known = _grid(original)
    filled, present = _grid(fill)
    if (base.shape != filled.shape or not known.any() or np.any(known & ~present)
            or not np.isfinite(pitch) or not 16. <= pitch <= 22.
            or not np.isfinite(voxel_um) or not 8. <= voxel_um <= 10.):
        raise ValueError("Check original, fill, pitch (16 to 22) and voxel size (8 to 10 µm)")
    if np.median(np.linalg.norm(base[known].astype(float)-filled[known], axis=1)) > .25*pitch:
        raise ValueError("Check original and fill registration")
    _check_shape(scan.shape)
    unchanged = base.copy()
    jobs = []
    review = {k: [] for k in levels}
    for i, (bounds, mask) in enumerate(components(known), 1):
        available = present[bounds][mask]
        if not available.any():
            continue
        row = dict(id=i, bbox_rc=[[int(s.start), int(s.stop)] for s in bounds],
                   vertices=int(mask.sum()))
        try:
            if not available.all():
                raise _Skip("partial fill omitted")
            unchanged[bounds][mask] = filled[bounds][mask]
            if row["vertices"] > 500 or max(mask.shape) > 36:
                raise _Skip("large gap")
            if any(s.start < 3 or s.stop+3 > d for s, d in zip(bounds, known.shape)):
                raise _Skip("short collar")
            sl = tuple(slice(s.start-3, s.stop+3) for s in bounds)
            gap = np.pad(mask, 3)
            if not np.all(known[sl] | gap):
                raise _Skip("incomplete collar")
            p = unchanged[sl].astype(float)
            accepted = _fit(scan, p, gap, pitch, voxel_um, levels)
            index = len(review[levels[0]])
            for k in levels:
                rec = dict(row, status="insufficient CT support")
                if k in accepted:
                    q, peak, info = accepted[k]
                    rec.update(info, status="refined")
                    rec["peak_rc"] = [int(y+s.start) for y, s in zip(peak, sl)]
                review[k].append(rec)
            if accepted:
                jobs.append((sl, gap, index, accepted))
        except _Skip as exc:
            for k in levels:
                review[k].append(dict(row, status=str(exc)))
    result = {}
    valid = (unchanged >= 0).all(-1)
    for k in levels:
        out = unchanged.copy()
        active = []
        for sl, gap, index, accepted in jobs:
            rec = review[k][index]
            if rec["status"] == "refined":
                active.append((sl, gap, rec))
                out[sl][gap] = accepted[k][0][gap]
        # Restoring a rejected fill changes which vertices are nearby.
        while active:
            _collisions(out, valid, active, .1*pitch)
            keep = []
            for sl, gap, rec in active:
                if rec["status"] == "refined":
                    keep.append((sl, gap, rec))
                else:
                    del rec["peak_rc"]
                    out[sl][gap] = unchanged[sl][gap]
            if len(keep) == len(active):
                break
            active = keep
        if not np.array_equal(out[known], base[known]):
            raise ArithmeticError("Original coordinates changed")
        result[k] = (out, valid, review[k])
    return result


def refit(scan, original, fill, *, pitch=20., voxel_um, support="strict"):
    """Return XYZ, validity and one decision per attempted enclosed gap.

    Complete proposals that fail the refit keep their supplied fill. There
    is no blanket assurance for that fill. Missing inputs use (-1,-1,-1).
    The compact policy assumes some enclosed zeros are clipped material.
    Only use a uint8 scan in the same XYZ frame as the two surfaces.
    """
    if support not in ("strict", "compact"):
        raise ValueError("Choose strict or compact CT support")
    k = 0 if support == "strict" else 2
    return _joint(scan, original, fill, pitch, voxel_um, (k,))[k]
