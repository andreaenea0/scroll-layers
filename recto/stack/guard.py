"""Leave a gap wherever the candidate crosses a test segment at distinct depths."""

import numpy as np

from recto.stack.atlas_eval import Collector
from recto.stack.ridge_eval import dense_rays
from recto.winding.solver import faces, incident


def inspect(ctx, q, size):
    hits = ctx.read(q)
    ray, z = hits["ray"], hits["depth"]
    lo = np.full(size, np.inf)
    hi = np.full(size, -np.inf)
    np.minimum.at(lo, ray, z)
    np.maximum.at(hi, ray, z)
    # A shared edge can produce several hits at the same depth.
    multiple = hi - lo > 0.01
    bad = np.zeros(q.shape[:2], bool)
    bad.ravel()[hits["face"][multiple[ray]] // 2] = True
    return incident(bad[:-1, :-1]), dict(
        crossed=int(np.isfinite(lo).sum()), multiple=int(multiple.sum())
    )


def remove(ctx, q, size):
    cut, before = inspect(ctx, q, size)
    out = q.copy()
    out[cut] = -1
    out[~incident(faces(out))] = -1
    _, after = inspect(ctx, out, size)
    if after["multiple"]:
        raise ValueError("A repeated crossing survived")
    return out, dict(rays=size, before=before, after=after, removed_corners=int(cut.sum()))


def guard(f, q):
    """Use only the two flanks and the predicted surface. No reference patches."""
    g = dense_rays(f)
    ctx = Collector(g["p"], g["d"], g["t"], output=True)
    try:
        return remove(ctx, q, len(g["t"]))
    finally:
        ctx.close()
