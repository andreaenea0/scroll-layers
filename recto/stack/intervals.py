"""Interpolate ordered stacks in the reference frame of two surrounding sheets."""

import numpy as np
from scipy import ndimage as ndi


def find_runs(raw, width):
    """M7 center candidates on the common native rays, where the first raw sample is -4."""
    ids, u = np.where(
        np.diff((raw > 0).astype("i1"), axis=1, prepend=np.int8(0), append=np.int8(0))
    )
    row = ids[::2]
    a, b = u[::2], u[1::2]
    z = (a + b) * 0.5 - 4.5
    use = (z >= 4.5) & (z <= width[row] - 4.5) & (b - a <= 14)
    row = row[use]
    values = z[use].astype("f4")
    count = np.bincount(row, minlength=len(width))
    rank = np.arange(len(row)) - (np.cumsum(count) - count)[row]
    profiles = np.full((len(width), max(int(count.max()), 1)), np.inf, "f4")
    profiles[row, rank] = values
    return profiles, count


def blur(mask, moment, sigma):
    data = np.zeros(mask.shape + moment.shape[1:], dtype="f4")
    data[mask] = moment
    return ndi.gaussian_filter(
        data, (sigma, sigma) + (0,) * (moment.ndim - 1), mode="constant", truncate=3.0
    )[mask]


def average(mask, offset, weight, sigma):
    data = np.stack((offset * weight, weight), axis=-1)
    result = blur(mask, data, sigma)
    return result[..., 0] / np.maximum(result[..., 1], 1e-5), result[..., 1]


def project(z, t):
    """Preserve ordering by a recursion from the two boundaries."""
    step = np.minimum(t / (1 + z.shape[1]), 4.5)
    y = z.copy()
    for j in range(z.shape[1]):
        left = 0 if j == 0 else y[:, j - 1]
        y[:, j] = np.minimum(np.maximum(z[:, j], left + step), t - (z.shape[1] - j) * step)
    return y


def zguess(mask, step, offset, w, sigma):
    """Fill fractional residuals from neighboring profiles with mass normalization."""
    sm, strength = average(mask, offset / step, w, sigma)
    return step * sm, strength


def endpoints(raw, t, mask):
    """Observe the mismatch between each supplied mesh and nearby M7 evidence."""
    n = len(t)
    off = np.arange(-4, 5, dtype="i4")
    start = np.column_stack([np.zeros(n), t])
    first = np.rint(start).astype("i4")
    sel = (
        raw[
            np.arange(n)[:, None, None],
            (first[..., None] + 4 + off[None, None]).clip(0, raw.shape[1] - 1),
        ]
        > 0
    )
    mass = sel.sum(axis=2)
    diff = (sel * off).sum(axis=2) / np.maximum(mass, 1) + first - start
    reliable = ((mass >= 2) & (mass <= 8) & (np.abs(diff) < 3.75)).astype("f4")
    mean, s = average(mask, diff.astype("f4"), reliable, 2.0)
    return mean * np.minimum(1, s / 0.25)


def trend(mask, width, raw, k):
    """Estimate fractional shifts at progressively shorter length scales."""
    levels = (13.0, 7.0, 3.0, 1.5, 1.1, 0.85)
    t = width.astype("f4")
    p, count = find_runs(raw, t)
    if p.shape[1] < k:
        p = np.pad(p, [(0, 0), (0, k - p.shape[1])], constant_values=np.inf)
    step = t[:, None] / (k + 1)
    rank = np.arange(1, k + 1, dtype="f4") / (k + 1)
    ref = t[:, None] * rank[None, :]
    z = p[:, :k]
    complete = (count == k) & (t > 7 * (k + 1))
    conf = complete.astype("f4")
    w = np.broadcast_to(conf[:, None], ref.shape).copy()
    offset = np.where(complete[:, None], z - ref, 0)
    rows = np.arange(len(t))[:, None]
    previous = ref
    for level, sigma in enumerate(levels):
        smooth, st = zguess(mask, step, offset, w, sigma)
        default = previous - ref if level else 0
        alpha = np.minimum(1, st / 0.18)
        pred = project(ref + alpha * smooth + (1 - alpha) * default, t)
        d = np.abs(p[:, None, :] - pred[:, :, None])
        j = np.argmin(d, axis=2)
        chosen = p[rows, j]
        radius = np.clip(step * 0.62, 5.0, 24.0)
        dist = np.abs(chosen - pred)
        if k > 1:
            same = j[:, 1:] == j[:, :-1]
            smaller = dist[:, 1:] < dist[:, :-1]
            conflict = np.zeros_like(j, dtype=bool)
            conflict[:, :-1] |= same & smaller
            conflict[:, 1:] |= same & ~smaller
            dist[conflict] = np.inf
        valid = dist < radius
        take = complete[:, None] & (abs(z - pred) < 1.50 * radius)
        chosen = np.where(take, z, chosen)
        valid |= take
        strength = 1.0 / (1.0 + 0.3 * (np.minimum(dist / radius, 1.0)) ** 4)
        scale = min(1.0, 1.45 / sigma)
        w = np.where(valid, strength, np.minimum(0.18, 0.4 * st)) * np.where(
            complete[:, None], 1.0, scale
        )
        value = np.where(valid, chosen, pred)
        offset = project(value, t) - ref
        previous = pred
    prior, _ = zguess(mask, step, offset, w, 0.9)
    q = project(ref + prior, t)
    return project(0.6 * (ref + offset) + 0.4 * q, t)


def stack(mask, t, raw, k):
    if (
        k not in (1, 2, 3)
        or mask.ndim != 2
        or mask.dtype != np.bool_
        or len(t) == 0
        or int(mask.sum()) != len(t)
        or raw.ndim != 2
        or len(raw) != len(t)
    ):
        raise ValueError("Check ray mask, profile count and number of hidden sheets")
    if (
        t.ndim != 1
        or not np.isfinite(t).all()
        or t.min() <= 0
        or raw.shape[1] < int(np.ceil(t.max())) + 8
    ):
        raise ValueError("Check ray widths and sample positions")
    rank = np.arange(1, k + 1, dtype="f4") / (k + 1)
    edge = endpoints(raw, t, mask)
    bias = edge[:, 0:1] * (1 - rank) + edge[:, 1:] * rank
    a = trend(mask, t, raw, k)
    return a, bias


def estimate(forward, backward, first, second, layers):
    """Combine two fits on ray bundles implementing surface() and intersect()."""
    a, shift = stack(forward.mask, forward.width, first, layers)
    b, _ = stack(backward.mask, backward.width, second, layers)
    depth = np.column_stack([forward.intersect(backward.surface(v)) for v in b.T[::-1]])
    delta = depth - a
    corrected = (
        a + np.where(abs(delta) < 14.0, 0.45 * delta, 0.0) - 0.60 * np.clip(shift, -2.5, 2.5) + 0.10
    )
    return project(corrected, forward.width), delta
