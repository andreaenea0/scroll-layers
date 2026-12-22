# SPDX-License-Identifier: MIT
"""Jointly trace adjacent turns on a polar chart by one ordered graph cut.

Angles advance along the target. Radii increase outward. All distances in voxels.
Input evidence and radial velocity must have one row per ray, with row zero at
the first mark. Each array spans one revolution only. No mesh or training data.
"""
import numpy as np
from scipy import ndimage as ndi
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import maximum_flow, breadth_first_order


def radial_velocity(direction, radii, rays):
    """Approximate dr per ray from Turn's doubled-angle tangent in the radial frame."""
    u, v = np.moveaxis(np.asarray(direction), -1, 0)
    amp = np.hypot(u, v)
    sine = np.sqrt(np.clip((amp - u) / (2 * amp + 1e-6), 0.01, 1))
    cot = v / (2 * amp * sine**2 + 1e-6)
    weight = ndi.gaussian_filter(amp, (1.1, 3.0), mode=("wrap", "nearest"))
    num = ndi.gaussian_filter(amp * np.clip(cot, -3, 3), (1.1, 3.0), mode=("wrap", "nearest"))
    return num * (2 * np.pi / rays) * radii / np.maximum(weight, 0.01)


def _cut(unary, base, velocity, period, first, last, step, pitch, min_gap, tv, gap_cost):
    # A variable selects one of K integer radii, base[i] + label[i], in bins.
    # Node (i,k) is in the source set iff label[i] >= k, k=1,...,K-1.
    n, k = unary.shape
    scale = 64
    hard = 1 << 26
    nodes = np.arange(2, 2 + n * (k - 1), dtype=np.int32).reshape(n, k - 1)
    arcs = []

    def add(a, b, weight):
        x, y, w = np.broadcast_arrays(a, b, weight)
        arcs.append(tuple(np.asarray(c, dtype=np.int32).ravel() for c in (x, y, w)))

    def at(row, threshold):
        # Thresholds outside a column are the fixed source (true) and sink (false).
        return np.where(
            threshold <= 0, 0, np.where(threshold >= k, 1, 2 + row * (k - 1) + threshold - 1)
        ).astype(np.int32)

    add(nodes[:, 1:], nodes[:, :-1], hard)
    for i, label in (first, last):
        if not 0 <= label < k:
            raise ValueError("A mark is outside its search band")
        if label:
            add(0, nodes[i, label - 1], hard)
        if label < k - 1:
            add(nodes[i, label], 1, hard)

    bins = np.arange(k, dtype=np.int32)
    left = np.arange(n - period, dtype=np.int32)[:, None]
    right = left + period

    def gap(a, b, distance, weight):
        # One-sided hinge weight * positive_part(x[a] + distance - x[b]).
        diff = base[b] - base[a] - distance
        src = at(a, diff + bins[1:])
        dst = nodes[b[:, 0]]
        use = src != 1
        add(src[use], dst[use], weight)
        # Account for the part of the hinge above the last label in column b.
        if weight == hard:
            v = at(a, diff + k)
            add(v[v != 1], 1, hard)
        else:
            unary[a[:, 0]] += (weight / scale) * np.maximum(0, bins - diff - (k - 1))

    gap(left, right, int(np.ceil(min_gap / step)), hard)
    if gap_cost:
        strength = max(1, round(gap_cost * scale * step))
        gap(left, right, round(0.55 * pitch / step), strength)
        gap(right, left, -round(1.65 * pitch / step), strength)

    # Displace each source column by the local angular motion field. A monotone
    # transfer F permits an exact cut for |label[i+1] - F(label[i])|.
    expected = bins + velocity[:-1] / step
    expected = np.maximum.accumulate(expected - 0.2 * bins, axis=1) + 0.2 * bins
    expected = np.rint(expected).astype(np.int32) + (base[:-1] - base[1:])[:, None]
    w = max(1, round(tv * scale * step))
    clipped = np.clip(expected, 0, k - 1)
    unary[:-1] += (w / scale) * np.abs(expected - clipped)
    expected = clipped
    row = np.arange(n - 1, dtype=np.int32)[:, None]
    lhs = (np.searchsorted((expected + k * row).ravel(), bins[1:] + k * row) - k * row).astype(np.int32)
    source = at(row, lhs)
    target = nodes[1:]
    add(source, target, w)
    add(target, source, w)

    delta = np.diff(np.rint(scale * unary).astype(np.int32), axis=1)
    nz = delta != 0
    d, point = delta[nz], nodes[nz]
    add(np.where(d < 0, 0, point), np.where(d < 0, point, 1), abs(d))
    size = nodes.size + 2
    i, j, w = (np.concatenate(part) for part in zip(*arcs))
    graph = coo_matrix((w, (i, j)), shape=(size, size)).tocsr()
    del i, j, w, arcs, source, lhs, d, delta, point, nz, expected, clipped
    ans = maximum_flow(graph, 0, 1, method="dinic")
    if ans.flow_value >= hard:
        raise ValueError("No feasible ordered path in the supplied search bands")
    residual = graph - ans.flow
    del ans, graph
    residual.eliminate_zeros()
    src = breadth_first_order(residual, 0, directed=True, return_predecessors=False)
    on = np.zeros(size, dtype=bool)
    on[src] = True
    return base + on[nodes].sum(1)


def trace(
    evidence,
    velocity,
    pilot,
    ends,
    *,
    radius0=0,
    step=2,
    half_width=64,
    pitch=24,
    outward=True,
    min_gap=4,
    tv=0.45,
    gap_cost=0.04,
    neighbors=True
):
    """Return target radii and neighboring continuation diagnostics.

    evidence[R,W] is a gain in [0,1] per ray and native radial voxel.
    velocity[R,W] is signed outward displacement per ray at the same samples.
    pilot[T] (R<T<2R) only places the search band. ends[2] are the two radii.
    No extra mark or fixed pitch pins are used. With neighbors=False only
    the target is solved, preserving the same objective and overlap constraints.
    """
    pilot = np.asarray(pilot, dtype=float)
    ends = np.asarray(ends, dtype=float)
    period, width = evidence.shape
    if not (period < len(pilot) < 2 * period and velocity.shape == evidence.shape):
        raise ValueError("Expected one revolution plus a partial turn")
    if not outward:
        rad, info = trace(
            evidence[:, ::-1],
            -velocity[:, ::-1],
            -pilot,
            -ends,
            radius0=1 - radius0 - width,
            step=step,
            half_width=half_width,
            pitch=pitch,
            min_gap=min_gap,
            tv=tv,
            gap_cost=gap_cost,
            neighbors=neighbors,
        )
        return -rad, info
    center = np.r_[pilot[:period] - pitch, pilot, pilot[-period:] + pitch] if neighbors else pilot.copy()
    lo = period if neighbors else 0
    hi = lo + len(pilot) - 1
    center[[lo, hi]] = ends
    half = int(np.ceil(half_width / step))
    base = np.rint(center / step).astype(np.int32) - half
    bins = np.arange(2 * half + 1, dtype=np.int32)
    x = step * (base[:, None] + bins) - int(radius0)
    ray = np.arange(len(center), dtype=np.int32)[:, None] % period
    col = np.clip(x, 0, width - 1)
    unary = -np.clip(evidence[ray, col], 0, 1).astype("f")
    unary[(x < 0) | (x >= width)] = 5
    v = velocity[ray, col].astype("f")
    if not (np.isfinite(unary).all() and np.isfinite(v).all()):
        raise ValueError("Nonfinite chart")
    idx = np.rint(ends / step).astype(int) - base[[lo, hi]]
    path = step * _cut(
        unary, base, v, period, (lo, idx[0]), (hi, idx[1]), step, pitch, min_gap, tv, gap_cost
    )
    spacing = path[period:] - path[:-period]
    if spacing.min() < min_gap:
        raise ValueError("Ordering failed")
    out = path[lo : hi + 1].astype(float)
    out[[0, -1]] = ends
    return out, dict(
        min_gap=int(spacing.min()),
        max_gap=int(spacing.max()),
        boundary=int((np.abs(path - center) >= half_width - 1).sum()),
        max_step=float(abs(np.diff(out)).max()),
    )


def image_velocity(image):
    """Local dr per ray when no CT tangent field is supplied."""
    modes = ("wrap", "nearest")
    coarse = ndi.gaussian_filter(np.asarray(image, dtype="f"), (0.75, 1.0), mode=modes)
    dt, dx = np.gradient(coarse)

    def smooth(a):
        return ndi.gaussian_filter(a, (2.5, 4.0), mode=modes)

    return -smooth(dt * dx) / (smooth(dx * dx) + 0.00003)


def joint(
    evidence,
    pilot,
    ends,
    *,
    radius0=0,
    velocity=None,
    stride=4,
    half_width=64,
    pitch=24,
    outward=True,
    neighbors=True,
    min_gap=4,
    tv=0.35,
    gap_cost=0.04
):
    """Follow one spiral jointly with its inner and outer continuations.

    evidence[R,W] is a CT or M7 ridge gain in [0,1] at native integer radii
    radius0 + arange(W). Use one revolution starting at the first marked ray.
    pilot[T] contains the rough initial path in native radii, R < T < 2*R.
    ends[2] are the only fixed radii. velocity is optional signed dr per ray,
    positive outward. Returns radii on the original T rays and diagnostics.

    A knot every few rays integrates weak local slopes before rounding to
    integer voxels. Both marked rays are included exactly. Piecewise linear
    interpolation between shared angular knots preserves separation.
    """
    image = np.asarray(evidence, dtype="f")
    pilot = np.asarray(pilot, dtype=float)
    period, width = image.shape
    if not (period < len(pilot) < 2 * period and 1 <= stride < period):
        raise ValueError("Check pilot length and stride")
    velocity = image_velocity(image) if velocity is None else np.asarray(velocity, dtype="f")
    if velocity.shape != image.shape:
        raise ValueError("Velocity and evidence must use the same polar chart")
    last = len(pilot) - 1 - period
    index = np.unique(np.r_[np.arange(0, period, stride), last])
    stops = np.r_[index[1:], period]
    coarse = np.empty((len(index), width), dtype="f")
    displacement = np.empty_like(coarse)
    radial = np.arange(width, dtype=float)
    for k, (start, stop) in enumerate(zip(index, stops)):
        y = radial.copy()
        gain = np.zeros(width)
        for i in range(start, stop):
            gain += np.interp(y, radial, image[i])
            y += np.interp(y, radial, velocity[i])
        coarse[k] = gain / (stop - start)
        displacement[k] = y - radial
    sample = np.r_[index, index[index <= last] + period]
    knots, info = trace(
        coarse,
        displacement,
        pilot[sample],
        ends,
        radius0=radius0,
        step=1,
        half_width=half_width,
        pitch=pitch,
        outward=outward,
        min_gap=min_gap,
        tv=tv,
        gap_cost=gap_cost,
        neighbors=neighbors,
    )
    result = np.interp(np.arange(len(pilot)), sample, knots)
    dz = (result[period:] - result[:-period]) * (1 if outward else -1)
    info.update(min_target_gap=float(dz.min()), max_step=float(abs(np.diff(result)).max()))
    return result, info
