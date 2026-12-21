"""Symmetric, four-mark CT tracing for short contacts in PHerc. 332."""

import numpy as np

from .ribbon import _response, _sample, _similarity, _slopes, _transport


def _check(strip, start, end):
    s = np.asarray(strip, dtype=np.float32)
    if (
        s.ndim != 3
        or len(s) < 3
        or len(s) % 2 == 0
        or min(s.shape[1:]) < 4
        or not np.isfinite(s).all()
    ):
        raise ValueError("Expected finite CT (odd planes >= 3, steps >= 4, depths >= 4)")
    if s.min() < 0.0 or not 1.0 < s.max() <= 255.0:
        raise ValueError("Expected byte-range CT with air near 40")
    marks = np.asarray([start, end], dtype=float)
    if (
        marks.shape != (2, 2)
        or not np.isfinite(marks).all()
        or marks.min() < 0.0
        or marks.max() > s.shape[2] - 1
    ):
        raise ValueError("Use two in-range depth indices at each end")
    order = np.argsort(marks[0])
    marks = marks[:, order]
    if (marks[:, 1] - marks[:, 0] < 2.0).any():
        raise ValueError("Mark the same two sheets in the same order, at least two samples apart")
    return s, marks[0], marks[1], order


def _geometry(t, start, end, center, contact_gap):
    if center is None:
        # A broad depth prior without any privileged contact location.
        return tuple(np.full_like(t, f) for f in (12.0, 12.0, 4.0, 1.0, 0.5))
    if not 0.0 < center < 1.0 or not 2.0 <= contact_gap <= min(np.ptp(start), np.ptp(end)):
        raise ValueError(
            "Use an interior center fraction and a contact gap between 2 and the smaller end gap"
        )
    signed = np.where(t < center, (t - center) / center, (t - center) / (1.0 - center))
    distance = np.abs(signed)
    taper = np.minimum(1.0, 2.0 * distance)
    # Linear change in expected sheet separation on each side of the
    # constriction. The prior has substantial slack away from the contact.
    gap = contact_gap + distance * (
        np.where(signed < 0.0, np.ptp(start), np.ptp(end)) - contact_gap
    )
    return 8.0 + 8.0 * distance, gap, 1.0 + 3.0 * taper, taper, distance**2


def _guide(wide, fine, start, end, t, span, gap, taper):
    def transport(slope):
        a = _transport(slope, start, span)
        b = _transport(-slope[::-1], end, span[::-1])[::-1]
        return (1.0 - t[:, None]) * a + t[:, None] * b

    midpoint = transport(wide).mean(axis=1)
    local = transport(fine)
    width = gap + taper * (local[:, 1] - local[:, 0] - gap)
    path = midpoint[:, None] + width[:, None] * np.array([-0.5, 0.5])
    path[0], path[-1] = start, end
    return path


def _observations(positions, displacement, intensity, response, t, mix, gap, spread):
    def both(exterior):
        a = _similarity(intensity, positions, exterior)
        b = _similarity(intensity[::-1], positions[::-1], exterior)[::-1]
        return (1.0 - t[:, None, None]) * a + t[:, None, None] * b

    w = mix[:, None, None]
    score = _sample(response, positions) + 4.0 * w * both(False) + 2.0 * (1.0 - w) * both(True)
    score -= 0.5 * (displacement / 4.0) ** 2
    width = positions[:, 1, None, :] - positions[:, 0, :, None]
    joint = score[:, 0, :, None] + score[:, 1, None, :]
    joint -= 0.5 * ((width - gap[:, None, None]) / spread[:, None, None]) ** 2
    valid = (positions >= 0.0) & (positions <= response.shape[1] - 1)
    allowed = valid[:, 0, :, None] & valid[:, 1, None, :] & (width >= 2.0)
    if not allowed.any((1, 2)).all():
        raise ValueError("Transported sheets left the strip. Widen or recenter the crop.")
    joint[~allowed] = -np.inf
    return np.exp(0.04 * (joint - joint.max((1, 2), keepdims=True)))


def _transitions(slope, positions):
    # These are symmetric edge potentials. Reversing time negates both
    # displacement and velocity. Normalizing each source row independently
    # would break this property when adjacent paths converge.
    speed = _sample(slope, positions)
    velocity = 0.5 * (speed[:-1, :, :, None] + speed[1:, :, None, :])
    step = positions[1:, :, None, :] - positions[:-1, :, :, None]
    log_k = -0.5 * ((step - velocity) / 0.4) ** 2
    return np.exp(log_k - log_k.max((-1, -2), keepdims=True))


def _bridge(edge, evidence, displacement):
    """Sum over ordered pairs of paths constrained to both marked ends."""

    def unit(p):
        total = p.sum()
        if not total > 0.0:
            raise ValueError(
                "No continuous pair in the search range. Shorten or reorient the strip."
            )
        return p / total

    forward = np.zeros_like(evidence)
    anchor = len(displacement) // 2
    forward[0, anchor, anchor] = 1.0
    for k, (a, b) in enumerate(edge, start=1):
        forward[k] = unit((a.T @ forward[k - 1] @ b) * evidence[k])
    backward = forward[0].copy()
    mean = np.empty((len(evidence), 2))
    sd = np.empty_like(mean)
    for k in range(len(evidence) - 1, -1, -1):
        pair = unit(forward[k] * backward)
        margins = np.stack((pair.sum(axis=1), pair.sum(axis=0)))
        mean[k] = margins @ displacement
        sd[k] = np.sqrt((margins * (displacement - mean[k, :, None]) ** 2).sum(axis=1))
        if k:
            a, b = edge[k - 1]
            backward = unit(a @ (backward * evidence[k]) @ b.T)
    return mean, sd


def track_span(strip, start, end, *, center=0.5, contact_gap=6.0, details=False):
    """Trace two neighboring sheets between corresponding pairs of CT marks.

    strip is (odd number of nearby planes, steps, depths), preferably nine
    planes with unit pitch and the original PHerc. 332 radial convention.
    start and end are central-plane depth indices at the first and last row.
    The result has shape (steps, 2) in the original order of the marks.

    center is an approximate contact location as a fraction of the interval.
    contact_gap is the expected center-to-center sheet distance there in
    voxels, used as a soft prior. With center=None, omit the narrowing prior.
    With details=True also return a dict containing the transported guide
    and local posterior standard deviations conditional on that guide.
    """
    stack, first, last, order = _check(strip, start, end)
    t = np.linspace(0.0, 1.0, stack.shape[1])
    span, gap, spread, taper, mix = _geometry(t, first, last, center, contact_gap)
    broad, fine = _slopes(stack)
    guide = _guide(broad, fine, first, last, t, span, gap, taper)
    displacement = np.arange(-9.0, 10.0)
    positions = guide[..., None] + displacement
    evidence = _observations(positions, displacement, *_response(stack), t, mix, gap, spread)
    edge = _transitions(0.75 * fine + 0.25 * broad, positions)
    shift, std = _bridge(edge, evidence, displacement)
    trace = (guide + shift)[:, order]
    if details:
        return trace, {"guide": guide[:, order], "std": std[:, order]}
    return trace
