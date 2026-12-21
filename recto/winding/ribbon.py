"""Short-range two-sheet tracing on a small stack of resampled CT sections.

The axes of a strip are (nearby plane, step, depth). The input clicks are
depth indices at step zero of the central plane. The local geometry and the
intensity model here are for PHerc. 332 in native voxels and byte-range CT.
"""

import numpy as np
from scipy import ndimage as ndi


def _blur(a, sigma):
    return ndi.gaussian_filter(a, sigma, mode="nearest", truncate=3.0)


def _average(n, spread, sigma):
    w = np.exp(-0.5 * ((np.arange(n) - n // 2) / spread) ** 2).astype("f")
    w /= w.sum()

    def average(data):
        return _blur(np.tensordot(w, data, axes=1), sigma)

    return average


def _slopes(stack):
    # Unit-gradient votes prevent a single bright air interface in the
    # neighborhood from dictating the direction on both adjacent sheets.
    z, t, x = np.gradient(_blur(stack, 0.6))
    weight = 1.0 / (x * x + t * t + z * z + 10.0)

    def slope(sigma):
        avg = _average(len(stack), 2.5, sigma)
        xx, tt, zz = (avg(a * a * weight) for a in (x, t, z))
        xt, xz, tz = avg(x * t * weight), avg(x * z * weight), avg(t * z * weight)
        xx += 0.01
        # Power iteration in the chart normal = (v, u, 1) in (z,t,x).
        # A level line on the central plane then has slope dx/dt = -u.
        u, v = np.zeros_like(xx), np.zeros_like(xx)
        for _ in range(5):
            divisor = np.maximum(xx + xt * u + xz * v, 0.01)
            a, b = xt + tt * u + tz * v, xz + tz * u + zz * v
            u, v = np.clip(a / divisor, -1.2, 1.2), np.clip(b / divisor, -1.2, 1.2)
        return -u

    return slope((5.0, 6.0)), slope((2.0, 3.0))


def _response(stack):
    # Removing the component explained by local depth change compares
    # along-strip and transverse texture even when the sheet is tilted.
    image = _blur(stack, 0.7)
    z, t, x = np.gradient(image)
    avg = _average(len(stack), 2.0, (1.3, 1.0))
    xx = avg(x * x)
    along = avg(t * t) - avg(x * t) ** 2 / (xx + 4.0)
    across = avg(z * z) - avg(x * z) ** 2 / (xx + 4.0)
    anisotropy = np.log((across + 4.0) / (along + 4.0))
    intensity = (avg(image) - 70.0) / 30.0
    response = (
        (np.sqrt(xx) - 12.0) / 7.0
        + 0.5 * anisotropy
        + 0.04 * avg(x)
        + np.clip(intensity, -1.0, 0.8)
    )
    return intensity, response


def _transport(slope, marks, span):
    depth = np.arange(slope.shape[1])
    path = np.empty((len(slope), 2))
    path[0] = marks
    for k, v in enumerate(0.5 * (slope[1:] + slope[:-1]), start=1):
        p = path[k - 1]
        halfway = p + 0.5 * np.interp(p, depth, v)
        speed = np.interp(halfway, depth, v)
        center = p.mean() + speed.mean()
        width = p[1] - p[0] + speed[1] - speed[0]
        width = max(3.0, 0.98 * width + 0.02 * span[k])
        path[k] = center - 0.5 * width, center + 0.5 * width
    return path


def _sample(field, depth):
    # depth contains one or more sample coordinates per row.
    x = np.clip(depth, 0.0, field.shape[1] - 1.0001)
    i = x.astype(np.intp)
    w = x - i
    row = np.arange(len(field)).reshape((-1,) + (1,) * (depth.ndim - 1))
    return ((1.0 - w) * field[row, i] + w * field[row, i + 1]).astype("f")


def _similarity(intensity, positions, exterior):
    # The state with zero correction follows the transported initial marks.
    radius = 7 if exterior else 5
    offsets = np.arange(-radius, radius + 1)
    windows = _sample(intensity, positions[..., None] + offsets)
    if exterior:
        # Retain only the flank facing away from the contact, with one
        # sample of overlap, irrespective of the user's click order.
        keep = (np.array([-1.0, 1.0])[:, None] * offsets >= -1.0)[:, None, :]
        windows -= (windows * keep).sum(-1, keepdims=True) / keep.sum(-1, keepdims=True)
        windows *= keep
    else:
        np.clip(windows, -1.0, 1.0, out=windows)
        windows -= windows.mean(-1, keepdims=True)
    windows /= np.sqrt((windows**2).sum(-1, keepdims=True) + 0.2)
    middle = positions.shape[-1] // 2
    template = windows[:4, :, middle : middle + 1].mean(0)
    return np.sum(windows * template, axis=-1)


def _posterior(guide, slope, intensity, response, span, mix, paired=True):
    # Track two *corrections* relative to the transported paths. Separable
    # motion kernels allow exact forward/backward sums in the 19 x 19 grid.
    corrections = np.arange(-9, 10, dtype="f")
    zero = len(corrections) // 2
    positions = guide[..., None] + corrections
    valid = (positions >= 0.0) & (positions <= slope.shape[1] - 1.0)
    full = _similarity(intensity, positions, exterior=False)
    flank = _similarity(intensity, positions, exterior=True)
    rho = mix[:, None, None]
    score = _sample(response, positions) + 4.0 * rho * full + 2.0 * (1.0 - rho) * flank
    score -= 0.5 * (corrections / 2.5) ** 2
    separation = positions[:, 1, None, :] - positions[:, 0, :, None]
    joint = score[:, 0, :, None] + score[:, 1, None, :]
    allowed = valid[:, 0, :, None] & valid[:, 1, None, :]
    if paired:
        joint -= 0.5 * ((separation - span[:, None, None]) / 3.0) ** 2
        allowed &= separation >= 2.0
    allowed[0, zero, zero] = True
    if not allowed.any((1, 2)).all():
        raise ValueError("The transported pair left the strip. Recenter or widen the crop.")
    joint[~allowed] = -np.inf
    likelihood = np.exp(0.1 * (joint - joint.max((1, 2), keepdims=True)))

    v = _sample(slope, positions)
    rel = v - v[..., zero : zero + 1]
    drift = 0.25 * (rel[1:] + rel[:-1])
    step = corrections[None, :] - corrections[:, None]
    kernel = np.exp(-0.5 * ((step - drift[..., None]) / 0.55) ** 2)
    kernel /= kernel.sum(-1, keepdims=True)
    left, right = kernel[:, 0], kernel[:, 1]

    def normalize(a):
        total = a.sum()
        if not total > 0.0:
            raise ValueError("No continuous pair in the strip. Recenter or widen the crop.")
        return a / total

    forward = np.zeros_like(likelihood)
    forward[0, zero, zero] = 1.0
    for k in range(1, len(guide)):
        prior = left[k - 1].T @ forward[k - 1] @ right[k - 1]
        forward[k] = normalize(prior * likelihood[k])
    backward = np.ones_like(forward[0])
    mean, std = np.empty_like(guide), np.empty_like(guide)
    for k in range(len(guide) - 1, -1, -1):
        joint = normalize(forward[k] * backward)
        marginal = np.stack((joint.sum(1), joint.sum(0)))
        mean[k] = marginal @ corrections
        std[k] = np.sqrt((marginal * (corrections - mean[k, :, None]) ** 2).sum(1))
        if k:
            message = backward * likelihood[k]
            backward = normalize(left[k - 1] @ message @ right[k - 1].T)
    return guide + mean, std


def track_ct(strip, start, *, center=0.5, details=False, paired=True):
    """Return a (steps, 2) array of depth indices in the original click order.

    Use a stack of byte-range CT strips (odd planes, steps, depths), preferably
    9 neighboring sections at unit pitch with room on both sides. Input marks
    are two depth indices in the first profile of the middle plane. Depth must
    increase in the same radial direction as the source PHerc. 332 strips.

    The default models one contact near the middle of a window with separated
    ends. Set center to another fraction in (0,1) for an off-center contact,
    or None to remove the temporal contact prior. No endpoint mark is used.
    With details=True also return the guide and marginal standard deviations
    of the corrections. These omit uncertainty in the guide itself.
    paired=False is an ablation that makes corrections independent after
    computing the same coupled guide. It may return intersecting traces.
    """
    stack = np.asarray(strip, dtype="f")
    marks = np.asarray(start, dtype=float)
    if (
        stack.ndim != 3
        or len(stack) < 3
        or len(stack) % 2 == 0
        or stack.shape[1] < 4
        or stack.shape[2] < 4
        or not np.isfinite(stack).all()
    ):
        raise ValueError("Expected finite CT (odd planes >= 3, steps >= 4, depths >= 4)")
    if stack.min() < 0.0 or stack.max() > 255.0 or stack.max() <= 1.0:
        raise ValueError("Expected byte-range CT, approximately 40 for air")
    if (
        marks.shape != (2,)
        or not np.isfinite(marks).all()
        or marks.min() < 0.0
        or marks.max() > stack.shape[2] - 1
        or np.ptp(marks) < 2.0
    ):
        raise ValueError("Two in-range depth indices at least two samples apart are required")
    order = np.argsort(marks)
    marks = marks[order]
    t = np.linspace(0.0, 1.0, stack.shape[1])
    if center is None:
        phase = mix = np.full_like(t, 0.5)
        span = np.full_like(t, 12.0)
    else:
        if not 0.0 < center < 1.0:
            raise ValueError("center must be None or a fraction strictly between 0 and 1")
        phase = np.where(t < center, (center - t) / center, (t - center) / (1.0 - center))
        mix = phase**2
        span = 8.0 + 8.0 * phase**0.7

    wide, local = _slopes(stack)
    coarse = _transport(wide, marks, 8.0 + 8.0 * phase)
    fine = _transport(local, marks, 8.0 + 8.0 * phase)
    # Broad-support motion transports the midpoint through missing material.
    # The relative motion needs narrower support as two sheets approach.
    gap = phase * np.diff(coarse, axis=1)[:, 0] + (1.0 - phase) * np.diff(fine, axis=1)[:, 0]
    guide = coarse.mean(1, keepdims=True) + gap[:, None] * np.array([-0.5, 0.5])
    guide[0] = marks
    result, std = _posterior(guide, wide, *_response(stack), span, mix, paired)
    if details:
        return result[:, order], {"guide": guide[:, order], "std": std[:, order]}
    return result[:, order]
