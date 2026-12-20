"""Sample the two raw acquisitions inside a previously screened patch of PHerc. 139."""

import numpy as np
from scipy.ndimage import gaussian_filter1d, label

from recto.stack.blocks import coordinates
from recto.stack.material import find_ridges

from .data import sample, source_mesh
from .fine import fine_zyx
from .panels import rays
from .physical import crossings
from .solver import area_map, grid


def patch_rays(v, f, q, rows, cols, stay):
    # Fixed after inspecting the largest component of the screening test.
    r0, c0, step = 124, 106, 8
    p, d, t, mask = rays(f, 150, 138, step=step, w=64, h=52)
    inner, outer = source_mesh(45, v)[0], source_mesh(47, v)[0]
    lo = crossings(p - 6 * d, d, np.full(len(p), 12.0), inner) - 6.0
    hi = crossings(p + d * (t - 6.0)[:, None], d, np.full(len(p), 12.0), outer) + t - 6.0
    ready = np.isfinite(lo) & np.isfinite(hi) & (lo + 6 < hi) & (hi - lo < 80)
    mask.flat[np.flatnonzero(mask)[~ready]] = False
    p = (p + d * np.where(ready, lo, 0)[:, None])[ready]
    d, t = d[ready], (hi - lo)[ready]
    z = crossings(p, d, t, q)
    selected = np.zeros(mask.shape, bool)
    for i, j in zip(rows[stay], cols[stay]):
        if not (r0 <= i < r0 + 52 and c0 <= j < c0 + 64):
            continue
        selected[(i - r0) * step : (i - r0 + 1) * step, (j - c0) * step : (j - c0 + 1) * step] = (
            True
        )
    reg, count = label(selected)
    if not count:
        raise ValueError("No screened patch in this window")
    target = reg == (1 + np.bincount(reg.ravel())[1:].argmax())
    return dict(p=p, d=d, t=t, z=z, mask=mask), target


def profiles(v, g, b, fine):
    p, d, t = b["p"], b["d"], b["t"]
    offsets = np.arange(-6.0, 86.0, 0.5)
    valid = np.ones(len(p), bool)
    if fine:
        u = fine_zyx(p)
        w = fine_zyx(p + d) - u
        for off in (-6.0, t[:, None] + 6.0):
            a = u + w * off
            valid &= ((a >= 1) & (a < np.array(g.shape) - 2)).all(1)
    else:
        u = p[:, ::-1]
        w = d[:, ::-1]
    ids = np.flatnonzero(valid)
    ids = ids[np.argsort(u[ids, 0])]
    cts = np.zeros((len(p), len(offsets)), np.float16)
    for k in range(0, len(ids), 16000):
        ix = ids[k : k + 16000]
        y, x = np.where(offsets[None, :] < (t[ix, None] + 6))
        j = ix[y]
        pos = u[j] + w[j] * offsets[x, None]
        xyz = np.ascontiguousarray(pos[:, ::-1])
        vals = coordinates(g, xyz) if fine else sample(v, "raw", xyz)
        cts[j, x] = vals.astype(np.float16)
    valid &= ((cts > 0) | (offsets[None, :] < 0) | (offsets[None, :] > t[:, None])).all(1)
    return dict(V=cts, valid=valid, X=offsets)


def bands(b, h):
    v = h["V"].astype(np.float32)
    y = gaussian_filter1d(v, 1.3, axis=1, mode="nearest")
    t, x, z = b["t"], h["X"], b["z"]
    rk = find_ridges(v, t, x, 90, 50, clear=6.0, sigma=0.65, minwidth=1.5)
    delta = np.abs(x[None, :] - z[:, None])
    gap = np.where(rk, delta, np.inf)
    near = np.min(gap, axis=1)
    peak = np.where(np.isfinite(near), x[gap.argmin(1)], np.nan)
    rival = (rk & (np.abs(x[None, :] - peak[:, None]) >= 6)).any(1)
    left = ((y >= 90) & (np.abs(x[None, :]) <= 3)).any(1)
    right = ((y >= 90) & (np.abs(x[None, :] - t[:, None]) <= 3)).any(1)
    return dict(
        valid=h["valid"] & np.isfinite(z),
        hit=near <= 4,
        close=near <= 2.4,
        peak=peak,
        rival=rival,
        both=left & right,
    )


def pieces(b, target, fine, raw):
    """Measure only complete subcells with all four outer edges passing."""
    m = b["mask"]
    z = b["z"]
    q = grid(m, b["p"] + b["d"] * np.where(np.isfinite(z), z, 0)[:, None], fill=-1)
    area = area_map(q) * 100.0
    delta_f = grid(m, fine["peak"] - z, fill=np.nan)
    delta_r = grid(m, raw["peak"] - z, fill=np.nan)

    def geometry(axis):
        return np.linalg.norm(np.diff(q, axis=axis), axis=-1) < 6

    def links(d, axis):
        return np.abs(np.diff(d, axis=axis)) <= 2

    def count(test, compare_raw):
        use = target & grid(m, test)
        keep = use[:-1, :-1] & use[1:, :-1] & use[1:, 1:] & use[:-1, 1:]
        for axis in (0, 1):
            good = geometry(axis) & links(delta_f, axis)
            if compare_raw:
                good &= links(delta_r, axis)
            if axis == 0:
                keep &= good[:, :-1] & good[:, 1:]
            else:
                keep &= good[:-1, :] & good[1:, :]
        weights = area * keep
        ids, n = label(keep)
        sizes = np.bincount(ids.ravel(), weights=weights.ravel())[1:]
        return [
            int(use.sum()),
            int(keep.sum()),
            round(float(weights.sum()), 5),
            int(n),
            round(float(sizes.max(initial=0)), 5),
        ]

    valid = raw["valid"] & fine["valid"]
    agree = valid & raw["hit"] & fine["hit"]
    full = agree & raw["both"] & fine["both"]
    unambiguous = full & ~raw["rival"] & ~fine["rival"]
    return dict(
        samples=int(target.sum()),
        valid=int(valid[target[m]].sum()),
        fine=count(valid & fine["hit"], False),
        native_hits=int((valid & raw["hit"] & target[m]).sum()),
        paired=count(agree, True),
        close=count(valid & raw["close"] & fine["close"], True),
        flanks=count(full, True),
        no_rival=count(unambiguous, True),
    )


def compare(v, g, f, q, r, c, stay):
    b, target = patch_rays(v, f, q, r, c, stay)
    fine = bands(b, profiles(v, g, b, True))
    raw = bands(b, profiles(v, g, b, False))
    return pieces(b, target, fine, raw)
