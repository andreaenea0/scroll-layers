# SPDX-License-Identifier: MIT
"""Trace a cracked packet of layers by transporting profiles along moving normals.

The coarse graph comes from the same L2 scan and one native click. A line
integral of missing CT density finds a transverse fault. Remove links crossing
the crack, transport evidence between local 3-D normals on either side, and
fit a displacement on the resulting graph. Only one depth is returned per
camera ray, so this cannot represent a second overhanging sheet.
"""
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi, sparse
from scipy.sparse.linalg import spsolve

from . import ribbon_graph as graph, ribbon_click as click


def fault(ct, origin, scale, frame, h):
    """Estimate the strongest air fissure in the chart, in pitch-4 pixels."""
    base = (frame.mesh(h) - origin) / scale
    shift = np.arange(-16, 17)[:, None] * frame.axes[2]
    m = np.empty(h.shape, dtype="f4")
    for start in range(0, len(h), 24):
        sl = slice(start, start + 24)
        q = base[sl, :, None, :] + shift
        a = ndi.map_coordinates(ct, np.moveaxis(q, -1, 0), order=1, mode="nearest", output="f4")
        m[sl] = a.mean(-1)
    score = ndi.gaussian_filter(m, (9, 3)) - ndi.gaussian_filter(m, (1, 3))

    # Integrate positive responses along slanted lines. Ignore samples
    # where that line falls outside the chart.
    x = np.arange(m.shape[1])
    y = np.arange(len(m))[:, None]
    dx = x - x[-1] / 2
    best, line = -1.0, None
    for slope in np.linspace(-0.6, 0.6, 121):
        k = y + np.rint(slope * dx).astype(int)
        v = score[np.clip(k, 0, len(m) - 1), x]
        v[(k < 0) | (k >= len(m))] = 0
        z = np.clip(v - 3, 0, 20).sum(1)
        j = int(z.argmax())
        if z[j] > best:
            best, line = z[j], j + slope * dx
    amp = np.max(np.stack([ndi.map_coordinates(score, [line + d, x], order=1) for d in range(-5, 6)]), 0)
    active = np.flatnonzero(ndi.gaussian_filter1d(amp, 8) > 9)
    # This model allows one fault connected to the nearest side.
    if len(active) < 32 or active[-1] - active[0] < len(x) / 8:
        return line, np.zeros(len(x), bool)
    extent = (x <= active[-1]) if active[0] < x[-1] - active[-1] else (x >= active[0])
    return line, extent


def integrate(vy, vx, wy, wx, cut, tie):
    """Weighted least squares on the cut grid. A tiny ridge fixes the gauge."""
    rows, cols = len(vx), vy.shape[1]
    line, extent, height = cut
    x = np.linspace(0, len(line) - 1, cols)
    yy = np.linspace(0, height - 1, rows)
    # Interpolate the crack in the coarse grid. Never smooth across a cut.
    side = yy[:, None] >= np.interp(x, np.arange(len(line)), line)
    active = np.interp(x, np.arange(len(line)), extent) > 0.5
    cy = (side[1:] != side[:-1]) & active
    cx = (side[:, 1:] != side[:, :-1]) & active[1:] & active[:-1]
    ids = np.arange(rows * cols).reshape(rows, cols)
    i = np.r_[ids[:-1].ravel(), ids[:, :-1].ravel()]
    j = np.r_[ids[1:].ravel(), ids[:, 1:].ravel()]
    w = np.r_[wy.ravel(), wx.ravel()].astype(float)
    w = np.where(w > 0, np.maximum(w, 0.12 if tie > 0 else 0.02), 0)
    w[np.r_[cy.ravel(), cx.ravel()]] = 0
    q = w * np.r_[vy.ravel(), vx.ravel()]
    A = sparse.coo_matrix(
        (np.r_[w, w, -w, -w], (np.r_[i, j, i, j], np.r_[i, j, j, i])), shape=(ids.size, ids.size)
    ).tocsr()
    A.setdiag(A.diagonal() + max(tie, 1.0e-8))
    b = np.bincount(j, weights=q, minlength=ids.size) - np.bincount(i, weights=q, minlength=ids.size)
    u = spsolve(A, b, permc_spec="MMD_AT_PLUS_A")
    return u.reshape(rows, cols).astype("f4")


def normal_motion(ct, origin, scale, frame, h, cut, pitch, *, local=False):
    """Sample physical depth along the current *local* unit normal."""
    span, radius, sigma, search, tie = (40, 12, 14, 3, 0.003) if local else (104, 40, 20, 4, 0.0)
    axes = frame.axes.astype("f4")
    center = (frame.center - origin) / scale
    shape = np.rint((np.array(h.shape) - 1) * 4 / pitch).astype(int) + 1
    u, v = np.meshgrid(
        *(np.linspace(l, t, n, dtype="f4") for l, t, n in zip(frame.lo, frame.uv[-1, -1], shape)),
        indexing="ij"
    )
    z = click.resize(h, shape)
    p = (
        center
        + u[..., None] * axes[0] / scale
        + v[..., None] * axes[1] / scale
        + z[..., None] * axes[2] / scale
    ).astype("f4")
    dy, dx = np.gradient(ndi.gaussian_filter(z.astype("f4"), 20 / pitch), pitch)
    mag = np.sqrt(1 + dy * dy + dx * dx)
    normal = axes[2] - dy[..., None] * axes[0] - dx[..., None] * axes[1]
    normal /= mag[..., None]
    d = np.arange(-span, span + 1, scale, dtype="f4")
    q = p[:, :, None, :] + d[:, None] * (normal[:, :, None, :] / scale)
    a = ndi.map_coordinates(ct, np.moveaxis(q, -1, 0), order=1, mode="nearest", output="f4")
    del q
    a -= ndi.gaussian_filter1d(a, 12 / scale, axis=-1, mode="nearest")

    def relative(axis):
        vel, corr = graph.shift(a, axis, search, scale, radius, sigma / pitch, prior=0.03, gain=0.0)
        return vel, np.clip((corr - 0.1) / 0.5, 0, 1)

    y, wy = relative(0)
    x, wx = relative(1)
    # First-order projection back to a graph at fixed camera coordinates.
    return click.resize(integrate(y, x, wy, wx, cut, tie) * mag, h.shape)


def estimate(ct, origin, scale, cfg, initial=None, rounds=2, *, cut_links=True, details=False):
    if scale != 4 or ct.ndim != 3 or ct.dtype != np.uint8:
        raise ValueError("Quarter-scale uint8 ZYX CT required")
    if set(cfg) != {"center", "axes", "lo", "hi", "marks"} or np.shape(cfg["marks"]) != (1, 3):
        raise ValueError("One native mark and the fixed camera required")
    if initial is None:
        initial = click.estimate(ct, origin, scale, cfg)
    frame, f8 = graph.Frame(cfg, 4), graph.Frame(cfg, 8)
    if initial.shape != frame.shape or not np.isfinite(initial).all():
        raise ValueError("Invalid one-click graph")
    line, extent = fault(ct, origin, scale, frame, initial)
    if not cut_links:
        extent = np.zeros_like(extent)
    cut = line, extent, frame.shape[0]

    def candidate(pitch):
        delta = normal_motion(ct, origin, scale, frame, initial, cut, pitch)
        # The click often lies at the tip of a fissure. Set the global gauge
        # using a neighborhood, then enforce the single mark exactly locally.
        shift = graph.interp(ndi.gaussian_filter(delta, 35), frame.mc)[0]
        return graph.fix(frame, initial + delta - shift).astype("f4")

    v = np.mean([candidate(p) for p in (15, 16, 19)], axis=0)
    g = click.lock(ct, origin, scale, f8, v)
    for _ in range(rounds):
        v = g
        for _ in range(3):
            off = normal_motion(ct, origin, scale, frame, v, cut, 9, local=True)
            v = graph.fix(frame, v + 0.8 * off).astype("f4")
        g = click.lock(ct, origin, scale, f8, v)
    h = graph.fix(frame, ndi.gaussian_filter(0.65 * g + 0.35 * v, 2.0)).astype("f4")
    if details:
        return h, line, extent
    return h


def mask(shape, line, extent):
    """False at the candidate fracture and one additional row on each side."""
    return ~(extent[None, :] & (np.abs(np.arange(shape[0])[:, None] - line[None, :]) <= 1.5))


def cli():
    import argparse
    import json
    from . import ribbon_scan as src

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--lower", action="store_true")
    args = parser.parse_args()
    if args.out.exists():
        raise FileExistsError(args.out)
    args.cache.mkdir(exist_ok=True, parents=True)
    src.BOX["lower"] = ((3584, 2560, 2048), (5120, 4608, 5120))
    k = "lower" if args.lower else "top"
    src.init(args.cache, k)
    cfg = click.setup(args.lower)
    data = src.load(args.cache, k)
    before = click.estimate(*data, cfg)
    after, line, span = estimate(*data, cfg, before, details=True)
    control = estimate(*data, cfg, before, cut_links=False)
    args.out.mkdir(parents=True)
    (args.out / "camera.json").write_text(json.dumps(cfg, indent=2))
    for name, value in [
        ("before", before),
        ("uncut", control),
        ("after", after),
        ("review", ~mask(after.shape, line, span)),
    ]:
        np.save(args.out / (name + ".npy"), value, allow_pickle=False)


if __name__ == "__main__":
    cli()
