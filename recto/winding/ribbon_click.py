# SPDX-License-Identifier: MIT
"""One-click CT-only chart tracing by inter-layer transport and signed face locking.

The only inputs to estimate() are the L2 CT, its transform, one point and a
fixed chart camera. The two coarse spacings recover coherent long-range drift
from relative motion of nearby layers. A short-range screened solve alternates
with local signed density-edge registration to keep the selected face.
"""
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from scipy.fft import dctn, idctn

from . import ribbon_graph as graph


def resize(a, shape):
    return ndi.zoom(a, np.asarray(shape) / a.shape, order=1)


def integrate(y, x, wy, wx, tie):
    """Screened Poisson with soft gradient weights and a bending penalty."""
    shape = (len(x), y.shape[1])
    ry, rx = [(2 * np.sin(np.arange(n) * np.pi / (2 * n))) ** 2 for n in shape]
    lap = (ry[:, None] + rx).astype("f4")
    denom = lap + 0.08 * lap * lap + tie
    denom[0, 0] = 1.0

    def solve(a, b):
        v = np.zeros(shape, "f4")
        v[1:] += a
        v[:-1] -= a
        v[:, 1:] += b
        v[:, :-1] -= b
        t = dctn(v, norm="ortho") / denom
        t[0, 0] = 0.0
        return idctn(t, norm="ortho")

    u = solve(y, x)
    for _ in range(4):
        dy, dx = np.diff(u, axis=0), np.diff(u, axis=1)
        u = solve(dy + wy * (y - dy), dx + wx * (x - dx))
    return u


def transport(ct, origin, scale, frame, h, spacing, *, local=False, tie=0.0):
    """Fit one relative displacement, using only CT contrast around h."""
    span, radius, sigma, search = (40, 12, 14, 3) if local else (104, 44, 20, 4)
    axes = frame.axes.astype("f4")
    center = (frame.center - origin) / scale
    shape = np.rint((np.array(h.shape) - 1) * 4 / spacing).astype(int) + 1
    u, v = np.meshgrid(
        *(np.linspace(l, t, n, dtype="f4") for l, t, n in zip(frame.lo, frame.uv[-1, -1], shape)),
        indexing="ij"
    )
    z = resize(h, shape)
    p = (
        center
        + u[..., None] * axes[0] / scale
        + v[..., None] * axes[1] / scale
        + z[..., None] * axes[2] / scale
    ).astype("f4")
    d = np.arange(-span, span + 1, scale, dtype="f4")
    q = p[:, :, None, :] + d[:, None] * (axes[2] / scale)
    a = ndi.map_coordinates(ct, np.moveaxis(q, -1, 0), order=1, mode="nearest", output="f4")
    del q
    a -= ndi.gaussian_filter1d(a, 12 / scale, axis=-1, mode="nearest")

    def relative(axis):
        vel, corr = graph.shift(a, axis, search, scale, radius, sigma / spacing, prior=0.03, gain=0.0)
        return vel, np.clip((corr - 0.1) / 0.5, 0, 1)

    y, wy = relative(0)
    x, wx = relative(1)
    return resize(integrate(y, x, wy, wx, tie), h.shape)


def pilot(ct, origin, scale, frame, h):
    """Compare deep stacks at two under-sampled baselines to reduce phase drift."""

    def solve(spacing):
        g = h
        for gain in (1.0, 0.7):
            u = transport(ct, origin, scale, frame, g, spacing)
            g = frame.pin((g + gain * u).astype("f4"))
        return g

    return np.mean([solve(12), solve(15)], axis=0)


def lock(ct, origin, scale, f8, g):
    """Signed local support across a fixed band. The last snap stays subvoxel."""
    base = g[::2, ::2].astype(float)
    e, d = graph.evidence(ct, origin, scale, f8, base, n=12)
    z = np.zeros(f8.shape, "f4")
    for b in (12.0, 7.0, 4.0, 2.0):
        v = ndi.gaussian_filter(e, (b, b, 0))
        sig = max(3.2, 0.75 * b)
        p = 2.7 * np.sqrt(b) * v - (d - z[..., None]) ** 2 / (2 * sig**2)
        p -= 0.025 * d**2 / (2 * sig**2)
        p -= p.max(-1, keepdims=True)
        p = np.exp(p)
        u = np.einsum("...k,k->...", p, d) / p.sum(-1)
        z = ndi.gaussian_filter(0.85 * u + 0.15 * z, max(0.6, 0.16 * b))
    return resize(graph.fix(f8, base + z), g.shape)


def refine(ct, origin, scale, cfg, initial, *, spacing=9, tie=0.003, rounds=4):
    frame = graph.Frame(cfg, 4)
    f8 = graph.Frame(cfg, 8)
    if initial.shape != frame.shape or not np.isfinite(initial).all():
        raise ValueError("Invalid one-point graph")
    h = pilot(ct, origin, scale, frame, initial)
    g = lock(ct, origin, scale, f8, h)
    for _ in range(rounds):
        q = g
        for _ in range(3):
            off = transport(ct, origin, scale, frame, q, spacing, local=True, tie=tie)
            q = graph.fix(frame, q + 0.8 * off).astype("f4")
        g = lock(ct, origin, scale, f8, q)
    return graph.fix(frame, 0.65 * g + 0.35 * q).astype("f4")


def estimate(ct, origin_zyx, scale, cfg):
    """Return one height per pitch-4 chart pixel, in native voxels."""
    if scale != 4 or ct.ndim != 3 or ct.dtype != np.uint8:
        raise ValueError("Expected uint8 ZYX L2 CT")
    if set(cfg) != {"center", "axes", "lo", "hi", "marks"} or np.shape(cfg["marks"]) != (1, 3):
        raise ValueError("Expected a camera and exactly one ZYX mark")
    origin = np.asarray(origin_zyx, dtype=float)
    frame = graph.Frame(cfg, 4)
    coarse = graph.solve(ct, origin, scale, cfg, plan=graph.PLAN[:1], prior=0.03)
    base = resize(coarse, frame.shape).astype("f4")
    h = refine(ct, origin, scale, cfg, base)
    return graph.fix(frame, ndi.gaussian_filter(h, 2.0)).astype("f4")


def setup(lower):
    """Fixed cameras used to compare against the original five-mark graphs."""
    if lower:
        return dict(
            center=[4352.0, 3328.0, 3584.0],
            axes=[[-1.0, 0.0, 0.0], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]],
            lo=[-576, -1472],
            hi=[576, 1472],
            marks=[[4351, 3688, 3585]],
        )
    return dict(
        center=[6656.0, 3072.0, 3584.0],
        axes=[
            [-1.0, 0.0, 0.0],
            [0.0, 0.2873478855663454, -0.9578262852211513],
            [0.0, 0.9578262852211513, 0.2873478855663454],
        ],
        lo=[-592, -1792],
        hi=[496, 1792],
        marks=[[6654, 3363, 3669]],
    )


def save(dest, ct, origin, scale, cfg, uid, baseline=False):
    """Write the heights and editable geometry. Input and output in native coordinates."""
    import time, json, hashlib
    from . import folio

    if dest.exists():
        raise FileExistsError(dest)
    f = graph.Frame(cfg, 4)
    t = time.monotonic()
    value = estimate(ct, origin, scale, cfg)
    xyz = f.mesh(value)[..., ::-1].astype("<f4")
    if not np.isfinite(xyz).all() or np.min(xyz) < 0:
        raise ValueError("Check bounds")
    info = folio.inspect(xyz)
    info.update(
        seconds=time.monotonic() - t,
        source="one mark and level 2 CT",
        camera=cfg,
        digest=hashlib.sha256(value.tobytes()).hexdigest(),
        mark_error=float(abs(graph.interp(value, f.mc) - f.m[:, 2]).max()),
    )
    dest.mkdir(parents=True)
    folio.export(dest / "sheet.tifxyz", xyz, uid, info)
    np.save(dest / "one.npy", value, allow_pickle=False)
    (dest / "camera.json").write_text(json.dumps(cfg, indent=2))
    print(json.dumps(info, allow_nan=False), flush=True)
    if baseline:
        fit = graph.fit(ct, origin, scale, cfg)
        np.save(dest / "baseline.npy", fit["graph"], allow_pickle=False)


def main():
    import argparse
    from . import ribbon_scan as src

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("cache", type=Path)
    parser.add_argument("--lower", action="store_true")
    parser.add_argument("--baseline", action="store_true")
    args = parser.parse_args()
    args.cache.mkdir(exist_ok=True, parents=True)
    src.BOX["lower"] = ((3584, 2560, 2048), (5120, 4608, 5120))
    k = "lower" if args.lower else "top"
    src.init(args.cache, k)
    save(args.out, *src.load(args.cache, k), setup(args.lower), "20250804142305", args.baseline)


if __name__ == "__main__":
    main()
