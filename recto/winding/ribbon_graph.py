# SPDX-License-Identifier: MIT
"""Trace a broad chart using depth differences and sparse transverse anchors."""
import numpy as np
from scipy import ndimage as ndi
from scipy.interpolate import CubicSpline, RBFInterpolator
from scipy.fft import dctn, idctn
from scipy.special import softmax


def interp(field, loc):
    return ndi.map_coordinates(field, np.moveaxis(loc, -1, 0), order=1, mode="nearest")


class Frame:
    def __init__(self, cfg, step):
        self.center = np.array(cfg["center"], float)
        self.axes = np.array(cfg["axes"], float)
        self.step = float(step)
        self.lo = np.array(cfg["lo"], float)
        extent = (np.array(cfg["hi"]) - self.lo) / step
        if not np.allclose(extent, np.rint(extent)) or np.any(extent < 5):
            raise ValueError("Check extent and pitch")
        if not np.allclose(self.axes @ self.axes.T, np.eye(3)):
            raise ValueError("Expected orthonormal camera axes")
        self.shape = tuple(np.rint(extent).astype(int) + 1)
        self.uv = self.lo + step * np.moveaxis(np.indices(self.shape), 0, -1)
        self.base = self.center + self.uv @ self.axes[:2]
        self.m = (np.asarray(cfg["marks"], float) - self.center) @ self.axes.T
        self.mc = (self.m[:, :2] - self.lo) / step
        if (self.mc < 0).any() or (self.mc > extent).any():
            raise ValueError("Check mark placement")
        self.lap = sum(
            (4 * np.sin(np.pi * np.arange(n) / (2 * n)) ** 2).reshape((-1, 1) if i == 0 else (1, -1))
            for i, n in enumerate(self.shape)
        )
        self.weights = self.constraint()

    def constraint(self):
        # Extend only low-frequency drift from the sparse controls. On a
        # straight row, natural cubic splines constrain the seam.
        order = np.argsort(self.m[:, 1])
        x = self.m[order, 1]
        m = len(x)
        if m == 1:
            return np.ones((1, 1, 1))
        if np.ptp(self.m[:, 0]) < 0.1 * np.ptp(x) and np.min(np.diff(x)) > 8:
            u = self.uv[0, :, 1]
            g = CubicSpline(x, np.eye(m)[order], bc_type="natural")
            t = np.clip(u, x[0], x[-1])
            a = g(t) + g(t, 1) * (u - t)[:, None]
            w = a[None]
            k = np.stack([np.interp(self.mc[:, 1], np.arange(len(a)), v) for v in a.T], -1)
        else:
            d = RBFInterpolator(
                self.m[:, :2], np.eye(m), degree=0, kernel="multiquadric", epsilon=1 / 400.0
            )
            w = d(self.uv.reshape(-1, 2)).reshape(*self.shape, m)
            k = np.stack([interp(a, self.mc) for a in np.moveaxis(w, -1, 0)], -1)
        return w @ np.linalg.inv(k)

    def pin(self, h):
        return h + self.weights @ (self.m[:, 2] - interp(h, self.mc))

    def initial(self):
        return self.pin(np.zeros(self.shape))

    def mesh(self, h):
        return self.base + h[..., None] * self.axes[2]

    def solve(self, y, x, bend=0.5, tie=0.0):
        b = np.zeros(self.shape, float)
        b[1:] += y
        b[:-1] -= y
        b[:, 1:] += x
        b[:, :-1] -= x
        w = self.lap * (1 + bend * self.lap) + tie
        t = dctn(b, norm="ortho")
        t[0, 0] = 0.0
        w[0, 0] = 1.0
        return idctn(t / w, norm="ortho")


def profiles(ct, origin, scale, points, axis, depth, width=12.0):
    """Trilinear CT in a ribbon, blurred along the normal only."""
    a = (points - origin) / scale
    z = (np.asarray(depth)[:, None] * (axis / scale)).astype("f")
    buf = np.empty(points.shape[:2] + (len(depth),), "f")
    for i in range(0, len(a), 20):
        q = a[i : i + 20, :, None, :].astype("f") + z
        ndi.map_coordinates(ct, np.moveaxis(q, -1, 0), output=buf[i : i + 20], order=1, mode="nearest")
    if width:
        buf -= ndi.gaussian_filter1d(buf, width / (depth[1] - depth[0]), mode="nearest")
    return buf


def shift(v, axis, search, pitch, radius, sigma, prior=0.02, gain=0.35):
    r = v.swapaxes(axis, 0)
    a, b = r[:-1], r[1:]
    vals = []
    for k in range(-search, search + 1):
        m = v.shape[-1] - abs(k)
        l = a[..., max(0, -k) : max(0, -k) + m]
        h = b[..., max(0, k) : max(0, k) + m]
        center = (np.arange(m) - (m - 1) / 2) * pitch
        w = np.exp(-0.5 * (center / radius) ** 2).astype("f")
        w /= w.sum()

        def prod(x, y):
            return np.einsum("...k,...k,k->...", x, y, w)

        match = ndi.gaussian_filter(2 * prod(l, h), sigma)
        power = ndi.gaussian_filter(prod(l, l) + prod(h, h), sigma)
        rho = match / (power + 0.1)
        vals.append(rho - prior * (k / search) ** 2)
    s = np.stack(vals, -1)
    i = np.argmax(s, axis=-1)

    def get(off):
        k = np.clip(i + off, 0, search * 2)
        return np.take_along_axis(s, k[..., None], -1)[..., 0]

    l, c, h = get(-1), get(0), get(1)
    sub = np.where((i > 0) & (i < 2 * search), 0.5 * (h - l) / np.maximum(2 * c - l - h, 1e-5), 0.0)
    d = (i - search + sub) * pitch
    if gain:
        d *= np.clip((c - 0.1) / gain, 0, 1)
    return d.swapaxes(0, axis), c.swapaxes(0, axis)


PLAN = ((8, 18, 30, 1.8, 4, 0.4, 4), (8, 12, 12, 1.4, 3, 0.35, 4))


def solve(ct, origin, scale, cfg, plan=PLAN, initial=None, callback=None, damp=0.78, **shift_args):
    h = initial
    previous = None
    for step, n, radius, sigma, search, bend, repeats in plan:
        f = Frame(cfg, step)
        if h is None:
            h = f.initial()
        elif h.shape != f.shape:
            loc = (f.uv - f.lo) / (f.uv[-1, -1] - f.lo) * (np.array(h.shape) - 1)
            h = f.pin(interp(h, loc))
        if previous is None and callback:
            callback(f, h, "initial")
        depth = np.arange(-n, n + 1) * scale
        for k in range(repeats):
            v = profiles(ct, origin, scale, f.mesh(h), f.axes[2], depth)
            y, x = [shift(v, a, search, scale, radius, sigma, **shift_args)[0] for a in (0, 1)]
            del v
            # Bending acts on the entire updated sheet.
            a, b = (np.clip(d + np.diff(h, axis=t), -2 * step, 2 * step) for t, d in enumerate((y, x)))
            q = f.pin(f.solve(a, b, bend))
            h = damp * q + (1.0 - damp) * h
            if callback:
                callback(f, h, (step, radius, k))
        previous = step
    return h


def evidence(ct, o, s, f, h, pitch=2.0, n=14):
    d = np.arange(-n - 6, n + 7) * pitch
    v = profiles(ct, o, s, f.mesh(h), f.axes[2], d, width=13.0)
    std = np.sqrt(ndi.gaussian_filter((v * v).mean(-1), 2.0) + 9.0)
    z = ndi.gaussian_filter1d(v, 1.0, axis=-1)
    d = np.arange(-n, n + 1) * pitch
    p = ((z[..., 5:-7] + z[..., 6:-6]) - (z[..., 8:-4] + z[..., 9:-3])) * 0.5
    return np.clip(p / std[..., None], -2, 2).astype("f"), d.astype("f")


def match(f, h, e, d, blur=4.0, radius=8.0, beta=5.0, smooth=2.0, phase=0.0, steps=6):
    v = ndi.gaussian_filter(e, (blur, blur, 0))
    u = np.zeros_like(h, dtype="f")
    for i in range(steps):
        width = radius * (0.47 + 0.53 * (1.0 - i / (steps - 1)))
        dist = (d - u[..., None]) ** 2 / (2 * width**2) + d**2 / (2 * 18.0**2)
        q = softmax(v * beta - dist, -1)
        w = np.sum(q * d, axis=-1)
        a = ndi.gaussian_filter(w, smooth, mode="nearest")
        u = 0.15 * u + 0.85 * a
    return h + u + phase


def fix(f, h, width=36):
    c = np.exp(-np.sum((f.uv[:, :, None] - f.m[None, None, :, :2]) ** 2, axis=-1) / (2 * width**2))
    t = np.stack([interp(a, f.mc) for a in c.transpose(2, 0, 1)], -1)
    return h + c @ np.linalg.solve(t, f.m[:, 2] - interp(h, f.mc))


def align(ct, o, s, f, h0, plan, report=None, retain=0.025, phase=0.0, scale=1.0):
    h = h0.astype(float)
    for n, b, sig, beta, damp, reg in plan:
        e, d = evidence(ct, o, s, f, h, n=n)
        # Marginalize a small normal motion after resampling around current estimate.
        # Large motion is allowed early. Later iterations pull along the bent surface.
        x = ndi.gaussian_filter(e, (b, b, 0))
        post = beta * scale * x - (d - phase) ** 2 / (2 * sig**2)
        post -= retain * ((h - h0)[..., None] + d) ** 2 / (2 * sig**2)
        z = softmax(post, axis=-1)
        u = np.sum(z * d, axis=-1)
        offset = h - h0 + u * damp
        offset = ndi.gaussian_filter(offset, reg)
        h = fix(f, h0 + offset)
        if report:
            report(h)
    return h


def plan(num=10):
    a = []
    for b in np.geomspace(14, 2.5, num):
        n = int(np.ceil(b / 1.5 + 5))
        s = max(3.2, b / 1.55)
        beta = 1.8 * np.sqrt(b)
        a.append((n, b, s, beta, 0.8, max(0.65, b * 0.15)))
    return a


def fit(ct, origin, scale, cfg):
    """Fit one chart from native ZYX marks, the camera and quarter-scale CT.

    origin is the native coordinate of sample [0,0,0]. Depth is measured
    along the camera normal. Every returned graph has pitch 4 native voxels.
    The band envelope just sets storage addresses for the local native cache.
    """
    if scale != 4 or ct.ndim != 3 or ct.dtype != np.uint8:
        raise ValueError("Expected uint8 quarter-scale ZYX CT")
    f = Frame(cfg, 4)
    f8 = Frame(cfg, 8)

    def up(q):
        return interp(q, (f.uv - f8.lo) / 8).astype("f4")

    h = solve(ct, np.asarray(origin), scale, cfg, prior=0.03)
    base = up(h)
    h0 = base[::2, ::2].astype(float)
    e, d = evidence(ct, origin, scale, f8, h0)
    envelope = up(match(f8, h0, e, d, blur=8.0, beta=6.0, smooth=4.0))
    graph = up(align(ct, origin, scale, f8, h0, plan()))
    return dict(graph=graph, envelope=envelope, profile=base, initial=up(f8.initial()))
