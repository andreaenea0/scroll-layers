# SPDX-License-Identifier: MIT
"""Trace a turn and a fraction from two marks, rectangular CT and M7 scores.

The winding advances clockwise in image coordinates, outward from the first
point. This version expects 49 evenly spaced planes, one mark per endpoint.
"""
import cv2
import numpy as np
from scipy import ndimage as ndi
from recto.winding import turn_axis as ta, carry, folio, turn_mid
from recto.winding.turn_joint import joint, radial_velocity


def transport(ms, velocity):
    """Average 17 M7 planes after aligning them by the CT motion field."""
    center = ms[24].astype("f") / 255
    accs = [center * 1.0]
    H, W = center.shape
    base = np.stack(np.meshgrid(np.arange(W, dtype="f"), np.arange(H, dtype="f")), -1)

    def interp(plane, p):
        return cv2.remap(plane, p, None, cv2.INTER_LINEAR, borderMode=cv2.BORDER_REPLICATE)

    paths = [base.copy(), base.copy()]
    fields = []
    for t in range(8):
        pair = []
        for j, d in enumerate([-1, 1]):
            z = 24 + d * t
            u = paths[j] / 12.0 - 0.5
            f = (velocity[z + 7] + velocity[z + 8]) * 0.5
            v = interp(f, u)
            f = velocity[z + 7 + (d > 0)]
            paths[j] += 4 * d * interp(f, u + np.float32(d / 6.0) * v)
            pair.append(interp(ms[z + d], paths[j]).astype("f") / 255)
        accs[0] += pair[0] + pair[1]
        if t == 7:
            fields.append(accs[0] / (2 * t + 3))
    return fields[0]


def follow(self, cost_img, vec, jump, orient, bend, length):
    """Approximate minimum cost path with a single arriving slope per state."""
    pins = self.pins
    lo = self.radius[0]
    width = len(self.radius)
    dr = np.arange(-jump, jump + 1, dtype="f")
    idx = np.arange(width)
    k = idx[:, None] - dr.astype(int)
    valid = (k >= 0) & (k < width)
    k = np.clip(k, 0, width - 1)
    h = np.float32(self.step) * (self.radius.astype("f")[:, None] - 0.5 * dr)
    r2, t2 = dr * dr, h * h
    speed = np.sqrt(r2 + t2)
    c2, s2 = (r2 - t2) / (r2 + t2), 2 * h * dr / (r2 + t2)
    cost = np.full(width, np.inf, "f")
    cost[pins[0] - lo] = 0
    prev = np.zeros(width, "f")
    moves = np.zeros((len(pins), width), "i2")
    for i in range(1, len(pins)):
        x, y = vec[i].T
        align = np.hypot(x, y)[:, None] - (x[:, None] * c2 + y[:, None] * s2)
        step = cost_img[i, :, None] + orient * align + length * speed
        old = prev[k]
        dot = (old * dr + t2) / np.maximum(np.sqrt(old * old + t2) * speed, 1e-12)
        total = cost[k] + step + bend * (1.0 - dot)
        total[~valid] = np.inf
        choice = np.argmin(total, axis=1)
        prev = dr[choice]
        cost = total[idx, choice]
        cost[self.strength[i] <= -2] = np.inf
        if i == self.rays:
            cost[self.radius < pins[0] + 3] = np.inf
        if i == len(pins) - 1 - self.rays:
            cost[self.radius > pins[-1] - 3] = np.inf
        if pins[i] >= 0:
            cost[self.radius != pins[i]] = np.inf
        moves[i] = prev

    pos = pins[-1] - lo
    if not np.isfinite(cost[pos]):
        raise ValueError("No CT path through all constraints")
    path = np.empty(len(pins), int)
    for i in range(len(pins) - 1, -1, -1):
        path[i] = pos + lo
        pos -= moves[i, pos]
    if not np.array_equal(path[pins >= 0], pins[pins >= 0]):
        raise ValueError("Path did not satisfy guide constraints")
    return path


def fit(window, velocity, charts, xyz, ms, central, gain, ordered=True):
    """The smoothed central chart and the transported gain are in [0,1].

    ms must be uint8 M7 at exactly window.zs. No reference geometry is read.
    """
    F, I = charts
    marks = np.asarray(xyz, float)
    if marks.shape != (2, 3) or not np.isfinite(marks).all():
        raise ValueError("Two finite XYZ points required")
    if len(window.zs) != 49 or not (np.diff(window.zs) == 4).all():
        raise ValueError("49 planes at four-voxel pitch required")
    if ms.shape != (49, *I.shape) or central.shape != I.shape or gain.shape != I.shape:
        raise ValueError("Check M7 chart")
    rows = np.searchsorted(window.zs, marks[:, 2])
    if (rows >= 49).any() or not np.array_equal(window.zs[rows], marks[:, 2]):
        raise ValueError("Check mark depth")
    xyz = marks
    ends = turn_mid.project(velocity, xyz[:, :2] - window.lo, rows, 24)
    c = ta.center(charts)
    pitch = ta.spacing(charts)
    rays = 1024
    radii = (
        120,
        int(
            np.ceil(
                max(
                    np.linalg.norm(np.array([x, y]) - c) for x in (0, I.shape[1]) for y in (0, I.shape[0])
                )
            )
        ),
    )

    p = ta.polar_grid(charts, ends, c, radii, 1, rays, 1)

    def polar(a, p=p):
        xy = (p.center + p.unit[:, None] * p.radius[None, :, None]).astype("f")
        return cv2.remap(a, xy, None, cv2.INTER_LINEAR)

    def direction(a, p=p):
        x, y = p.unit.astype("f").T
        u, v = x * x - y * y, 2 * x * y
        f = polar(a, p)
        return np.stack(
            [
                u[:, None] * f[..., 0] + v[:, None] * f[..., 1],
                u[:, None] * f[..., 1] - v[:, None] * f[..., 0],
            ],
            -1,
        )

    def field7(m, sigma=4):
        a = cv2.GaussianBlur(m, (0, 0), 1.25)
        dx = cv2.Sobel(a, cv2.CV_32F, 1, 0, scale=0.125)
        dy = cv2.Sobel(a, cv2.CV_32F, 0, 1, scale=0.125)
        g = cv2.GaussianBlur(
            np.stack([dy * dy - dx * dx, -2 * dx * dy, dx * dx + dy * dy], -1), (0, 0), sigma
        )
        return g[..., :2] / (0.00065 + g[..., 2:])

    S = polar(cv2.GaussianBlur(central, (0, 0), 1.15))
    D = direction(field7(central, 4))

    def seam(C, p=p, s=1, pitch=pitch, w=0.01):
        N = p.rays
        lo = p.radius.astype("f")
        A = C.copy()
        for i, k in [
            (N, p.pins[0] + s * pitch * 1.25),
            (len(p.ray) - 1 - N, p.pins[-1] - s * pitch * 1.25),
        ]:
            A[i] += w * (lo - k) ** 2
        return A

    def pilots(p, S, D):
        out = []
        for a, b, arc, f, j, pw in [
            (15, 9, 0.04, 0.6, 13, 0.01),
            (17, 5, 0.03, 1.0, 11, 0.03),
            (12, 17, 0.03, 0.3, 11, 0.05),
            (10, 15, 0.07, 0.0, 10, 0.08),
            (5, 8, 0, 0.7, 12, 0.006),
            (27, 11, 0.02, 0.4, 14, 0.04),
        ]:
            cost = seam(-S, w=pw)
            G = f * D + (1 - f) * p.direction
            out.append(follow(p, cost, G, j, a, b, arc))
        return np.array(out)

    def prep():
        cand = pilots(p, S, D)
        med = ndi.gaussian_filter1d(np.median(cand, axis=0), 1.2)
        # Keep the initial estimate of the two overlapping arcs separate.
        m = len(med) - p.rays
        a, b = med[:m], med[-m:]
        k = (a + b) * 0.5
        gap = b - a
        ext = np.minimum(1, np.maximum(0, (np.abs(gap - 33) - 12) / 40))
        adj = ndi.gaussian_filter1d((gap - 34) * 0.5 * ext, 3.0)
        med[:m] += adj
        med[-m:] -= adj
        return med

    med = prep()
    R = p.rays
    e = np.linalg.norm(ends - c, axis=-1)
    K = len(p.ray)
    ii = np.arange(K)
    U = p.unit

    def curve(a):
        return p.center + U * a[..., None]

    def guard(a, d=3.0):
        a = np.array(a, copy=True)
        gap = a[..., R:] - a[..., :-R]
        c = np.maximum(0, (d - gap) * 0.5)
        a[..., :-R] -= c
        a[..., R:] += c
        return a

    def flow(a, i, sign, coef=1):
        t = i + 7.5
        q = curve(a)
        w = carry.interpolate(velocity, q, t)
        moved = q + coef * (4 * sign) * carry.interpolate(velocity, q + 2 * sign * w, t + 0.5 * sign)
        v = moved - p.center
        off = np.arctan2(np.sum(v * U[:, ::-1] * [-1, 1], 1), np.sum(v * U, 1)) / p.step
        s = np.maximum.accumulate(ii * 0.95 + off) + ii * 0.05
        out = np.interp(ii, s, np.linalg.norm(v, axis=1))
        return guard(out)

    def snap(a, i, scale=3, w=1, blur=2, side="n"):
        if w == 0:
            return a
        xy = curve(a)
        t = folio.unit(np.gradient(xy, axis=0))
        n = t[:, ::-1] * [1, -1]
        ratio = np.sum(U * n, axis=1).clip(0.25, 1)
        if side == "r":
            n = U
            ratio[:] = 1.0
        d = np.arange(-10, 11)
        allxy = xy[:, None] + n[:, None] * d[:, None]
        m = cv2.remap(ms[i], allxy.astype("f"), None, cv2.INTER_LINEAR).astype("f") / 255
        sm = ndi.gaussian_filter(m.astype("f"), [blur, 1.3])
        score = sm / 0.14 - 0.5 * (d / scale) ** 2
        z = np.exp(score - score.max(1, keepdims=True))
        dist = np.sum(z * d, axis=1) / np.sum(z, axis=1)
        return guard(a + w * dist / ratio)

    def spreadout(a, scale=2.6, w=0.6, blur=2, coef=1, side="n"):
        A = np.empty((49, K))
        A[24] = guard(a)
        for sign in (-1, 1):
            for i in range(24, 0 if sign < 0 else 48, sign):
                f = flow(A[i], i, sign, coef=coef)
                A[i + sign] = snap(f, i + sign, scale, w, blur, side)
        return A

    def refineA(a, u=0.8, v=0.65):
        af = ndi.gaussian_filter(a, (u, v), mode="nearest")
        af = guard(af)
        return af

    def tracez(a, avg=1.5, both=2.25, scale=3.2, w=0.85, blur=1.65):
        return refineA(spreadout(a, scale=scale, w=w, blur=blur), both, avg)

    def advect_endpoints(a, sxy=10, sz=11, maxext=64):
        left, right = xyz[:, :2] - window.lo - p.center
        rel = np.stack([left, right])
        marks_radius = np.linalg.norm(rel, axis=1)
        axes = U[[0, -1]]
        delta = np.arctan2(np.sum(rel * axes[:, ::-1] * [-1, 1], 1), np.sum(rel * axes, 1)) / p.step
        marked = np.array([0, K - 1]) + delta
        if np.max(np.abs(delta)) > maxext:
            raise ValueError("Check endpoint extrapolation")
        zs = np.arange(len(a))[:, None]
        fall = np.exp(-0.5 * ((zs - rows) / sz) ** 2)
        rg = np.arange(-maxext, K + maxext)
        aa = np.empty((len(a), len(rg)))
        aa[:, maxext : maxext + K] = a
        # continue the path with the next turn's profile over the added strip
        templ = a[:, R:] - a[:, :-R]
        gaps = ndi.gaussian_filter(templ, (2.0, 5.0), mode="nearest")
        aa[:, :maxext] = a[:, R - maxext : R] - gaps[:, :1]
        aa[:, -maxext:] = a[:, K - R : K - R + maxext] + gaps[:, -1:]
        diff = marks_radius - np.array([np.interp(h, rg, aa[z]) for z, h in zip(rows, marked)])
        arr = np.arange(len(a))
        for j in (0, 1):
            radius = marks_radius[j]
            ix = marked[j]
            bump = fall[:, j : j + 1] * np.exp(-0.5 * ((rg[None] - ix) / sxy) ** 2)
            row = rows[j]
            diff[j] = radius - np.interp(ix, rg, aa[row])
            aa += diff[j] * bump / max(0.1, np.interp(ix, rg, bump[row]))
            # Keep the annotated turn even in case it pushes the other turn away
            gap = aa[:, R:] - aa[:, :-R]
            miss = np.maximum(0.0, 3.0 - gap)
            if j:
                aa[:, :-R] -= miss
            else:
                aa[:, R:] += miss
        ray = np.linspace(0, 1, K)[None, :]
        angle0 = np.full((len(a), 1), delta[0])
        angle1 = np.full((len(a), 1), K - 1 + delta[1])
        u = angle0 + (angle1 - angle0) * ray
        rr = np.stack([np.interp(us, rg, aa[z]) for z, us in enumerate(u)])
        theta = p.ray[0] + u * p.step
        q = p.center + rr[..., None] * np.stack([np.cos(theta), np.sin(theta)], -1)
        err = q[rows, [0, -1]] - xyz[:, :2] + window.lo
        if np.max(abs(err)) > 1.0e-3:
            raise ValueError("Check endpoint coincidence")
        q[rows, [0, -1]] = xyz[:, :2] - window.lo
        return q

    if ordered:
        signal = polar(cv2.GaussianBlur(gain, (0, 0), 1.0))
        dr = radial_velocity(direction(field7(gain, 4))[:R], p.radius, R)
        start, details = joint(
            signal[:R],
            med,
            e,
            radius0=p.radius[0],
            velocity=dr,
            stride=4,
            pitch=pitch,
            neighbors=True,
            tv=0.35,
            gap_cost=0.04,
            half_width=round(pitch),
            min_gap=4,
        )
    else:
        start, details = med, {}
    a = tracez(start)
    q = advect_endpoints(a)
    if not carry.usable(window, q).all():
        raise ValueError("Trace reaches box margin")
    grid = folio.global_grid(window, q)
    info = {**folio.inspect(grid), **carry.check_rows(grid)}
    info.update(
        order_warnings=int((a[:, R:] - a[:, :-R] <= 1).sum()),
        side=1,
        pitch=-pitch,
        strength=float(S[ii, np.rint(a[24] - p.radius[0]).astype(int)].mean()),
        center=(p.center + window.lo).tolist(),
        max_mark_error=float(abs(grid[rows, [0, -1]] - xyz).max()),
        joint=details,
    )
    return grid, info
