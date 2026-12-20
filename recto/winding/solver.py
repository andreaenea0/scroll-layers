"""Trace one intervening surface along rays connecting two TIFXYZ grids."""

import numpy as np
from scipy.spatial import cKDTree
from scipy.ndimage import gaussian_filter
from scipy.ndimage import gaussian_filter1d, label


def inside(q):
    return np.isfinite(q).all(-1) & (q > 0).all(-1)


def dot(a, b):
    return np.sum(a * b, axis=-1)


def unit(v):
    return v / np.maximum(np.linalg.norm(v, axis=-1, keepdims=True), 1e-8)


def smooth(X, V, s=1.2):
    if X.ndim == 2:
        return smooth(X[..., None], V, s)[..., 0]

    def blur(a):
        return gaussian_filter(a, (s, s, 0.0), mode="nearest")

    return blur(X * V[..., None]) / np.maximum(1e-8, blur(V[..., None].astype(float)))


def frame(q, V=None, s=1.2):
    if V is None:
        V = inside(q)
    dy, dx = np.gradient(smooth(q, V, s), axis=(0, 1))
    return unit(np.cross(dx, dy))


def intersect(P, D, Q, s=1.2):
    # Intersect the ray P + tD with the local bilinear surface Q.
    V = inside(Q)
    rows, cols = np.where(V)
    p = cKDTree(Q[V]).query(P)[1]
    y = rows[p].astype(float)
    x = cols[p].astype(float)
    h, w = V.shape
    for _ in range(5):
        y0 = y.astype(int).clip(0, h - 2)
        x0 = x.astype(int).clip(0, w - 2)
        u = (x - x0)[..., None]
        v = (y - y0)[..., None]
        a = Q[y0, x0]
        b = Q[y0, x0 + 1]
        c = Q[y0 + 1, x0]
        d = Q[y0 + 1, x0 + 1]
        face = V[y0, x0] & V[y0, x0 + 1] & V[y0 + 1, x0] & V[y0 + 1, x0 + 1]
        DX = (1 - v) * (b - a) + v * (d - c)
        DY = (1 - u) * (c - a) + u * (d - b)
        J = np.cross(DX, DY)
        den = dot(D, J)
        ok = face & (np.abs(den) > 1e-4)
        delta = P - (a + u * (b - a) + v * DY)
        div = np.where(ok, den, 1.0)
        du = dot(D, np.cross(delta, DY)) / div
        dv = dot(D, np.cross(DX, delta)) / div
        dx = np.clip(du, -1.0, 1.0) * ok
        dy = np.clip(dv, -1.0, 1.0) * ok
        x = (x + dx).clip(0, w - 1)
        y = (y + dy).clip(0, h - 1)
    t = -dot(delta, D)
    lat = np.linalg.norm(delta + t[..., None] * D, axis=-1)
    cosine = dot(unit(J), D)
    return t, ok & (lat < 0.05) & (cosine > 0.35), cosine, y, x


def bracket(A, B, s=1.2, average=0.5):
    V = inside(A)
    W = inside(B)
    P = A[V].astype(float)
    D = frame(A, V, s)[V]
    if average:
        ind = cKDTree(B[W]).query(P)[1]
        E = frame(B, W, s)[W][ind]
        D = unit(D * (1 - average) + E * average)
    t, ok, cos, y, x = intersect(P, D, B)

    def grid(a, fill=0):
        b = np.full(V.shape + a.shape[1:], fill, dtype=a.dtype)
        b[V] = a
        return b

    return dict(
        Q=A.astype(np.float32),
        N=grid(D.astype(np.float32)),
        span=grid(t.astype(np.float32)),
        cos=grid(cos.astype(np.float32)),
        y=grid(y.astype(np.float32)),
        x=grid(x.astype(np.float32)),
        ok=grid(ok),
    )


def make(f, z, mask):
    q = np.full_like(f["Q"], -1.0)
    q[mask] = f["Q"][mask] + f["N"][mask] * z[mask, None]
    return q


def grid(v, values, fill=0):
    a = np.full(v.shape + values.shape[1:], fill, dtype=values.dtype)
    a[v] = values
    return a


def peaks_along_ray(y, t, threshold=128):
    # Return local maxima of the smoothed profile away from both ends.
    x = np.arange(y.shape[1], dtype=np.float32)[None, :] - 6
    m = gaussian_filter1d(y, 0.85, axis=1, mode="nearest")
    ok = (x >= 5) & (x <= t[:, None] - 5)
    peak = ok & (m >= threshold) & (m > np.roll(m, 1, 1)) & (m >= np.roll(m, -1, 1))
    return m, ok, peak


def faces(q):
    v = inside(q)
    return v[:-1, :-1] & v[:-1, 1:] & v[1:, :-1] & v[1:, 1:]


def cross(q):
    b = q[:-1, :-1].astype(float)
    v = q[1:, :-1] - b
    u = q[:-1, 1:] - b
    w = q[1:, 1:] - b
    return np.stack((np.cross(v, w), np.cross(w, u)))


def check(q, a):
    valid = faces(q)
    s = cross(q)
    r = cross(a)
    ang = (unit(s) * unit(r)).sum(-1)
    rel = np.linalg.norm(s, axis=-1) / np.maximum(np.linalg.norm(r, axis=-1), 1e-8)
    nei = dot(unit(s[0]), unit(s[1]))
    orient = np.min(ang, axis=0)
    fail = valid & (
        (orient < 0.2) | (np.min(rel, axis=0) < 0.2) | (np.max(rel, axis=0) > 4.0) | (nei < 0.0)
    )
    return fail, [
        int(valid.sum()),
        int((valid & (orient <= 0)).sum()),
        int(fail.sum()),
        int((valid & (nei < 0.3)).sum()),
    ]


def components(ok):
    comp, n = label(ok)
    areas = np.bincount(comp.ravel())[1:]
    return [int(n), int(areas.max()) if len(areas) else 0]


def prominence(f):
    A = f["active"]
    t = f["span"][A].astype(float)
    y = f["signal"].astype(np.float32)
    X = np.arange(y.shape[1])[None, :] - 6
    m, _, p = peaks_along_ray(y, t)
    left = np.minimum.accumulate(np.where(X >= 0, m, 255.0), axis=1)
    right = np.minimum.accumulate(np.where(X <= t[:, None], m, 255.0)[:, ::-1], axis=1)[:, ::-1]
    strength = np.where(p, m - np.maximum(left, right), 0.0)
    return grid(A, strength.max(-1))


def select(f, scale=0.24, bias=0.4, pool=0.65, sm=0.95):
    # Evaluate the probability profile on 49 equally spaced fractions of the gap.
    A = f["active"]
    t = f["span"][A].astype(np.float32)
    s = f["signal"].astype(np.float32)
    S = gaussian_filter1d(s, 0.9, axis=1, mode="nearest")
    x = np.arange(s.shape[1], dtype=np.float32)[None, :] - 6
    U = np.linspace(0.03, 0.97, 49, dtype=np.float32)
    sample = t[:, None] * U[None, :]
    rows = np.arange(len(t), dtype=np.int32)

    def lookup(profile, z):
        j = np.floor(z + 6).astype(int).clip(0, profile.shape[1] - 2)
        w = z + 6 - j
        a = profile[rows[:, None], j]
        b = profile[rows[:, None], j + 1]
        return ((1.0 - w) * a + w * b).astype(np.float32)

    # Discount responses extending from the known exterior sheets.
    left = np.minimum.accumulate(S[:, 6:], axis=1)
    right = np.minimum.accumulate(np.where(x <= t[:, None], S, 255.0)[:, ::-1], axis=1)[:, ::-1]
    floor = np.maximum(np.pad(left, ((0, 0), (6, 0)), constant_values=255.0), right)
    src = lookup(S, sample)
    free = np.minimum(sample, t[:, None] - sample)
    prom = np.maximum(0.0, src - lookup(floor, sample))
    clearance = np.minimum(1.0, np.maximum(0.0, (free - 2.0) / 3.0))
    signal = (0.7 * src + 0.3 * prom) * clearance
    value = signal
    if pool:
        cover = grid(A, value)
        nearby = gaussian_filter(cover, (sm, sm, 1.15), mode="nearest")[A]
        norm = gaussian_filter(A.astype(np.float32), sm, mode="nearest")[A]
        value = value * (1.0 - pool) + pool * nearby / np.maximum(0.01, norm[:, None])
    prior = ((U[None, :] - 0.5) / scale) ** 2
    data = value - 51.0 * prior
    j = data.argmax(1).clip(1, len(U) - 2)
    a = data[rows, j - 1]
    b = data[rows, j]
    c = data[rows, j + 1]
    z = sample[rows, j] + 0.5 * (c - a) / np.maximum(0.1, 2 * b - a - c) * t * (U[1] - U[0])
    z = z + bias

    return grid(A, z), grid(A, signal[rows, j])


def evidence(f, z):
    """Require a prominent peak near the proposed point and local agreement."""
    A = f["active"]
    t = f["span"][A].astype(float)
    y = f["signal"].astype(np.float32)
    X = np.arange(y.shape[1])[None, :] - 6
    m, _, peaks = peaks_along_ray(y, t)
    l = np.minimum.accumulate(np.where(X >= 0, m, 255.0), axis=1)
    r = np.minimum.accumulate(np.where(X <= t[:, None], m, 255.0)[:, ::-1], axis=1)[:, ::-1]
    near = np.abs(X - z[A, None]) <= 3.0
    witness = (near & peaks & ((m - np.maximum(l, r)) > 50)).any(axis=1)
    present = grid(A, witness)
    coverage = smooth(present.astype(float), A, 2.0)
    return present & (coverage >= 0.55)


def fit(f):
    A = f["active"] & (f["span"] >= 8.0)
    z, gate = select(f)
    weight = (gate / 210.0).clip(0, 1)
    frac = z / np.maximum(f["span"], 1.0)
    delta = (smooth(frac, A, 0.82) - frac) * f["span"]
    z = z + delta.clip(-6, 6) * 0.6 * (1.0 - 0.5 * weight)
    z = np.minimum(np.maximum(z, 3.8), f["span"] - 3.8)
    return make(f, z, A), evidence(f, z)


def incident(cells):
    v = np.zeros((cells.shape[0] + 1, cells.shape[1] + 1), bool)
    for dy in (0, 1):
        for dx in (0, 1):
            v[dy : dy + cells.shape[0], dx : dx + cells.shape[1]] |= cells
    return v


def prune(q, seed):
    """Remove vertices of badly oriented or distorted cells and tiny islands."""
    ans = q.copy()
    bad, _ = check(ans, seed)
    ans[incident(bad)] = -1.0
    ans[~incident(faces(ans))] = -1.0
    groups, _ = label(inside(ans))
    counts = np.bincount(groups.ravel())
    ans[counts[groups] < 16] = -1.0
    return ans


def area_map(q):
    """Two triangles per complete quad, in square centimetres."""
    cells = faces(q)
    return np.linalg.norm(cross(q), axis=-1).sum(axis=0) * cells * 0.5 * (9.362e-4) ** 2


def describe(q, seed):
    bad, counts = check(q, seed)
    count, largest = components(inside(q))
    return dict(
        vertices=int(inside(q).sum()),
        quads=counts[0],
        nonpositive=counts[1],
        flagged=int(bad.sum()),
        components=count,
        largest=largest,
        cm2=round(float(area_map(q).sum()), 5),
    )


def restore(f):
    """The decision uses only the profile data, without consulting the index gap."""
    A = f["active"]
    hits = int((prominence(f) > 50.0).sum()) if A.any() else 0
    score = hits / max(int(A.sum()), 1)
    report = dict(rays=int(A.sum()), peaks=hits, rate=score, accepted=score >= 0.5)
    review = np.full_like(f["Q"], -1.0)
    supported = review.copy()
    if report["accepted"]:
        raw, marker = fit(f)
        review = prune(raw, f["Q"])
        supported = review.copy()
        supported[~marker] = -1.0
        supported = prune(supported, f["Q"])
    for key, q in (("review", review), ("supported", supported)):
        report[key] = describe(q, f["Q"])
    return review, supported, report
