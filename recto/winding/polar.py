"""Trace a periodic graph on public surface predictions in native T2 coordinates."""

import ctypes as C
import subprocess
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from pathlib import Path

import numpy as np
from numcodecs import blosc
from scipy.ndimage import gaussian_filter, gaussian_filter1d, label

from recto.flow.volume import TILE, decode

from .solver import incident

LIB = Path(__file__).with_name("turns.so")


def build():
    subprocess.run(
        [
            "c++",
            "-O3",
            "-std=c++17",
            "-ffp-contract=off",
            "-fPIC",
            "-shared",
            str(LIB.with_suffix(".cpp")),
            "-o",
            str(LIB),
        ],
        check=True,
    )


@lru_cache(maxsize=1)
def kernel():
    lib = C.CDLL(str(LIB.resolve()))
    n = C.c_int
    p = C.c_void_p
    lib.project.argtypes = [n, n, n, n, p, p, p, p, p]
    lib.project.restype = n
    lib.unfold.argtypes = [n, n, n, p, p, n, n, n, p, n, C.POINTER(p)]
    lib.unfold.restype = n
    return lib


def unfold(x, prior=None, pins=None, hand=-1):
    """Return a copy of the largest group or the group anchored by exact overlap runs."""
    if x.dtype != np.uint8 or x.ndim != 3 or not x.flags.c_contiguous:
        raise ValueError("Expected uint8, contiguous (row, angle, radius)")
    field = None
    bins = 0
    if prior is not None:
        prior = np.ascontiguousarray(prior, dtype=np.float32)
        if prior.ndim != 2 or len(prior) != x.shape[1] or not np.isfinite(prior).all():
            raise ValueError("Motion field")
        field = prior.ctypes.data
        bins = prior.shape[1]
    ids = None
    n = 0
    if pins is not None:
        pins = np.ascontiguousarray(pins, dtype=np.int32)
        if pins.ndim != 2 or pins.shape[1] != 3:
            raise ValueError("Pins")
        if not len(pins):
            return np.empty((0, 3), np.int32)
        ids = pins.ctypes.data
        n = len(pins)
    buf = C.c_void_p()
    count = kernel().unfold(*x.shape, x.ctypes.data, field, bins, 40, hand, ids, n, C.byref(buf))
    if count < 0:
        raise ValueError(f"unfold failed ({count})")
    if not count:
        return np.empty((0, 3), np.int32)
    return np.ctypeslib.as_array(C.cast(buf, C.POINTER(C.c_int)), shape=(count, 3)).copy()


def directions(m):
    t = np.arange(m) * 2 * np.pi / m
    return np.stack((np.cos(t), np.sin(t)), axis=1)


def prefetch(v, polar, start, workers=6):
    v.validate("m7")
    keys = set()
    for (y, x), (ids, lin, frac, right, down, corner) in polar.tiles.items():
        keys.add((y, x))
        if right:
            keys.add((y, x + 1))
        if down:
            keys.add((y + 1, x))
        if corner:
            keys.add((y + 1, x + 1))
    T = TILE["m7"]

    def fetch(k):
        y, x = k
        p = f"{start // T}/{y}/{x}"
        a = v.read("m7", p)
        return len(a) if a is not None else 0

    with ThreadPoolExecutor(workers) as pool:
        sizes = list(pool.map(fetch, sorted(keys)))
    return len(sizes)


class Polar:
    def __init__(self, ctr, mid=1200, delta=480, m=4096, *, start=0, period=None):
        self.m = m
        self.delta = delta
        self.ctr = np.asarray(ctr, dtype="f8")
        self.mid = np.broadcast_to(np.array(mid, dtype="f8"), (m,)).copy()
        xy = (
            self.ctr
            + (self.mid[:, None] + np.arange(-delta, delta + 1)[None, :])[..., None]
            * directions(period or m)[(np.arange(m) + start) % (period or m), None, :]
        )
        self.lo = xy.min((0, 1))
        self.hi = xy.max((0, 1))
        T = TILE["m7"]
        xy = xy.reshape(-1, 2)
        lo = np.floor(xy).astype(np.int32)
        frac = (xy - lo).astype("f4")
        keys = (lo[:, 1] // T) * 512 + lo[:, 0] // T
        order = np.argsort(keys, kind="stable").astype("i4")
        self.tiles = {}
        for ids in np.split(order, np.flatnonzero(np.diff(keys[order])) + 1):
            y, x = divmod(int(keys[ids[0]]), 512)
            within = lo[ids] % T
            lin = within[:, 0] + within[:, 1] * (T + 1)
            use = within == T - 1
            self.tiles[y, x] = (
                ids,
                lin,
                frac[ids],
                bool(use[:, 0].any()),
                bool(use[:, 1].any()),
                bool(use.all(1).any()),
            )

    def material(self, v, start, skip=2, part=slice(None)):
        T = TILE["m7"]
        if start % T or start < 0 or start + T > v.shape[0]:
            raise ValueError("Slab outside the Zarr grid")
        if not ((self.lo >= 0).all() and (self.hi < np.array(v.shape[1:][::-1]) - 1).all()):
            raise ValueError("Radial envelope outside the scan")
        v.validate("m7")
        blosc.set_nthreads(1)
        if v.online and not v.local["m7"]:
            prefetch(v, self, start)
        zs = np.arange(start, start + T, skip)[part]
        H = len(zs)
        S = T + 1

        @lru_cache(maxsize=32)
        def block(y, x):
            data = v.read("m7", f"{start // T}/{y}/{x}")
            return np.zeros((H, T, T), np.uint8) if data is None else decode(data, T)[::skip][part]

        b = np.zeros((H, S, S), np.uint8)
        out = np.empty((H, self.m, 2 * self.delta + 1), np.uint8)
        for (y, x), (ids, lin, frac, right, down, corner) in self.tiles.items():
            b[:, :T, :T] = block(y, x)
            if right:
                b[:, :T, T] = block(y, x + 1)[:, :, 0]
            if down:
                b[:, T, :T] = block(y + 1, x)[:, 0]
            if corner:
                b[:, T, T] = block(y + 1, x + 1)[:, 0, 0]
            code = kernel().project(
                len(ids),
                H,
                S,
                out.shape[1] * out.shape[2],
                ids.ctypes.data,
                lin.ctypes.data,
                frac.ctypes.data,
                b.ctypes.data,
                out.ctypes.data,
            )
            if code:
                raise ValueError((x, y))
        block.cache_clear()
        return out, zs


def quads(b):
    return b[:-1, :-1] & b[1:, :-1] & b[:-1, 1:] & b[1:, 1:]


def stable_edges(x, diff=2):
    k = np.isfinite(x)
    dz = abs(x[1:] - x[:-1]) > diff
    dt = abs(x[:, 1:] - x[:, :-1]) > diff
    k[1:] &= ~dz
    k[:-1] &= ~dz
    k[:, 1:] &= ~dt
    k[:, :-1] &= ~dt
    return k


def motion(M, layers=6, smooth=6, span=40):
    """Cross-correlate adjacent profiles in 40-voxel windows across six heights."""
    H, N, W = M.shape
    L = (W - 1) // span
    # Correlate adjacent angular profiles at several axial heights, separately over short radial windows.
    data = M[np.linspace(3, H - 4, layers, dtype=int)].astype(np.float32) / 255
    Y = gaussian_filter1d(data, 0.55, axis=2)
    Y -= gaussian_filter1d(Y, 4, axis=2)
    X = np.roll(Y, -1, axis=1)
    scores = []

    def pool(im):
        a = im[:, :, : L * span].reshape(layers, N, L, span).sum(axis=(0, 3))
        return gaussian_filter(a, (smooth, 1), mode=("wrap", "nearest"))

    maxd = 10
    for d in range(-maxd, maxd + 1):
        p = np.roll(X, -d, axis=2)
        q = pool(p * Y)
        den = np.sqrt(pool(p * p) * pool(Y * Y)) + 0.01
        scores.append(q / den)
    scores = np.stack(scores)
    s = scores.argmax(axis=0)
    # Subpixel maximum, no target radius
    top = np.maximum(1, np.minimum(len(scores) - 2, s))
    a, b, c = [np.take_along_axis(scores, (top + j)[None, ...], axis=0)[0] for j in [-1, 0, 1]]
    delta = 0.5 * (c - a) / np.maximum(0.001, 2 * b - c - a)
    delta = np.clip(delta, -1.0, 1.0)
    slopes = (top - maxd) + delta

    quality = scores.max(axis=0)
    return slopes.astype("f4") * np.clip((quality - 0.25) / 0.45, 0.0, 1.0)


def seed(v, z=4992, ctr=(3100, 3450)):
    """PHerc. 139 pilot. Follow the two largest patches of the most populous graph."""
    ctr = np.array(ctr)
    M, zs = Polar(ctr, 1120, 880).material(v, z)
    prior = np.ascontiguousarray(motion(M)[:, 7:39], dtype="f4")
    M = np.ascontiguousarray(M[:, :, 280:1561])
    Z, T, R = unfold(M, prior=prior).T
    if not len(T):
        raise ValueError("No surface runs")
    lo = int(T.min())
    x = np.full((len(zs), int(T.max()) - lo + 1), np.nan, np.float32)
    x[Z, T - lo] = R * 0.5 - 640
    dz = abs(x[1:] - x[:-1]) > 2
    a = np.nan_to_num((x[:, 1:] + x[:, :-1]) * 0.5, nan=0.0)
    j = np.arange(x.shape[1] - 1) + lo
    u = np.minimum(prior.shape[1] - 1, ((a + 640) / 40).astype(np.int32))
    dt = x[:, 1:] - x[:, :-1]
    cut = (abs(dt - prior[j % 4096, u]) > 2.25) | (abs(dt) > 6)
    o = np.isfinite(x)
    o[1:] &= ~dz
    o[:-1] &= ~dz
    o[:, 1:] &= ~cut
    o[:, :-1] &= ~cut
    groups, n = label(quads(o))
    if not n:
        raise ValueError("No complete seed cells")
    best = np.argsort(np.bincount(groups.ravel())[1:])[-2:] + 1
    keep = incident(np.isin(groups, best))
    ids = np.flatnonzero(keep.any(axis=0))
    i, j = int(ids[0]), int(ids[-1] + 1)
    radius = np.where(keep[:, i:j], x[:, i:j] + 1160, np.nan).astype("f4")
    return radius, zs, lo + i, ctr


def envelope(x, start):
    # Bound the envelope of observed turns in the overlap.
    t = (start + np.arange(x.shape[1])) % 4096
    lo = np.full(4096, np.inf)
    hi = np.full(4096, -np.inf)
    np.minimum.at(lo, t, np.where(np.isfinite(x), x, np.inf).min(0))
    np.maximum.at(hi, t, np.where(np.isfinite(x), x, -np.inf).max(0))
    ok = np.isfinite(lo) & np.isfinite(hi)
    r = np.interp(np.arange(4096), np.flatnonzero(ok), (lo[ok] + hi[ok]) * 0.5, period=4096)
    return np.rint(gaussian_filter1d(r, 12, mode="wrap")).astype(int)


def extend(v, base, up=1, halo=8, delta=230, stretch=2):
    # Reject jump endpoints before retaining cells that touch a full edge in the overlap.
    x, zs, start, ctr = base
    if up < 0:
        x = x[::-1]
    sub = x[-halo:]
    mid = envelope(sub, start)
    pol = Polar(ctr, mid, delta)
    b = int(zs[0])
    part = slice(-halo, None) if up > 0 else slice(None, halo)
    A = pol.material(v, b, 2, part)[0]
    M, nextzs = pol.material(v, b + up * 192)
    if up < 0:
        A = A[::-1]
        M = M[::-1]
    raw = np.concatenate([A, M], axis=0)
    del A, M
    r, t = np.where(np.isfinite(sub))
    guesses = (sub[r, t] - mid[(start + t) % 4096] + delta) * 2
    assert np.array_equal(guesses.astype(int), guesses)
    seeds = np.ascontiguousarray(np.column_stack([r, start + t, guesses]), dtype="i4")
    Z, T, R = unfold(raw, pins=seeds).T
    j = T - start
    valid = (j >= 0) & (j < x.shape[1])
    y = np.full((len(raw), x.shape[1]), np.nan, np.float32)
    y[Z[valid], j[valid]] = mid[T[valid] % 4096] + R[valid] * 0.5 - delta
    # Keep only vertices incident to an edge-connected patch extending into this slab.
    y[:halo] = sub
    # Slope filter in local cylindrical coordinates
    residual = y - mid[(np.arange(x.shape[1]) + start) % 4096]
    ok = stable_edges(residual, diff=stretch)
    ok[:halo] = np.isfinite(sub)
    ok[halo] &= ~(abs(y[halo] - y[halo - 1]) > 2)
    faces = quads(ok)
    g, _ = label(faces)
    chosen = np.unique(g[halo - 1])
    chosen = chosen[chosen > 0]
    new = np.isin(g, chosen)
    core = incident(new)
    y = np.where(core[halo:], y[halo:], np.nan).astype("f4")
    if up < 0:
        y = y[::-1]
    return y, nextzs, start, ctr
