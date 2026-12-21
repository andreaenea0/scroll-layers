"""Minimize symmetric Dirichlet distortion with a cosine-preconditioned L-BFGS fit."""

import ctypes as C
from pathlib import Path

import numpy as np
from scipy.fft import dctn, idctn

from .paper import dot, face_axes

LIB = Path(__file__).with_name("stretch_kernel.so")


def matrices(p):
    items = []
    for a, b in face_axes(p):
        x, y, z = dot(a, a), dot(a, b), dot(b, b)
        w = np.sqrt(x * z - y * y)
        if not (w > 1.0e-10).all():
            raise ValueError("Degenerate triangle")
        items.append(np.stack((w, z / w, -y / w, x / w), -1))
    return np.ascontiguousarray(items, dtype="f8")


def functional(m):
    if (
        m.ndim != 4
        or m.shape[0] != 2
        or m.shape[-1] != 4
        or m.dtype != np.float64
        or not m.flags.c_contiguous
    ):
        raise ValueError("Check face metrics")
    fn = C.CDLL(str(LIB.resolve())).objective
    fn.argtypes = [C.c_int, C.c_int, C.c_void_p, C.c_void_p, C.c_void_p]
    fn.restype = C.c_double
    h, w = m.shape[1] + 1, m.shape[2] + 1

    def objective(uv):
        if uv.shape != (h, w, 2) or uv.dtype != np.float64 or not uv.flags.c_contiguous:
            raise ValueError("Check UV grid")
        g = np.empty_like(uv)
        e = fn(h, w, m.ctypes.data, uv.ctypes.data, g.ctypes.data)
        if e < 0 or not np.isfinite(e):
            return np.inf, None
        return float(e), g

    return objective


def preconditioner(m):
    h, w = m.shape[1] + 1, m.shape[2] + 1
    dx = 4 * m[..., 1].mean() * np.sin(np.arange(w) * np.pi / (2 * (w - 1))) ** 2
    dy = 4 * m[..., 3].mean() * np.sin(np.arange(h) * np.pi / (2 * (h - 1))) ** 2
    # The Hessian at an isometry is approximately four times the weighted graph Laplacian.
    freq = 8 * (dy[:, None] + dx[None, :])
    freq[0, 0] = 1.0

    def apply(rhs):
        rhs = rhs.copy()
        rhs[[0, -1]] *= 2
        rhs[:, [0, -1]] *= 2
        ft = dctn(rhs, axes=(0, 1), type=1)
        ft[0, 0] = 0
        return idctn(ft / freq[..., None], axes=(0, 1), type=1)

    return apply


def inner(a, b):
    return float(np.einsum("ijk,ijk->", a, b))


def direction(g, history, precondition):
    q = g.copy()
    factors = []
    for s, y, r in reversed(history):
        alpha = r * inner(s, q)
        q -= alpha * y
        factors.append(alpha)
    z = precondition(q)
    for (s, y, r), alpha in zip(history, reversed(factors)):
        z += s * (alpha - r * inner(y, z))
    return -z


def relax(p, initial, steps=12):
    m = matrices(p)
    objective = functional(m)
    precondition = preconditioner(m)
    uv = np.ascontiguousarray(initial, dtype=np.float64)
    e, g = objective(uv)
    if g is None:
        raise ValueError("Invalid starting map")
    history = []
    energy = [e]
    for _ in range(steps):
        search = direction(g, history, precondition)
        slope = inner(g, search)
        if slope >= -1.0e-13:
            break
        scale = 1.0
        for _ in range(16):
            s = scale * search
            trial = uv + s
            value, gradient = objective(trial)
            if value <= e + 1.0e-4 * scale * slope:
                break
            scale *= 0.5
        else:
            break
        y = gradient - g
        curve = inner(s, y)
        if curve > 1.0e-14:
            history.append((s, y, 1.0 / curve))
            history = history[-5:]
        uv, e, g = trial, value, gradient
        energy.append(e)
    return uv - uv.min(axis=(0, 1)), energy
