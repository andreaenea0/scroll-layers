"""Grow a depth field along parallel or locally radial lines of a public M7 volume."""

import ctypes as C
import subprocess
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter

from .anchor import anchored
from .polar import quads

LIB = Path(__file__).with_name("front_kernel.so")


def build():
    subprocess.run(
        [
            "c++",
            "-O3",
            "-ffp-contract=off",
            "-fPIC",
            "-shared",
            "-std=c++17",
            str(Path(__file__).with_name("front.cpp")),
            "-o",
            str(LIB),
        ],
        check=True,
    )


@lru_cache(maxsize=1)
def kernel():
    m = C.CDLL(str(LIB.resolve())).march
    f, p, n = C.c_float, C.c_void_p, C.c_int
    m.argtypes = [n, n, n, p, f, f, n, f, f, f, f, p, p, p]
    m.restype = n
    return m


def fit(field, depth, pitch=2.0, span=9, threshold=116, max_error=2.6, blend=0.52, barrier=1.0):
    """Match M7 bands on an H by W grid. Support 1 is measured, k+1 is carried k steps."""
    h, w, d = field.shape
    if (
        field.dtype != np.uint8
        or not field.flags.c_contiguous
        or max(field.shape) > 2**30
        or span < 0
        or span > 128
    ):
        raise ValueError("Check profiles")
    x = np.empty((h, w), "f4")
    ok = np.empty((h, w), "u1")
    slopes = np.empty((h, w, 2), "f4")
    code = kernel()(
        h,
        w,
        d,
        field.ctypes.data,
        depth,
        pitch,
        span,
        threshold,
        max_error,
        blend,
        barrier,
        x.ctypes.data,
        ok.ctypes.data,
        slopes.ctypes.data,
    )
    if code < 0:
        raise ValueError("Check field or parameters")
    return x, ok, slopes


def smooth(x, ok, pitch=2.0, width=8.0):
    """Normalize by available mass, without growing the mask."""
    weights = ok.astype("f8")
    sigma = (width / 2.0, width / pitch)
    return gaussian_filter(x * weights, sigma, mode="nearest") / np.maximum(
        1e-8, gaussian_filter(weights, sigma, mode="nearest")
    )


def component(ok, near):
    """Keep only an edge-connected component of quads near the seed."""
    h, w = ok.shape
    valid = anchored(ok, h // 2, w // 2)
    if valid is None:
        i, j = np.where(quads(ok))
        if not len(i):
            return np.zeros_like(ok)
        d = (i - h // 2) ** 2 + (j - w // 2) ** 2
        k = d.argmin()
        if d[k] > near**2:
            return np.zeros_like(ok)
        valid = anchored(ok, i[k], j[k])
    return np.zeros_like(ok) if valid is None else valid
