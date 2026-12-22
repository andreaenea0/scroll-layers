"""Build native.cpp once per source revision and wrap its three kernels."""

import ctypes
import hashlib
import os
import platform
import subprocess
import tempfile
from functools import lru_cache
from pathlib import Path

import numpy as np

SOURCE = Path(__file__).with_name("native.cpp")
FLAGS = ["-O3", "-march=native", "-ffast-math", "-fopenmp", "-shared", "-fPIC", "-std=c++17"]


def _machine():
    """What -march=native depends on. A home folder can be shared by machines of different kinds."""
    try:
        lines = Path("/proc/cpuinfo").read_text().split("\n\n")[0].splitlines()
    except OSError:
        return platform.machine()
    return "\n".join(k for k in lines if k.startswith(("vendor_id", "cpu family", "model", "flags", "Features")))


@lru_cache
def library():
    cache = Path(os.environ.get("XDG_CACHE_HOME", Path.home() / ".cache")) / "scroll-layers"
    cache.mkdir(parents=True, exist_ok=True)
    key = hashlib.sha256(SOURCE.read_bytes() + " ".join([*FLAGS, _machine()]).encode()).hexdigest()[:16]
    target = cache / f"axisfree-{key}.so"
    if not target.exists():
        with tempfile.TemporaryDirectory(dir=cache) as folder:
            built = Path(folder) / "axisfree.so"
            compiler = os.environ.get("CXX", "g++")
            subprocess.run([compiler, *FLAGS, "-o", str(built), str(SOURCE)], check=True)
            built.replace(target)
    return ctypes.CDLL(str(target))


def _array(a, dtype):
    return np.ascontiguousarray(a, dtype)


def find_patches(volume, margin=0, sigma1=1.5, sigma2=2.0, coherence=0.6, cell=8, voxels=6, reach=48.0):
    """Patches of a binary volume (z, y, x) with `margin` spare slices at both ends of z.

    Returns nodes (z, y, x, normal z, y, x, voxels, agreement), touching pairs (a, b, contacts),
    the patch faced along minus and plus the normal (-1 if none) and its distance.
    """
    lib = library()
    volume = _array(volume, np.uint8)
    nodes, pairs = ctypes.POINTER(ctypes.c_double)(), ctypes.POINTER(ctypes.c_int64)()
    facing, gap = ctypes.POINTER(ctypes.c_int)(), ctypes.POINTER(ctypes.c_float)()
    n, m = ctypes.c_int64(), ctypes.c_int64()
    size, real, whole = ctypes.c_int64, ctypes.c_float, ctypes.c_int
    lib.find_patches.argtypes = (
        [ctypes.c_void_p] + [size] * 3 + [whole] + [real] * 3 + [whole] * 2 + [real] + [ctypes.c_void_p] * 6
    )
    lib.find_patches(
        volume.ctypes.data, *volume.shape, margin, sigma1, sigma2, coherence, cell, voxels, reach,
        *map(ctypes.byref, (nodes, n, pairs, m, facing, gap)),
    )  # fmt: skip
    shapes = ((nodes, n.value, 8), (pairs, m.value, 3), (facing, n.value, 2), (gap, n.value, 2))
    out = [np.ctypeslib.as_array(p, (max(rows, 1), cols))[:rows].copy() for p, rows, cols in shapes]
    lib.release.argtypes = [ctypes.c_void_p]
    for p in (nodes, pairs, facing, gap):
        lib.release(p)
    return out


def sample_normal(volume, points, normals, reach=6, radius=4, step=2):
    """Disc mean of a uint8 volume at -reach..reach voxels along every normal."""
    lib = library()
    volume, points, normals = _array(volume, np.uint8), _array(points, np.float32), _array(normals, np.float32)
    out = np.zeros((len(points), 2 * reach + 1), np.float32)
    lib.sample_normal.argtypes = (
        [ctypes.c_void_p] + [ctypes.c_int64] * 4 + [ctypes.c_void_p] * 2 + [ctypes.c_int] * 3 + [ctypes.c_void_p]
    )
    lib.sample_normal(
        volume.ctypes.data, *volume.shape, len(points), points.ctypes.data, normals.ctypes.data,
        reach, radius, step, out.ctypes.data,
    )  # fmt: skip
    return out


def contract(n, u, v, turn, weight, window=4.0, stop=0.0):
    """Greedy contraction. Returns the cluster of every node and its turn inside the cluster (radians)."""
    lib = library()
    u, v = _array(u, np.int32), _array(v, np.int32)
    turn, weight = _array(turn, np.float32), _array(weight, np.float32)
    label, turns = np.empty(n, np.int32), np.empty(n, np.float32)
    lib.contract.argtypes = (
        [ctypes.c_int, ctypes.c_int64] + [ctypes.c_void_p] * 4 + [ctypes.c_float] * 2 + [ctypes.c_void_p] * 2
    )
    lib.contract(
        n, len(u), u.ctypes.data, v.ctypes.data, turn.ctypes.data, weight.ctypes.data, window, stop,
        label.ctypes.data, turns.ctypes.data,
    )  # fmt: skip
    return label, turns
