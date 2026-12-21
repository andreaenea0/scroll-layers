"""Evaluate the fixed crop predictor on a global grid of 256³ CT tiles."""

import time
from itertools import product

import numpy as np
from scipy import ndimage as ndi

from recto.flow.volume import decode

from .ink_cube import InkCube


def blocks(q, stride=192):
    """Enumerate all intersecting crops in a global, origin-anchored grid."""
    if not (1 <= stride <= 256):
        raise ValueError("Check stride")
    starts = []
    for col in q.T:
        first = max(0, ((int(col.min()) - 256) // stride + 1) * stride)
        starts.append(range(first, int(col.max()) + 1, stride))
    answer = []
    for a in starts[0]:
        inz = (q[:, 0] >= a) & (q[:, 0] < a + 256)
        if not inz.any():
            continue
        for b in starts[1]:
            j = np.where(inz & (q[:, 1] >= b) & (q[:, 1] < b + 256))[0]
            if not len(j):
                continue
            for c in starts[2]:
                k = j[(q[j, 2] >= c) & (q[j, 2] < c + 256)]
                if len(k):
                    answer.append((np.array([a, b, c]), k))
    return answer


def coords(start):
    return product(*(range(i // 128, (i + 255) // 128 + 1) for i in start))


def readcube(v, start):
    """Read from an open-data volume with 128³ raw blocks. Only interior crops."""
    if (start < 0).any() or (start + 256 > v.shape).any():
        raise ValueError("Expected complete interior crop")
    raw = np.empty((256, 256, 256), dtype="u1")
    for key in coords(start):
        z = 128 * np.asarray(key)
        a = np.maximum(z, start)
        b = np.minimum(z + 128, start + 256)
        block = decode(v.read("raw", "/".join(map(str, key))), 128)
        src = tuple(slice(i, j) for i, j in zip(a - z, b - z))
        dst = tuple(slice(i, j) for i, j in zip(a - start, b - start))
        raw[dst] = block[src]
    return raw


def tent(x):
    return np.clip(
        np.prod((128.0 - np.abs(np.clip(x, 0, 255) - 127.5) + 0.5) / 128.0, axis=1), 0.001, 1.0
    )


def tilt(start, line):
    """Use only the displacement from the supplied umbilicus at the crop center."""
    y, x = (np.interp(start[0] + 127.5, line[:, 0], v) for v in line.T[1:])
    a = np.array([0, start[1] + 127.5 - y, start[2] + 127.5 - x])
    return a / np.linalg.norm(a)


def check_dense(field, points):
    """Compare every requested score with trilinear sampling of the full volume."""
    dense = field.dense()
    if not (dense.min() >= 0 and dense.max() <= 1):
        raise ValueError("Out-of-range score")
    expected = ndi.map_coordinates(dense, points.T, order=1, mode="nearest")
    got = field.at(points)
    diff = float(np.abs(expected - got).max())
    if not diff <= 1.0e-6:
        raise AssertionError(diff)
    return dict(voxels=dense.size, queries=len(got), max_discrepancy=diff, reader_calls=field.calls)


def evaluate(v, line, reader, q, *, dense=False, progress=None):
    """Apply identical crop inference and trilinear sampling, then blend overlaps."""
    cubes = blocks(q)
    num = np.zeros(len(q))
    den = np.zeros(len(q))
    seconds = 0.0
    model_seconds = 0.0
    calls = 0
    for i, (start, idx) in enumerate(cubes):
        cube = readcube(v, start)
        t0 = time.perf_counter()
        field = InkCube(cube, tilt(start, line), reader)
        local = q[idx] - start
        if dense:
            score = ndi.map_coordinates(field.dense(), local.T, order=1, mode="nearest")
        else:
            score = field.at(local)
        blend = tent(local)
        num[idx] += score * blend
        den[idx] += blend
        seconds += time.perf_counter() - t0
        calls += field.calls
        model_seconds += field.model_seconds
        if progress:
            progress(i + 1, len(cubes))
        del field
    if not np.all(den > 0):
        raise ValueError("Some locations were not covered")
    return (num / den).astype("f4"), dict(
        crops=len(cubes),
        reader_calls=calls,
        seconds=round(seconds, 3),
        reader_seconds=round(model_seconds, 3),
    )
