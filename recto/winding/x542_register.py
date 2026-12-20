"""Recompute the median local translation using cross-correlation of raw CT only."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from scipy.signal import fftconvolve

from .x542_scan import OFFSET, Frame, raw


def correlation(a, b):
    # find where the small reference crop a best matches the large moving b
    a, b = np.float32(a), np.float32(b)
    a -= np.mean(a)
    b -= np.mean(b)
    a /= np.sqrt(np.sum(a * a))
    c = fftconvolve(b, a[::-1, ::-1, ::-1], mode="valid")

    def avg(v):
        for j, k in enumerate(a.shape):
            v = np.moveaxis(v, j, 0)
            cs = np.cumsum(v, axis=0, dtype=np.float64)
            v = cs[k - 1 :] - np.concatenate([np.zeros_like(cs[:1]), cs[:-k]])
            v = np.moveaxis(v, 0, j)
        return v

    c /= np.sqrt(np.maximum(1, avg(b * b) - avg(b) ** 2 / a.size))
    ids = np.array(np.unravel_index(c.argmax(), c.shape))
    shift = ids.astype(float) - np.array(c.shape) // 2
    for ax in range(3):
        ii = ids.copy()
        if 0 < ids[ax] < c.shape[ax] - 1:
            ii[ax] -= 1
            left = c[tuple(ii)]
            ii[ax] += 2
            right = c[tuple(ii)]
            shift[ax] += 0.5 * (right - left) / max(1e-8, 2 * c.max() - left - right)
    return shift, float(c.max()), float(c[tuple(np.array(c.shape) // 2)])


def estimate(
    april,
    january,
    zs=range(-600, 601, 200),
    ts=range(-2400, 301, 200),
    rs=(9450, 9700, 9950, 10200, 10450),
):
    rows = []
    for z in zs:
        for t in ts:
            for r in rs:
                m, w = 32, 18
                center = np.rint((np.array([z, t, r]) - [-800, -2600, 9150]) / 2.5).astype(int)
                sl = lambda d: tuple(slice(i - d, i + d) for i in center)
                a = ndi.gaussian_filter(np.float32(april[sl(m)]), 1.1)
                b = ndi.gaussian_filter(np.float32(january[sl(m + w)]), 1.1)
                s, u, v = correlation(a, b)
                rows.append([z, t, r, *list(2.5 * s), u, v])
    rows = np.array(rows)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--offline", type=Path, metavar="CACHE")
    group.add_argument("--fetch", type=Path, metavar="CACHE")
    args = parser.parse_args()
    cache = args.fetch or args.offline
    online = args.fetch is not None
    a, b, _ = raw(cache, online, Frame(cache, online))
    votes = estimate(a, b)
    delta = np.median(votes[:, 3:6], axis=0)
    print(
        json.dumps(
            {
                "samples": len(votes),
                "offset_ztr_um": delta.tolist(),
                "offset_difference": (delta - OFFSET).tolist(),
                "median_local_max": float(np.median(votes[:, 6])),
                "median_at_zero": float(np.median(votes[:, 7])),
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
