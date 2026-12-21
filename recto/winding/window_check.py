"""Cross-acquisition check of a solid rectangle, with control displacements."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi

from recto.stack.input import Scan

from .corroborate import signals
from .polar import directions
from .solver import dot, unit


def sites(path, step=5):
    with np.load(path) as a:
        x = a["radius2"]
        z0, start = int(a["z0"]), int(a["start"])
        ctr = a["ctr"]
    if step < 1 or list(ctr) != [3100, 3450] or x.ndim != 2 or x.min() <= 0:
        raise ValueError("Check rectangle")
    i, j = np.mgrid[0 : x.shape[0] - 1 : step, 0 : x.shape[1] - 1 : step]
    i, j = i.ravel(), j.ravel()
    dirs = directions(4096)

    def xyz(a, b):
        off = dirs[(b + start) % 4096]
        return np.column_stack([ctr + 0.5 * x[a, b, None] * off, z0 + a * 2])

    a, b, c, d = xyz(i, j), xyz(i, j + 1), xyz(i + 1, j + 1), xyz(i + 1, j)
    p = 0.5 * (a + c)
    n = unit(np.cross(c - a, d - b))
    if (dot(n[:, :2], dirs[(j + start) % 4096]) <= 0).any():
        raise ValueError("Normal")
    return dict(p=p, n=n, r=i, c=j)


def contrast(h):
    if h.ndim != 2 or h.shape[1] != 49:
        raise ValueError("Expected 49 depth samples")
    a = ndi.uniform_filter1d(h.astype("f4"), size=5, axis=1)
    return a[:, 15:40] - a[:, 3:28]


def choose(h):
    offsets = np.arange(-6.0, 6.01, 0.5)
    score = contrast(h) - 2 * offsets[None, :] ** 2
    return score.argmax(1)


def compare(raw, jan):
    if raw.shape != jan.shape:
        raise ValueError("Check acquisitions")
    keep = (raw.min(axis=1) > 0) & (jan.min(axis=1) > 0)
    if not keep.any():
        raise ValueError("No paired CT profiles")
    j = choose(raw[keep])
    other = contrast(jan[keep])
    q = other[np.arange(len(j)), j]
    return dict(
        sampled=len(raw),
        paired=len(j),
        jan_above_zero=[int((other[:, i] > 0).sum()) for i in (6, 12, 18)],
        jan_shifted=int((q > 0).sum()),
        jan_above15=int((other[:, 12] > 15).sum()),
        jan_shifted_above15=int((q > 15).sum()),
        mean_jan_contrast=[float(other[:, 12].mean(dtype="f8")), float(q.mean(dtype="f8"))],
        mean_abs_shift=float(np.abs(j - 12).mean() / 2),
        shift_at_least4=int((abs(j - 12) >= 8).sum()),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("windows", type=Path, nargs="+", help="Solid rectangle NPZ files")
    parser.add_argument("--fetch", type=Path, required=True)
    parser.add_argument("--step", type=int, default=5)
    args = parser.parse_args()
    v = Scan(139, args.fetch, online=True)
    for path in args.windows:
        a = sites(path, args.step)
        raw, _ = signals(v, a, "raw")
        jan, _ = signals(v, a, "jan")
        print(json.dumps(dict(window=path.name, **compare(raw, jan))), flush=True)


if __name__ == "__main__":
    main()
