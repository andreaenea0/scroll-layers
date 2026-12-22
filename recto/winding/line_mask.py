# SPDX-License-Identifier: MIT
"""Sensitivity of the PHerc. 172 correlations to missing pixels after smoothing."""
import numpy as np
from pathlib import Path
import cv2, json, sys
from itertools import combinations


def certificate(a, b, m):
    """Lower bound for all deletions of at most m paired values, with re-centering."""
    x, y = [np.asarray(z, dtype=float).ravel() for z in (a, b)]
    n = len(x)
    if n != len(y) or not 0 <= m < n - 1 or not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError("Check pairs")
    x = (x - x.mean()) / x.std()
    y = (y - y.mean()) / y.std()
    r = float(x @ y / n)
    if not np.isfinite(r):
        raise ValueError("Constant field")
    z = ((x + y) * 0.5) ** 2
    if m:
        z.partition(n - m)
    h = float(np.sum(z[-m:])) / (n - m) if m else 0.0
    if r <= h:
        return dict(n=n, deleted=m, full=r, bound=None)
    return dict(n=n, deleted=m, full=r, bound=(r - h) / (1 - h))


def test():
    rng = np.random.default_rng(42)
    trials = 0
    for _ in range(24):
        x = rng.normal(size=16)
        y = 0.9 * x + rng.normal(size=len(x)) * 0.5
        b = certificate(x, y, 3)
        if b["bound"] is None:
            continue
        for k in range(4):
            for ids in combinations(range(len(x)), k):
                mask = np.ones(len(x), bool)
                mask[list(ids)] = False
                assert np.corrcoef(x[mask], y[mask])[0, 1] + 1.0e-12 >= b["bound"]
                trials += 1
    assert trials > 500
    return trials


def run(root):
    from . import ink_line172 as line

    cv2.setNumThreads(1)
    with np.load(root / "w088-910-v3-0.npz", allow_pickle=False) as m:
        valid = m["valid"]
        if valid.dtype != np.bool_ or valid.sum() != 3768000:
            raise ValueError("Check full geometric mask")
        views = {k: line.bandpass(m[k], valid)[1][valid] for k in ("mean3", "max2")}
    out = {}
    for j, key in enumerate(("july", "november")):
        v = line.reference(root, 0, j, False)
        b = line.bandpass(v, valid)[1][valid]
        out[key] = {k: certificate(a, b, 158) for k, a in views.items()}
    return out


if __name__ == "__main__":
    if sys.argv[1] == "test":
        print(test())
    else:
        print(json.dumps(run(Path(sys.argv[1])), allow_nan=False))
