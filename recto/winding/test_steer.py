# SPDX-License-Identifier: MIT
"""Offline check of the triangular interpolation and correction on a synthetic sheet."""
import numpy as np
from .ink_steer import sample, Guide
from .steer_score import trial


def main():
    a, b = np.indices((19, 20))
    q = np.random.default_rng(42).uniform(0, 17, (20, 2))
    np.testing.assert_allclose(sample(2*a-b, q), 2*q[:, 0]-q[:, 1], atol=1e-10)
    r, x = np.indices((256, 256))
    z = 122 + 14*np.sin(r/55) + 10*np.cos(x/44)
    depth = np.arange(256, dtype="f4")[:, None, None] - z.astype("f4")
    raw = np.rint(130 + 38*np.cos(depth*0.34)).astype("u1")
    points = np.stack((z, r, x), axis=-1)[36:220:4, 36:220:4].reshape(-1, 3)
    guide = Guide(raw, points[np.argmin(np.sum((points-127.5)**2, axis=1))])
    ask = guide.request()
    assert ask is not None
    mark = ask + guide.normal*3
    grid = guide.apply(mark)
    for p in (mark, guide.seed):
        h = (grid-guide.chart.center) @ guide.normal
        error = sample(h, guide.project(p)) - (p-guide.chart.center) @ guide.normal
        assert abs(error) < 1e-4
    outcome = trial(raw, np.array([10000, 3000, 1000]), points, np.ones(len(points), bool))
    assert outcome["picked"] and outcome["choices"] > 5
    assert outcome["guide"][1] > 0.9*len(points)
    print("Both marks retained on the corrected grid")


if __name__ == "__main__":
    main()
