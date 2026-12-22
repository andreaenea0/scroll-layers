# SPDX-License-Identifier: MIT
"""End-to-end sampling and display-direction check with an analytic CT."""

import numpy as np
from .patch_reader import render, positions, frame, flat_normal


def check():
    rec = dict(center=[710.25, 1612.5, 914.75], size=[162.2, 114.5],
               axes=[[0, 0, 1], [1, 0, 0]])
    c, a, b, size, full, shape = frame(rec)
    vs = np.array([0.025, -0.75, -0.012])
    seen = []

    def sample(q):
        return 121 + (q - c) @ vs

    def reader(raw):
        assert raw.shape == (*full, 17)
        seen.append(raw[full[0]//2, full[1]//2].copy())
        return raw[..., 8] / 255

    scores, xyz = render(rec, sample, reader, "plane")
    truth = c + positions(shape, size) @ np.stack([a, b])
    np.testing.assert_allclose(xyz, truth, atol=1e-6)
    np.testing.assert_allclose(scores, sample(truth) / 255, atol=3e-7)
    np.testing.assert_allclose(np.diff(seen[0]), -vs @ flat_normal(a,b), atol=1e-4)
    np.testing.assert_allclose(np.diff(seen[1]), vs @ flat_normal(a,b), atol=1e-4)
    for k, shift in [("curved", 0), ("minus4", -4), ("plus4", 4)]:
        scores, xyz = render(rec, lambda q: np.full(len(q), 99), reader, k)
        np.testing.assert_allclose(xyz, truth + shift * flat_normal(a,b), atol=1e-6)
        np.testing.assert_allclose(scores, 99 / 255, atol=2e-7)
    print("CT positions, direction, display orientation and offsets passed")


if __name__ == "__main__":
    check()
