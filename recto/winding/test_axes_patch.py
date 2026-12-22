# SPDX-License-Identifier: MIT
"""Offline synthetic geometry checks. No sign data, reference mesh or model."""
import numpy as np
from .axes_patch import patch, plane


def cylinder(height, width, radius, isolated):
    # Arbitrary axis orientation and non-integer center in native ZYX.
    c = np.array([5984, 7338, 11265.5])
    row = np.array([2, 3, -4]) / np.sqrt(29)
    col = np.array([2, 0, 1]) / np.sqrt(5)
    normal = np.cross(row, col)
    angle = 0.25
    r = np.cos(angle) * row + np.sin(angle) * col
    t = np.cos(angle) * col - np.sin(angle) * row
    count = 0

    def sample(p):
        nonlocal count
        count += len(p)
        assert p.ndim == 2 and p.shape[1] == 3 and len(p) <= 44 * 44 * 35
        u, v, w = (p - c) @ r, (p - c) @ t, (p - c) @ normal
        depth = radius - np.hypot(u, radius - w)
        if isolated:
            ct = 85 + (58 + 8 * np.sin(v * 0.12 + u * 0.02)) * np.exp(-((depth - 1.6) / 2.3)**2)
            fields = np.floor(p) @ np.array([11.045, 1.203, 4.111])
            noise = np.sin(fields) * 2e7
            ct += 30 * (noise - np.floor(noise) - 0.5)
        else:
            depth *= 1 + 0.21 * np.sin(u / 90 + v / 61)
            ct = 96 + 44 * np.cos(depth * 0.47 + 0.6)
            ct += 18 * np.cos(depth * 0.84 - 0.75) + 11 * np.cos(depth * 0.25 + 0.1)
            ct += 9 * (np.sin(v / 2.5 + u * 0.06 - 0.33 * w) +
                       np.sin(u * 1.912 + v * 0.63 + 0.33 * w) +
                       np.cos(v * 1.13 + u * 0.92 + w * 1.83))
        return np.clip(ct, 0, 255).astype("u1")

    p, n = patch(sample, c, row, col, height, width)
    flat, _ = plane(c, row, col, height, width)
    assert p.shape == n.shape == flat.shape and max(p.shape[:2]) == 128
    assert np.allclose(np.linalg.norm(n, axis=-1), 1)
    assert np.all(n @ normal > 0)

    # The reference is computed only after reconstruction.
    theta = ((flat - c) @ r) / radius
    truth = c + (radius * np.sin(theta))[..., None] * r
    truth += ((flat - c) @ t)[..., None] * t
    truth += (radius * (1 - np.cos(theta)))[..., None] * normal
    refn = np.cos(theta)[..., None] * normal - np.sin(theta)[..., None] * r
    err = np.linalg.norm(p - truth, axis=-1)
    ne = np.degrees(np.arccos(np.clip(np.sum(refn * n, axis=-1), -1, 1)))
    base = np.linalg.norm(flat - truth, axis=-1)
    print(f"{height}x{width} isolated={isolated} CT samples={count} "
          f"plane median={np.median(base):.2f} curved median={np.median(err):.2f} "
          f"curved p90={np.percentile(err, 90):.2f} normal p95={np.percentile(ne, 95):.2f} deg")
    assert np.median(err) < np.median(base) / 3
    assert np.percentile(err, 90) < 3.5
    assert np.percentile(ne, 95) < 4


def test_axes():
    axes = ([251, 250, 250], [0, -3, 0], [0, 0.4, 2], 128, 97)
    p, n = patch(lambda xyz: np.full(len(xyz), 99), *axes)
    flat, normals = plane(*axes)
    np.testing.assert_allclose(p, flat, atol=1e-8)
    np.testing.assert_allclose(n, normals, atol=1e-8)
    np.testing.assert_allclose(p.mean(axis=(0, 1)), axes[0])
    assert n[0, 0, 0] < 0 and p[0, 0, 1] > p[-1, 0, 1]
    with np.testing.assert_raises(ValueError):
        patch(lambda xyz: np.full(len(xyz), np.nan), *axes)
    with np.testing.assert_raises(ValueError):
        plane(axes[0], axes[1], axes[1], 128, 128)
    for h, w, r in [(128, 128, 160), (850, 320, 640)]:
        for isolated in (False, True):
            cylinder(h, w, r, isolated)


if __name__ == "__main__":
    test_axes()
