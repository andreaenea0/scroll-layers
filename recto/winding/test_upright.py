# SPDX-License-Identifier: MIT
import unittest
import numpy as np
from . import ink_upright as up


def chart():
    y, x = np.indices((45, 45), dtype="f")
    return np.stack((400 + 20 * x, 400 + 0 * y, 400 + 20 * y), -1)


class Ramp:
    def cut(self, p, n, depth):
        low = np.floor(p.min((0, 1)) - 10).astype(int)
        hi = np.ceil(p.max((0, 1)) + 11).astype(int)
        val = np.arange(low[1], hi[1], dtype="f") - 300
        return np.broadcast_to(val.astype("u1")[None, :, None], tuple(hi - low)), low


class Check(unittest.TestCase):
    def test_coordinates(self):
        mesh = chart()
        a, n, ok = up.coordinates(mesh, 20, np.array([8.5, 8.5]), np.eye(2), 128)
        b, m = up.render.surface(mesh, 0.05, 106, 106, 128, 128)
        self.assertTrue(ok.all())
        np.testing.assert_allclose(a, b, atol=0.0002)
        np.testing.assert_allclose(n, m, atol=0.0001)

    def test_directed_channels(self):
        mesh = chart()
        for rev in (True, False):
            stack, s = up.stack(Ramp(), mesh, 20, np.array([8.5] * 2), np.eye(2), rev, size=64)
            self.assertTrue(s.all())
            direction = -1 if rev else 1
            np.testing.assert_array_equal(
                stack[32, 32], np.floor(100 + direction * (np.arange(17) - 7.5))
            )

    def test_metric(self):
        q = chart()
        q[..., 0] *= 0.9
        q[..., 2] *= 1.2
        a = up.basis(*up.geometry(q, 20), np.array([8.5] * 2), 0)
        np.testing.assert_allclose(a, np.diag([1 / 1.2, 1 / 0.9]), atol=1.0e-6)
        b = up.basis(*up.geometry(q.swapaxes(0, 1), 20), np.array([8.5] * 2), 0, metric=False)
        np.testing.assert_allclose(b, up.matrix(-90), atol=1.0e-6)

    def test_every_pixel(self):
        def dummy(block, mask):
            return mask.astype("f")

        mesh = chart()
        a, v, t = up.canvas(Ramp(), mesh, 0.05, (230, 230, 124, 141), dummy, 0, False)
        self.assertTrue(v.all())
        np.testing.assert_array_equal(a, 1.0)
        self.assertEqual(len(t), 4)

    def test_rounding_at_world_origin(self):
        class LargeCoordinate:
            def cut(self, p, n, depth):
                self.low = np.floor((p - abs(n) * ((depth - 1) / 2)).min((0, 1))).astype(int)
                return np.full((32, 32, 32), 80, "u1"), self.low

        p = np.array([8618.699, 4020.0, 3412.0], "f")
        normal = np.array([-0.08231291, 0.4, 0.9], "f")
        from unittest.mock import patch

        coord = (p[None, None, ::-1], normal[None, None, ::-1], np.ones((1, 1), bool))
        src = LargeCoordinate()
        with patch.object(up, "coordinates", return_value=coord):
            a, mask = up.stack(src, chart(), 20, np.zeros(2), np.eye(2), True, size=1)
        self.assertEqual(src.low[0], 8617)
        self.assertTrue(mask.all())
        np.testing.assert_array_equal(a, 80)

    def test_holes(self):
        q = chart()
        q[9, 9] = -1
        _, _, ok = up.coordinates(q, 20, np.array([9.0, 9.0]), np.eye(2), 80)
        self.assertFalse(ok[40, 40])
        self.assertTrue(ok[0, 0])


if __name__ == "__main__":
    unittest.main()
