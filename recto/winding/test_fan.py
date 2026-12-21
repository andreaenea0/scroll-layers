"""Two analytic sheets, a missing strip and a normal-ray comparison."""

import unittest

import numpy as np

from . import fan
from .fan_test import assess


def surfaces(x):
    angle = np.linspace(-0.3, 0.3, 51)
    directions = np.stack([-np.cos(angle), np.sin(angle)], axis=1)
    origin = np.tile([160, 60], (40, 1))
    ptr, data, _ = fan.extract(x, origin, directions, 2)
    return [
        q
        for *_, q in fan.segments(
            dict(origin=origin, direction=directions, stride=2, data=data, ptr=ptr)
        )
    ]


class FanTest(unittest.TestCase):
    def setUp(self):
        self.x = np.zeros((80, 120, 120), dtype=np.uint8)
        self.x[:, :, 12:16] = 255
        self.x[:, :, 39:43] = 255

    def test_isolated_planes(self):
        q = surfaces(self.x)
        self.assertEqual(len(q), 2)
        q.sort(key=lambda t: np.median(t[..., 0]))
        for g, coordinate in zip(q, [13.5, 40.5]):
            self.assertEqual(fan.info(g)["cells"], 39 * 50)
            error = abs(g[..., 0] - fan.LOW[0] - coordinate)
            # Exact on the axial ray. Oblique rays interpolate between radial samples.
            self.assertEqual(float(error[:, 25].max()), 0)
            self.assertLess(float(error.max()), 0.125)

    def test_hole(self):
        self.x[26:40, :, :] = 0
        q = surfaces(self.x)
        self.assertEqual(len(q), 4)
        for mesh in q:
            z = mesh[..., 2] - fan.LOW[2]
            self.assertTrue(z.max() < 26 or z.min() >= 40)

    def test_empty(self):
        self.assertEqual(surfaces(np.zeros_like(self.x)), [])

    def test_layout(self):
        with self.assertRaises(ValueError):
            surfaces(self.x[:, ::-1])

    def test_depths_and_duplicated_hits(self):
        q = np.array(
            [[[3.0, 3.0, 40.0], [10.0, 3.0, 40.0]], [[3.0, 10.0, 40.0], [10.0, 10.0, 40.0]]]
        )
        fields = {
            str(i): (
                np.array([[6.0, 6.0, 41.0], [5.0, 7.0, 43.0], [7.0, 5.0, 50.0]]),
                np.tile(np.array([[0.0, 0.0, 1.0]]), (3, 1)),
            )
            for i in range(19)
        }
        r = assess(fields, [("a", q), ("b", q + [0, 0, 2])])["targets"]["0"]
        self.assertEqual(
            [r[k] for k in ["within1", "within2", "within4", "within8", "multiple4", "single2"]],
            [2, 2, 2, 3, 2, 2],
        )


if __name__ == "__main__":
    unittest.main()
