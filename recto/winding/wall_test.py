"""Fast checks of the dual-scan growing rules using small numerical arrays."""

import unittest

import numpy as np

from recto.winding.wall import Settings, Unresolved, build
from recto.winding.x542_check import spanning
from recto.winding.x542_reference import triangle_distance


class TestWall(unittest.TestCase):
    def setUp(self):
        self.axes = (np.arange(0.0, 105, 5), np.arange(0.0, 105, 5), np.arange(0.0, 240, 2.5))
        self.img = np.full(tuple(map(len, self.axes)), 130, np.uint8)
        self.img[:, :, 20:32] = 30
        self.img[:, :, 38:52] = 35
        self.no_blur = Settings(blur=(0.0, 0.0, 0.0))

    def test_exact_run_and_erosion(self):
        graph = build(self.axes, self.img, self.img.copy(), self.no_blur)
        patch = graph.grow((50, 50, 62.5))
        self.assertEqual(len(patch.high), 15 * 15)
        self.assertEqual(patch.graph.nnz, 2 * 15 * 14)
        self.assertTrue(np.all(patch.low == 50.0))
        self.assertTrue(np.all(patch.high == 77.5))
        self.assertEqual(patch.seed_distance, 0.0)
        np.testing.assert_array_equal(patch.position(self.axes)[patch.origin], [50.0, 50.0, 77.5])

    def test_bright_separator_in_only_one_scan(self):
        second = self.img.copy()
        second[:, 10, 20:32] = 130
        patch = build(self.axes, self.img, second, self.no_blur).grow((50.0, 20.0, 60.0))
        self.assertTrue(np.all(patch.cells[:, 1] <= 6))
        self.assertTrue(np.all(patch.high < 90.0))
        reverse = build(self.axes, second, self.img, self.no_blur).grow((50.0, 20.0, 60.0))
        np.testing.assert_array_equal(reverse.cells, patch.cells)

    def test_refuse_missing_or_distant(self):
        with self.assertRaises(Unresolved):
            build(self.axes, self.img, np.full_like(self.img, 130), self.no_blur)
        graph = build(self.axes, self.img, self.img.copy(), self.no_blur)
        with self.assertRaises(Unresolved):
            graph.grow((50.0, 40.0, 200.0))

    def test_triangle_not_just_vertices(self):
        tri = np.array([[[0.0, 0.0, 0.0], [8.0, 0.0, 0.0], [0.0, 8.0, 0.0]]])
        points = np.array([[1.0, 2.0, 3.0], [6.0, 6.0, 0.0], [0.0, 9.0, 0.0]])
        np.testing.assert_allclose(triangle_distance(points, tri), [3.0, np.sqrt(8), 1.0])

    def test_common_path_cannot_cross_a_break(self):
        line = np.zeros((8, 3))
        offsets = np.arange(-5.0, 6.0, 1.25)
        a = np.full((8, len(offsets)), 30, np.uint8)
        a[:, offsets >= 0] = 125
        b = a.copy()
        b[4, offsets >= 0] = 45
        self.assertEqual(spanning(line, offsets, a, b, False, 0.0, 5.0), 45)
        self.assertEqual(spanning(line, offsets, a, b, True, -5.0, -1.25), 30)


if __name__ == "__main__":
    unittest.main()
