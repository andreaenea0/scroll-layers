"""The observation policy never changes a measured intensity."""
import unittest
import numpy as np
from scipy import ndimage as ndi

from scroll_layers.screen import _exclude, _probe, levels, observations
from scroll_layers.trace import _observed
from scroll_layers._geometry import quadrilaterals


class Dark(unittest.TestCase):
    def test_exact_extent_and_edges(self):
        image = np.full((24, 36, 44), 53, dtype=np.uint8)
        image[1, 1, 1] = 0
        image[10, 5, 5:10] = 0
        image[10, 8, 5:14] = 0
        image[10, 11, 5:18] = 0
        image[10, 14, 5:19] = 0
        image[10, 17, :4] = 0
        idx = [[1, 1, 1], [1, 1, 1.01], [1, 1, 2], [6, 5, 10], [8, 8, 10],
               [5, 11, 10], [14, 14, 10], [3, 17, 10], [43, 35, 23], [43.01, 35, 23],
               [3, 2, np.inf], [2, np.nan, 3], [0, -1, 0]]
        before = image.copy()
        np.testing.assert_array_equal(levels(image, idx), [1, 1, 0, 1, 2, 3, 4, 4, 0, 4, 4, 4, 4])
        np.testing.assert_array_equal(before, image)

    def test_matches_independent_full_connected_labels(self):
        rng = np.random.default_rng(413)
        for rate in (.011, .06, .11, .38, 1.):
            image = (rng.random((31, 32, 27)) > rate).astype(np.uint8)
            labels, num = ndi.label(image == 0, np.ones((3, 3, 3), bool))
            size = np.bincount(labels.ravel())
            expected = np.zeros(num+1, dtype=int)
            for i, crop in enumerate(ndi.find_objects(labels), 1):
                width = max(s.stop-s.start-1 for s in crop)
                if any(s.start == 0 or s.stop == dim for s, dim in zip(crop, image.shape)):
                    expected[i] = 4
                elif width <= 4 and size[i] <= 32:
                    expected[i] = 1
                elif width <= 8 and size[i] <= 128:
                    expected[i] = 2
                elif width <= 12 and size[i] <= 256:
                    expected[i] = 3
                else:
                    expected[i] = 4
            grid = np.indices(image.shape).reshape(3, -1)[::-1].T
            order = rng.permutation(len(grid))
            actual = levels(image, grid[order])
            np.testing.assert_array_equal(actual, expected[labels.ravel()][order])
            sample = rng.uniform(-.01, 1.01, (450, 3))*(np.array(image.shape[::-1])-1)
            np.testing.assert_array_equal(levels(image, sample) == 0, _observed(image, sample))

    def test_slab_diagonal_blank(self):
        image = np.full((90, 90, 90), 40, dtype=np.uint8)
        r, c = np.indices((4, 4))
        grid = np.stack((15.+20*c, 15.+20*r, np.full_like(r, 45)), axis=2)
        image[45, 35, 35] = 0
        eligible, _ = _probe(image, grid, [0, 2])
        self.assertFalse(any(g.any() for g in eligible.values()))
        image[44:48] = 196
        image[45, 35, 35] = 0
        eligible, edge = _probe(image, grid, [0, 2])
        self.assertFalse(eligible[0][1, 1])
        self.assertTrue(eligible[2][1, 1])
        self.assertEqual(int(edge.max()), 1)
        image[:, :, 25] = 0
        idx = np.arange(10, 50)
        image[idx, idx, idx] = 0
        self.assertEqual(int(levels(image, [[39., 39., 39.]])[0]), 4)
        _, face, records = observations(image, grid, (0, 2))
        self.assertTrue((face[:, 0] == 4).all())
        self.assertTrue(records)

    def test_mask_never_keeps_unsupported_cell(self):
        rng = np.random.default_rng(17)
        for _ in range(50):
            active = rng.random((23, 24)) > .2
            rejected = rng.random((22, 23)) > .7
            pin = rng.random(active.shape) > .9
            keep = _exclude(active, rejected, pin)
            self.assertFalse((keep & ~active).any())
            self.assertFalse((quadrilaterals(keep) & rejected).any())

    def test_dimensions(self):
        with self.assertRaises((ValueError, TypeError)):
            levels(np.zeros((1, 9, 10), np.uint8), [[2, 3, 4]])
        with self.assertRaises((ValueError, TypeError)):
            levels(np.zeros((9, 9, 9)), [[2, 3, 4]])
        with self.assertRaises(ValueError):
            levels(np.zeros((9, 9, 10), np.uint8), [[0, 1]])


if __name__ == "__main__":
    unittest.main()
