"""An explicitly observed dark pixel and a missing pixel mean different things."""
import unittest
from unittest.mock import patch

import numpy as np

from scroll_layers._geometry import initial_line
from scroll_layers.support import trace_observed
from scroll_layers.trace import trace


class TestObservationMask(unittest.TestCase):
    def setUp(self):
        self.ct = np.full((285, 34, 400), 36, np.uint8)
        self.ct[:, 15:18] = 128
        self.ct[:, 19] = 0  # measured, within three voxels of the target
        self.seen = np.ones_like(self.ct, dtype=bool)
        self.seed = np.column_stack((16.+60.*np.arange(7), np.full(7, 16.), np.full(7, 20.)))
        self.advance = np.tile([0., 0., 1.], (7, 1))
        line, _ = initial_line(self.seed, self.advance)
        field = line[None]+np.arange(61)[:, None, None]*[0., 0., 4.]
        self.fixed = (field, np.zeros((13, 37)))

    def solve(self):
        return trace_observed(self.ct, self.seen, self.seed, self.advance)

    def test_explicit_dark_samples(self):
        with patch("scroll_layers.support.solve", return_value=self.fixed):
            self.assertTrue(self.solve().faces.all())
            self.seen[:, 19] = False
            self.assertFalse(self.solve().faces.any())
        with patch("scroll_layers.trace.solve", return_value=self.fixed):
            self.assertFalse(trace(self.ct, self.seed, self.advance).faces.any())

    def test_unmeasured_plane_through_cell(self):
        # z=150 bisects one strip, away from both rows of vertices.
        self.seen[150] = False
        self.ct[150] = 241
        with patch("scroll_layers.support.solve", return_value=self.fixed) as solver:
            result = self.solve()
            supplied = solver.call_args.args[0]
            self.assertFalse(supplied[150].any())
            self.assertTrue((self.ct[150] == 241).all())
            np.testing.assert_array_equal(supplied[self.seen], self.ct[self.seen])
            self.assertTrue(result.faces[:5].all())
            self.assertFalse(result.faces[6:].any())

    def test_no_contrast_or_material(self):
        with patch("scroll_layers.support.solve", return_value=self.fixed):
            for value in (0, 100):
                self.ct.fill(value)
                self.assertFalse(self.solve().faces.any())
            self.ct.fill(0)
            self.ct[:, 15:18] = 120
            self.assertFalse(self.solve().faces.any())

    def test_invalid_mask(self):
        for other in (self.ct, self.seen[1:], self.seen[:, 0], np.array(True)):
            with self.assertRaises(ValueError):
                trace_observed(self.ct, other, self.seed, self.advance)


if __name__ == "__main__":
    unittest.main()
