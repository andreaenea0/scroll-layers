# SPDX-License-Identifier: MIT
"""Exercise the direction and depth indexing without a model or scan."""
import unittest

import numpy as np
from .ink_cube import face_scores, InkCube


class TestFace(unittest.TestCase):
    def test_alignment(self):
        y, x = np.indices((19, 51))
        pat = (0.1 + ((3*y + x) % 4) * .2).astype("f")
        a = np.ones((*pat.shape, 18), "f")
        a[..., 1] = pat
        a[..., 16] = .45
        good = np.ones(pat.shape, bool)
        read = lambda b: b[:, :, 0]
        np.testing.assert_allclose(face_scores(read, a, good), pat, atol=1e-6)
        np.testing.assert_allclose(face_scores(read, a[..., ::-1], good), pat, atol=1e-6)
        self.assertTrue(a.flags.c_contiguous)
        a[..., 16] = pat[::-1]
        np.testing.assert_allclose(face_scores(read, a, good), (pat+pat[::-1])/2, atol=2e-6)

    def test_partial(self):
        a = np.ones((32, 32, 18), "f")
        a[:16, :, 16] = .25
        a[:16, :, -1] = 0
        a[16:, :, 16] = .5
        a[:, :, 1] = .75
        out = face_scores(lambda b: b[:, :, 0], a, np.ones((32, 32), bool))
        np.testing.assert_allclose(out[16:], .625)
        with self.assertRaises(ValueError):
            InkCube(a, [0,1,1], None, face=True)

    def test_query_order(self):
        raw = np.empty((256,)*3, np.uint8)
        raw[:] = (np.arange(256)[None, :, None] % 19)*8 + 4
        field = InkCube(raw, None, lambda t: t[:, :, 6] / 255, face=True)
        k = np.array([[13,107,114], [147,97,103], [243,93,191]])
        a = field.voxels(k)
        count = field.calls
        self.assertGreater(count, 0)
        np.testing.assert_array_equal(field.at(k[::-1])[::-1], a)
        np.testing.assert_array_equal(field.voxels(k[[1]]), a[[1]])
        self.assertTrue(np.all((a > 0) & (a < 1)))


if __name__ == "__main__":
    unittest.main()
