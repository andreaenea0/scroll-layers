"""Small, deterministic fixtures. No network or reference meshes needed."""

import unittest
from unittest.mock import patch

import numpy as np

from scroll_layers import _kernels
from scroll_layers._geometry import connected, initial_line, quadrilaterals, regular_faces
from scroll_layers.trace import trace, validate


def phantom(bend=6., nearby=True):
    """Three sheets, with the two neighbors 23 voxels from the target."""
    z, y, x = np.ogrid[:304, :128, :432]
    root = 56.+bend*(np.sin((x-20.)*.024)+np.sin(z*.023))
    image = 70.+2.*np.sin(.41*y+z*.28+x*.33)
    for off in (0., -23., 23.) if nearby else (0.,):
        distance = y-root-off
        image += (58.+12.*np.cos(z*1.1))*np.exp(-.5*(distance/2.)**2)
        image += (11.+6.*np.cos(x*1.1))*np.exp(-.5*((distance-5.)/1.45)**2)
    h = np.arange(0., 361., 60.)+33.
    points = np.column_stack([h, root[26, 0, h.astype(int)], np.full(7, 26.)])
    advance = np.tile([0., .023*bend*np.cos(.023*26.), 1.], (7, 1))
    return np.uint8(image.clip(0., 255.)), points, advance


def plane():
    z, x = np.mgrid[0:13, 0:37]
    return np.stack((x*10.+33., np.full_like(x, 56.), z*20.+26.), axis=-1)


class TestTrace(unittest.TestCase):
    def test_curved_with_neighbors_and_nonzero_origin(self):
        image, p, a = phantom()
        offset = np.array([14., 448., 312.])
        result = trace(image, p+offset, a, origin=offset)
        self.assertEqual(result.xyz.shape, (13, 37, 3))
        self.assertTrue(result.faces.all())
        np.testing.assert_array_equal(result.xyz[0, ::6], p+offset)
        x, y, z = (result.xyz[result.valid]-offset).T
        true = 56.+6.*(np.sin((x-20.)*.024)+np.sin(z*.023))
        self.assertLess(float(np.max(abs(y-true))), 1.5)
        self.assertGreater(np.median(result.xyz[-1, :, 2]-offset[2]), 257.)

    def test_flat_growth_in_reverse(self):
        image, p, a = phantom(0., False)
        p[:, 2] = 277
        result = trace(image, p, -a)
        self.assertTrue(result.faces.all())
        self.assertTrue((abs(result.xyz[..., 1]-56.) < 1.).all())
        self.assertLess(result.xyz[-1, :, 2].mean(), 41.)

    def test_no_contrast_abstains(self):
        image = np.full((304, 128, 432), 83, dtype=np.uint8)
        p = plane()[0, ::6]
        a = np.tile([0., 0., 1.], (7, 1))
        result = trace(image, p, a)
        self.assertFalse(result.faces.any())
        self.assertTrue(result.valid[0].all())
        self.assertTrue((result.xyz[~result.valid] == -1.).all())
        with self.assertRaises(ValueError):
            result.save("unused")

    def test_zero_padding_does_not_count_as_support(self):
        image, p, a = phantom(0., False)
        image[150:] = 0
        # Isolate the availability test from the noise-driven estimates.
        curve, _ = initial_line(p, a)
        lattice = curve[None]+np.arange(61)[:, None, None]*np.array([0., 0., 4.])
        with patch("scroll_layers.trace.solve", return_value=(lattice, np.zeros((13, 37)))):
            result = trace(image, p, a)
        self.assertTrue(result.valid[1:7].all())
        self.assertFalse(result.valid[7:].any())

    def test_strict_input_validation(self):
        p = plane()[0, ::6]
        a = np.tile([0., 0., 1.], (7, 1))
        for bad in (p[1:], p*np.nan, p*0, -p):
            with self.assertRaises(ValueError):
                validate(bad, a)
        for bad in (np.zeros_like(p), a*np.nan, p[1:], a[:, ::-1]):
            with self.assertRaises(ValueError):
                validate(p, bad)
        with self.assertRaises(ValueError):
            trace(np.ones((4, 4, 4), dtype=np.uint8), p, a)
        with self.assertRaises(ValueError):
            trace(np.ones((4, 4, 4), dtype=np.uint16), p, a)
        with self.assertRaises(ValueError):
            trace(np.ones((4, 4, 4), dtype=np.uint8), p, a, limit=np.nan)

    def test_disconnected_islands_and_inverted_cells(self):
        grid = plane()
        ok = np.ones(grid.shape[:2], dtype=bool)
        ok[5] = False
        keep = connected(grid, ok)
        self.assertFalse(keep[5:].any())
        self.assertTrue(keep[:5].all())
        grid[2, 4], grid[2, 5] = grid[2, 5].copy(), grid[2, 4].copy()
        regular = regular_faces(grid)
        self.assertFalse(regular[1, 4])
        selected = quadrilaterals(connected(grid, ok))
        self.assertTrue(regular[selected].all())

    def test_chord_kernel_on_affine_ct(self):
        z, y, x = np.mgrid[:23, :27, :29]
        image = np.uint8(x+2*y+3*z)
        p = np.array([[10., 11., 8.]])
        v = np.array([[1., 0., 0.]])
        n = v[:, ::-1].copy()
        result = _kernels.chords(image, p, n, v, np.ones(1), np.zeros(1),
                                 np.ones(3)/3, 2., 1./16., .5, 0.)
        np.testing.assert_allclose(result, .5, atol=1e-6)
        with self.assertRaises(ValueError):
            _kernels.chords(image, p, n, v, np.ones(1), np.zeros(1),
                             np.ones(130), 2., 1., .5, 0.)

    def test_affine_profiles(self):
        z, y, x = np.mgrid[:23, :27, :29]
        image = np.uint8(x+2*y+3*z)
        p = np.array([[[10.5, 11., 8.]]])
        h = np.array([[[1., 0., 0.]]])
        v = np.array([[[0., 1., 0.]]])
        n = np.array([[[0., 0., 1.]]])
        stack = _kernels.profiles(image, p, n, h, v, 3)
        np.testing.assert_allclose(stack[0, 0, 0], np.arange(-3, 4)*3.+56.5)
        np.testing.assert_allclose(stack[1:5, 0, 0, 3], [3.3, 6.6, 7.6, 15.2], atol=2.e-5)

    def test_solver_minimum_and_edges(self):
        depth = np.arange(-3, 4, dtype=np.float32)
        field = np.zeros((18, 7, 7), np.float32)+depth**2
        w = np.ones((2,)+field.shape, np.float32)
        out = _kernels.propagate(field, 0*w, w, 4, 3)
        self.assertTrue((out.argmin(2) == 3).all())
        with self.assertRaises(ValueError):
            _kernels.propagate(field, 0*w, w[..., :-1], 4, 3)


if __name__ == "__main__":
    unittest.main()
