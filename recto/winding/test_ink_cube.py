"""Exercise the crop predictor without external models, data or labels."""

import unittest

import numpy as np
from scipy import ndimage as ndi

from .ink_cube import InkCube
from .ink_field import depth
from .ink_tiles import blocks, tent


class TestInk(unittest.TestCase):
    def test_slope(self):
        n = np.zeros((40, 35, 29, 3), "f4")
        n[:] = (0.0, 0.6, 0.8)
        # A linear potential is exact in the absence of the Laplacian penalty.
        d = depth(n, rate=0.0) / 4.0
        inside = np.s_[10:-10, 10:-10, 10:-10]
        for g, expected in zip(np.gradient(d), (0.0, 0.6, 0.8)):
            np.testing.assert_allclose(g[inside], expected, atol=2.0e-4)
        # With free boundaries the penalty shrinks depth. The angle stays close.
        grad = np.stack(np.gradient(depth(n)), axis=-1)[inside]
        unit = grad / np.linalg.norm(grad, axis=-1, keepdims=True)
        self.assertGreater(float((unit @ n[0, 0, 0]).min()), 0.999)
        self.assertGreater(float(np.linalg.norm(grad, axis=-1).min()), 3.7)

    def test_edges(self):
        q = np.array([[192.0, 192.0, 192.0], [256.0, 256.0, 256.0], [255.8, 256.0, 256.0]])
        count = np.zeros(3)
        for start, ix in blocks(q):
            count[ix] += 1
            self.assertTrue((tent(q[ix] - start) > 0).all())
        self.assertEqual(count.tolist(), [8, 1, 2])

    def test_two_sides(self):
        # A depth ramp identifies a one-plane offset. The magnitude of a row
        # of pins also varies across columns, so forgetting to undo the flip fails.
        z, y, x = np.ogrid[:256, :256, :256]
        raw = np.broadcast_to((35 + x // 2 + y // 8).astype("u1"), (256,) * 3)
        field = InkCube(raw, None, lambda a: a[..., 0] / 255.0)
        origin, got = field.sheet(0)
        region, front, valid = field.leaves.slab(0)
        _, back, _ = field.leaves.slab(0, offset=1.0)
        expected = 0.5 * (front[..., 0] / 255.0 + back[..., -1] / 255.0)
        np.testing.assert_array_equal(origin, [r.start for r in region])
        np.testing.assert_allclose(got, expected * valid, atol=1e-7)
        self.assertEqual(field.calls, 2)
        self.assertGreater(float(got.max()), 0.3)

    def test_slab(self):
        # A periodic stack of planes normal to x. The test reader returns
        # a single plane, allowing an independent check of offset and sign.
        profile = (110 + 45 * np.sin(np.arange(256) * 0.27)).astype("u1")
        cube = np.broadcast_to(profile, (256, 256, 256)).copy()
        field = InkCube(cube, [0.0, 0.0, 1.0], lambda x: x[..., 0] / 255.0)
        surf = field.leaves.slab(0.0)
        region, block, valid = surf
        center = (128 - region[0].start, 128 - region[1].start)
        self.assertTrue(valid[center])
        expected = np.interp(127.5 + np.arange(7.5, -9, -1), np.arange(256), profile)
        np.testing.assert_allclose(block[center], expected, atol=0.01)

        # Querying in a different order must leave all outputs invariant.
        rng = np.random.default_rng(413)
        p = rng.uniform(30, 220, size=(48, 3))
        p[:, 2] = rng.uniform(90, 95, size=len(p))
        got = field.at(p)
        np.testing.assert_array_equal(got, field.at(p[::-1])[::-1])
        self.assertTrue((got > 0.2).all())
        local = np.indices((200, 200, 7), dtype=np.int32).reshape(3, -1).T + [25, 25, 89]
        values = field.voxels(local).reshape(200, 200, 7)
        want = ndi.map_coordinates(values, (p - [25, 25, 89]).T, order=1)
        np.testing.assert_allclose(got, want, atol=1.0e-6)
        np.testing.assert_array_equal(
            field.at(np.array([[255.9, 255.0, 255.0]])), field.at(np.array([[255.0, 255.0, 255.0]]))
        )


if __name__ == "__main__":
    unittest.main()
