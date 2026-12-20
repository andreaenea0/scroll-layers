"""Exercise the optional local Zarr readers without any network requests."""
import importlib.util
from pathlib import Path
import tempfile
import unittest

import numpy as np

from scroll_layers._profiles import sample_stack
from scroll_layers.volume import local_array
from tests.test_lattice import sample
from tests.test_span import scene


@unittest.skipUnless(importlib.util.find_spec("zarr"), "install the zarr extra to test local stores")
class LocalZarr(unittest.TestCase):
    def test_group_level_zero_and_direct_array(self):
        import zarr

        reference = scene()
        expected = sample_stack(reference, sample(), 8.64)
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)/"native.ome.zarr"
            group = zarr.open_group(str(root), mode="w")
            # Deliberately use a different physical chunk size than
            # the 128-cubed chunks requested by the sampling library.
            level = group.create("0", shape=reference.shape, dtype="u1", chunks=(80, 64, 96))
            level[:] = reference
            for path in (root, root/"0"):
                scan = local_array(path)
                self.assertEqual(tuple(scan.shape), reference.shape)
                actual = sample_stack(scan, sample(), 8.64)
                for k in range(4):
                    np.testing.assert_array_equal(actual[k], expected[k])
                self.assertEqual(expected[-1], actual[-1])
