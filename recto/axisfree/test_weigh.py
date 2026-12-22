"""Synthetic checks. Run: python -m unittest recto.axisfree.test_weigh"""

import tempfile
import unittest

import numpy as np

from recto.axisfree.field import Field
from recto.axisfree.test_axisfree import tile
from recto.axisfree.weigh import confirmed, weigh


class Weight(unittest.TestCase):
    def test_a_missed_sheet_is_too_heavy(self):
        """Sheets of one thickness, some pressed together and some far apart. The network misses one of them."""
        shape, thick = (64, 512, 512), 6
        place = np.cumsum([20, 9, 14, 8, 20, 8, 9, 16, 9, 12, 10, 8, 18, 9, 11, 8, 15, 9, 10, 9, 12, 8, 16, 9, 10])
        x = np.arange(shape[2])
        sheet = np.min([np.where((x >= p) & (x < p + thick), 0, 1) for p in place], 0) == 0
        ct = np.broadcast_to(np.where(sheet, 120, 40), shape).astype(np.uint8)
        coarse = ct.reshape(16, 4, 128, 4, 128, 4).mean((1, 3, 5)).round().astype(np.uint8)
        with tempfile.TemporaryDirectory() as folder:
            field = Field([tile(folder, np.full(shape, 9.0), ct4=coarse, scale=1.0)])
            y = np.arange(520, 1000, 12.0)
            seen = np.delete(place, 12) + 700.0  # the sheet that the network missed
            point = np.array([[1032, b, a] for a in seen for b in y])
            outward = np.r_[np.arange(len(y), len(point)), np.full(len(y), -1)]
            trust = np.where(outward >= 0, 1.0, 0.0)
            k = np.flatnonzero(outward >= 0)
            weight = weigh(point[k], point[outward[k]], field).reshape(-1, len(y))
            kept, heavy, weighed = confirmed(point, outward, trust, field)
        missed = np.arange(len(weight)) == 11
        self.assertLess(abs(weight[~missed] - 1).max(), 0.25)
        self.assertLess(abs(weight[missed] - 2).max(), 0.25)
        self.assertEqual((heavy, weighed), (len(y), len(k)))
        self.assertEqual(np.flatnonzero((trust > 0) & (kept == 0)).tolist(), k.reshape(-1, len(y))[11].tolist())

    def test_a_tile_without_density_is_refused(self):
        with tempfile.TemporaryDirectory() as folder:
            field = Field([tile(folder, np.zeros((8, 8, 8)), scale=1.0)])
            with self.assertRaisesRegex(ValueError, "ct4"):
                weigh(np.zeros((1, 3)), np.ones((1, 3)), field)


if __name__ == "__main__":
    unittest.main()
