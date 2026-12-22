# SPDX-License-Identifier: MIT
import unittest
from types import SimpleNamespace
import numpy as np
from scipy import ndimage as ndi

from .ink_register import register, shift, limit_steps


class RegisterTest(unittest.TestCase):
    def test_slope_sign(self):
        d = np.arange(-25, 26, dtype=float)
        a = np.exp(-0.5 * (d / 3) ** 2)
        b = np.exp(-0.5 * ((d-1) / 3) ** 2)
        flow, _ = shift((100*a)[None], (100*b)[None], d)
        self.assertTrue(0.7 < flow.item() < 1.1)

    def test_neighbors(self):
        r, c = np.indices((41, 52))
        m = np.stack((r*2, c*2, r*0+96), -1).astype("f4")
        m[18:21, 33:35] = np.nan
        v = np.where(r < 17, -15.0, 15.0)
        v[~np.isfinite(m[..., -1])] = np.nan
        z = limit_steps(m, v, np.array([0, 0, 1.]), np.array([14.5, 28.5]))
        self.assertTrue(np.all(z[14:16, 28:30] == 0))
        self.assertTrue(np.isnan(z[19, 34]))
        for k in (0, 1):
            self.assertLessEqual(np.nanmax(abs(np.diff(z, axis=k))), 3.201)

    def test_known_slope(self):
        # The material rises along columns. The proposed sheet starts level.
        r, c = np.indices((96, 96), dtype="f4")
        r = 30 + 2*r
        c = 30 + 2*c
        original = np.stack((r,c,np.full_like(r,128)),axis=2)
        x = np.arange(256,dtype="f4")
        y = 128 + (x-126)*.065
        s = 60 + 110*np.exp(-0.5*((x[None, :] - y[:, None])/3)**2)
        raw = np.broadcast_to(np.rint(s).astype("u1"), (256,)*3)
        chart = SimpleNamespace(
            cube=raw, ax=np.eye(3),
            coords=lambda q: (q[:, :2]-30, np.zeros(len(q))),
        )
        seed = np.array([126.,126.,128.])
        out = register(chart, seed, original)
        self.assertTrue(np.array_equal(out[48,48],seed))
        self.assertTrue(np.allclose(original[..., :2],out[..., :2]))
        e = np.abs(out[..., 2] - (128+(c-126)*.065))
        self.assertLess(e[12:-12,12:-12].mean(),0.55)


if __name__ == "__main__":
    unittest.main()
