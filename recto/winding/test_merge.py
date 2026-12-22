# SPDX-License-Identifier: MIT
"""Small, deterministic synthetic tests. No scan or reference files."""
from pathlib import Path
from types import SimpleNamespace
import json
import tempfile
import unittest

import numpy as np
from scipy import ndimage as ndi

from . import ink_merge as merge


ORIGIN = np.array([7150.0, 5342.0, 4201.0])


def flat(y, x):
    return 0.0 * x


def curved(y, x):
    return 0.0008 * x * x + 0.085 * y + 2.3 * np.cos(0.037 * y + 0.016 * x)


def reader(y, x):
    return 0.48 + 0.24 * np.sin(0.048 * y - 0.025 * x) + 0.21 * np.cos(0.033 * x + 0.072 * y)


def lattice(grid):
    """Same 00-to-11 triangles as Ink Reread, no interpolation through holes."""
    y, x = np.indices(2 * np.array(grid.shape[:2]) - 1, dtype="i4")
    i = np.minimum(y // 2, grid.shape[0] - 2)
    j = np.minimum(x // 2, grid.shape[1] - 2)
    u = ((y - 2 * i) * 0.5)[..., None]
    v = ((x - 2 * j) * 0.5)[..., None]
    return (
        (1.0 - np.maximum(u, v)) * grid[i, j]
        + np.maximum(u - v, 0.0) * grid[i + 1, j]
        + np.minimum(u, v) * grid[i + 1, j + 1]
        + np.maximum(v - u, 0.0) * grid[i, j + 1]
    )


def chart(
    x0,
    y0=0.0,
    *,
    size=(64, 82),
    angle=0.0,
    tilt=0.0,
    swap=False,
    signs=(1, 1, 1),
    height=flat,
    mask=None,
    score=reader,
    valid=None
):
    """Make an oblique scanner-local chart with an analytic height in global space."""
    axis = np.array([0.0, -np.sin(tilt), np.cos(tilt)])
    row = np.array([1.0, 0.0, 0.0])
    col = np.cross(axis, row)
    t = np.cos(angle) * row + np.sin(angle) * col
    r = np.cross(axis, t)
    ax = np.stack([r, t, axis] if swap else [t, r, axis]) * np.asarray(signs)[:, None]
    shift = np.asarray(size)
    center = np.array([223.5, 223.5, 223.5])
    base = np.floor(ORIGIN + [y0, x0, 0.0] - center)
    cam = SimpleNamespace(base=base, ax=ax, center=center, shift=shift)
    coords = np.moveaxis(np.indices(shift + 1), 0, -1) * 2 - shift
    p = center + coords @ ax[:2]
    for _ in range(10):
        y, x, z = np.moveaxis(p + base - ORIGIN, -1, 0)
        p += ((height(y, x) - z) / ax[2, 2])[..., None] * ax[2]
    if mask is not None:
        p[mask(y, x)] = np.nan
    g = (p + base).astype("f4") - base.astype("f4")
    l = lattice(g) + base - ORIGIN
    y, x, _ = np.moveaxis(l, -1, 0)
    ok = np.isfinite(l).all(-1)
    if valid is not None:
        ok &= valid(y, x)
    q = np.where(ok, score(y, x), np.nan).astype("f4")
    return cam, g, ok, q


def rotated(height=curved):
    return [
        chart(-96.0, angle=0.39, tilt=0.19, signs=(-1, 1, -1), height=height),
        chart(-19.0, angle=1.35, tilt=-0.21, swap=True, signs=(1, -1, 1), height=height),
        chart(52.0, angle=-0.23, tilt=0.07, signs=(-1, -1, -1), height=height),
        chart(124.0, angle=0.16, tilt=-0.3, swap=True, signs=(1, -1, -1), height=height),
    ]


def quality(m, height=flat):
    y, x, z = np.moveaxis(m.grid.astype(float) - ORIGIN, -1, 0)
    e = abs(z - height(y, x))
    sy, sx, _ = np.moveaxis(lattice(m.grid) - ORIGIN, -1, 0)
    err = abs(m.prob - reader(sy, sx))[m.valid]
    return dict(
        pixels=int(m.valid.sum()),
        vertices=int(np.isfinite(z).sum()),
        off_layer=int((e > 4).sum()),
        max_geometry=float(np.nanmax(e)),
        mean_score=float(err.mean()) if len(err) else None,
        max_score=float(np.max(err)) if len(err) else None,
    )


def wrap(y, x):
    return flat(y, x) + 13.0


def drift(y, x):
    return 14.0 * np.clip((x + 15.0) / 30.0, 0.0, 1.0)


def discontinuity(y, x):
    return np.where(x > 0.0, 14.0, 0.0)


def mismatch(y, x):
    return 2.85 * np.cos((x - 40.0 - 0.2 * y) * np.pi / 52.0)


def hole(y, x):
    return (x - 20) ** 2 + (y - 12) ** 2 < 31**2


def wrong_score(y, x):
    return flat(y, x) + 0.99


class MergeTests(unittest.TestCase):
    def assert_complete(self, result):
        ok = np.isfinite(result.grid).all(-1)
        np.testing.assert_array_equal(ok, result.owner >= 0)
        live = merge._quads(ok)
        self.assertEqual(ndi.label(live)[1], 1)
        np.testing.assert_array_equal(merge._vertices(live), ok)
        l = lattice(result.grid)
        self.assertEqual(result.valid.shape, l.shape[:2])
        self.assertTrue(np.isfinite(l[result.valid]).all())
        self.assertTrue(np.isfinite(result.prob).all())
        self.assertFalse(result.prob[~result.valid].any())
        for axis in (0, 1):
            lengths = np.linalg.norm(np.diff(result.grid, axis=axis), axis=-1)
            self.assertLessEqual(np.nanmax(lengths), 6.401)
        json.dumps(result.diagnostics, allow_nan=False)

    def test_exact_identity_with_boundary(self):
        item = chart(0.0)
        m = merge.merge([item, item, item])
        self.assert_complete(m)
        np.testing.assert_array_equal(m.grid, item[1] + item[0].base)
        np.testing.assert_array_equal(m.valid, item[2])
        np.testing.assert_array_equal(m.prob, item[3])

    def test_curvature_and_signs(self):
        for mode in ("control", "robust"):
            m = merge.merge(rotated(), mode=mode)
            self.assert_complete(m)
            q = quality(m, curved)
            self.assertGreater(q["pixels"], 54000)
            self.assertLess(q["max_geometry"], 0.008)
            self.assertLess(q["max_score"], 0.0005)
            self.assertTrue(np.allclose(m.camera.ax @ m.camera.ax.T, np.eye(3)))
            self.assertTrue(np.all(m.camera.base == 0))

    def test_unrelated_layer_cannot_supply_reader(self):
        a = [chart(-64.0), chart(0.0, height=wrap, score=wrong_score), chart(64.0)]
        m = merge.merge(a)
        simple = merge.merge(a, mode="control")
        self.assert_complete(m)
        self.assertEqual(m.diagnostics["excluded"], [1])
        self.assertEqual(m.diagnostics["reader_pixels_by_source"][1], 0)
        self.assertLess(quality(m)["max_score"], 0.0001)
        self.assertGreater(m.valid.sum(), 2 * simple.valid.sum())
        np.testing.assert_array_equal(m.camera.ax, simple.camera.ax)

    def test_drifting_layer_and_discrete_step(self):
        for fn in (drift, discontinuity):
            a = [chart(-64.0), chart(0.0, height=fn, score=wrong_score), chart(64.0)]
            m = merge.merge(a)
            self.assert_complete(m)
            q = quality(m)
            self.assertGreater(q["vertices"], 9000)
            self.assertEqual(q["off_layer"], 0)
            self.assertLess(q["max_geometry"], 0.002)
            if fn == drift:
                simple = merge.merge(a, mode="control")
                self.assertGreater(quality(simple)["off_layer"], 1200)

    def test_reject_tail_behind_disagreement(self):
        items = [chart(-112.0), chart(-56.0), chart(0.0, height=drift)]
        m = merge.merge(items)
        self.assert_complete(m)
        self.assertGreater(m.diagnostics["sources"][2]["unlinked"], 1000)
        self.assertEqual(quality(m)["off_layer"], 0)
        # Preserve the uncertainty as missing area.
        self.assertLess(np.nanmax(m.grid[..., 1]) - ORIGIN[1], 30.0)

    def test_cut_quality_and_no_crossfade(self):
        a = [chart(-100.0), chart(0.0, height=mismatch), chart(100.0)]
        m, c = merge.merge(a), merge.merge(a, mode="control")
        self.assert_complete(m)
        self.assertGreater(m.diagnostics["quads"], 0.99 * c.diagnostics["quads"])
        self.assertLess(
            m.diagnostics["seam_depth_gap"]["p95"], 0.4 * c.diagnostics["seam_depth_gap"]["p95"]
        )
        p = m.grid.astype(float) - ORIGIN
        y, x, z = np.moveaxis(p, -1, 0)
        expected = np.where(m.owner == 1, mismatch(y, x), 0.0)
        self.assertLess(np.nanmax(abs(z - expected)), 0.01)

    def test_geometric_hole(self):
        items = [chart(x, mask=hole, angle=t) for x, t in zip((-64, 0, 64), (0.3, -0.24, 0.12))]
        m = merge.merge(items)
        self.assert_complete(m)
        y, x, _ = np.moveaxis(lattice(m.grid) - ORIGIN, -1, 0)
        self.assertFalse(((x - 20) ** 2 + (y - 12) ** 2 < 28**2).any())
        self.assertGreater(m.valid.sum(), 24000)

    def test_reader_mask_and_fallback(self):
        a = chart(0.0, valid=lambda y, x: x < -5.0)
        b = chart(0.0, valid=lambda y, x: x > 5.0)
        c = chart(0.0, valid=lambda y, x: np.zeros(x.shape, dtype=bool))
        m = merge.merge([a, b, c])
        self.assert_complete(m)
        np.testing.assert_array_equal(m.valid, a[2] | b[2])
        self.assertLess(quality(m)["max_score"], 0.00001)
        self.assertEqual(m.diagnostics["reader_pixels_by_source"][2], 0)
        r = merge.merge([c, c, c])
        np.testing.assert_array_equal(r.grid, m.grid)
        self.assertEqual(int(r.valid.sum()), 0)

    def test_reversed_triangles(self):
        a = chart(0.0, tilt=0.93)
        c, p, valid, prob = a
        j = np.indices(p.shape[:2])[1]
        # The tangent displacement must exceed 2/(cos(tilt)*sin(tilt))
        # per column to actually turn the local Jacobian negative.
        p += (15.0 * np.sin(0.35 * j))[..., None] * c.ax[2]
        r = merge.merge([chart(-12.0), chart(12.0), chart(0.0), a])
        self.assert_complete(r)
        self.assertGreater(r.diagnostics["sources"][3]["reversed"], 0)
        self.assertGreater(r.diagnostics["sources"][3]["duplicate_rays"], 0)
        self.assertLess(quality(r)["max_geometry"], 0.001)

    def test_box_and_validation(self):
        c, g, v, p = chart(0.0)
        b = SimpleNamespace(obj=c, uid="same")
        a = (b, g, v, p)
        self.assert_complete(merge.merge([a]))
        with self.assertRaises(ValueError):
            merge.merge([a, (SimpleNamespace(obj=c, uid="other"), g, v, p)])
        with self.assertRaises(ValueError):
            merge.merge([(c, g, v[:-1], p)])
        with self.assertRaises(ValueError):
            merge.merge([(c, g + 0.25, v, p)])
        with self.assertRaises(ValueError):
            merge.merge([(c, np.full_like(g, np.nan), v, p)])

    def test_export(self):
        import tifffile

        a = chart(0.0, mask=hole)
        m = merge.merge([a])
        with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as tmp:
            out = Path(tmp) / "test.tifxyz"
            m.export(out, "synthetic")
            meta = json.loads((out / "meta.json").read_text())
            self.assertEqual(meta["scale"], [0.5, 0.5])
            self.assertEqual(meta["volume"], "synthetic")
            recovered = np.stack([tifffile.imread(out / (axis + ".tif")) for axis in "zyx"], -1)
            np.testing.assert_array_equal(recovered, np.where(m.owner[..., None] >= 0, m.grid, -1.0))
            with self.assertRaises(FileExistsError):
                m.export(out)


if __name__ == "__main__":
    unittest.main()
