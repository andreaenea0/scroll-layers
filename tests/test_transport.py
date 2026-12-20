"""Signed depth transport on a rectangular chart at both native resolutions."""
import contextlib
import io
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from scroll_layers._offset import _stencils
from scroll_layers._profiles import SCALE, SIDE, _keys, sample_stack, spacing
from scroll_layers.cli import main
from scroll_layers.draft_cli import _read
from scroll_layers.transport import _compose, _depth, _edges, _motion, _whiten, proposal
from tests.test_lattice import sample
from tests.test_span import plane, scene


class Transport(unittest.TestCase):
    def test_signed_edges_on_non_square_array(self):
        y, x = np.indices((7, 11))
        reference = (.02*y**2-.01*x**2+.023*x*y)
        for step in (1, 2):
            def flow(h):
                vel = np.repeat(np.diff(h, axis=0)/SCALE/step, SCALE, axis=0)
                table = np.repeat(vel[..., None], 21, axis=-1)
                return table, np.ones_like(table)
            values, weights = _edges([flow(reference), flow(reference.T)], step, reference)
            expected = _stencils(reference.shape)[2]@reference.ravel()
            np.testing.assert_allclose(values, expected, atol=1e-12)
            np.testing.assert_allclose(weights, 1.)
            with self.assertRaises(ValueError):
                _compose(*flow(reference.T), step, reference)

    def test_polarity_and_shift_sign(self):
        rows, cols = np.indices((21, 16))
        z = np.arange(2*SIDE+1)-SIDE
        # The same narrow peak moves to increasing depths along rows.
        for sign in (-1, 1):
            data = 128+sign*65*np.exp(-.5*((z-(rows[..., None]-10)*.65)/2.)**2)
            v, w = _motion(*_whiten(data.astype(np.uint8)))
            self.assertGreater(float(np.median(v[:, :, 10])), .35)
            self.assertGreater(float(np.median(w[:, :, 10])), .1)

    def test_reversing_normal_and_transposing_chart(self):
        # A chart transpose also flips the physical normal. Gradients along
        # columns change in the original row order, including on rectangles.
        rng = np.random.default_rng(167)
        yy, xx, z = np.ogrid[:31, :46, -SIDE:SIDE+1]
        height = 4.*np.sin(yy/8.)*np.sin(xx/9.)
        ct = 95+70*np.exp(-.5*((z-height)/2.8)**2)+rng.normal(0, 3, (31, 46, 69))
        ct = ct.clip(1, 255).astype("u1")
        prior = plane()
        fixed = np.zeros(prior.shape[:2], bool)
        fixed[::6, ::9] = True
        h, risk, g = _depth(ct, prior, fixed, 1)
        h2, risk2, g2 = _depth(ct.swapaxes(0, 1)[..., ::-1],
                               prior.swapaxes(0, 1), fixed.T, 1)
        self.assertAlmostEqual(g, g2)
        self.assertGreater(float(abs(h).max()), .6)
        np.testing.assert_allclose(h, -h2.T, atol=1e-4)
        np.testing.assert_allclose(risk, risk2.T, atol=1e-4)

    def test_profile_bounds(self):
        rng = np.random.default_rng(954)
        shape = np.array([383, 420, 325])
        g = rng.random((11, 12, 3))*shape[::-1]
        g[0, :3] = [[127., 129., 252.], [1., 0., 0.], [256., 256., 256.]]
        n = rng.normal(size=g.shape)
        n /= np.linalg.norm(n, axis=2, keepdims=True)
        for step in (1, 2):
            keys = set(_keys(g, n, SIDE*step, shape))
            for z in range(-SIDE*step, SIDE*step+1, step):
                p = (g+z*n)[:, :, ::-1].reshape(-1, 3)
                for corner in (np.floor(p), np.ceil(p)):
                    keep = ((corner >= 0) & (corner < shape)).all(1)
                    self.assertTrue(set(map(tuple, corner[keep].astype(int)//128)) <= keys)

    def test_flat_and_empty(self):
        g = sample()
        image = np.zeros_like(scene())
        raw, prior, n, fixed, step, info = sample_stack(image, g, 8.)
        self.assertEqual(step, 1)
        self.assertEqual(raw.shape, (31, 46, 69))
        self.assertTrue(np.allclose(prior, plane()))
        self.assertTrue(np.allclose(n[..., 1], 1.))
        self.assertTrue(info[0]["ct_sha256"])
        h, risk, _ = _depth(raw, prior, fixed, step)
        np.testing.assert_array_equal(h, np.zeros_like(h))
        self.assertTrue(np.isfinite(risk).all())
        with self.assertRaises(ValueError):
            _depth(raw[:, 1:], prior, fixed, step)
        with self.assertRaises(ValueError):
            sample_stack(image[:100], g, 2.4)
        for bad in (None, True, 0., -1., np.nan, np.inf, 123.):
            with self.assertRaises(ValueError):
                spacing(bad)

    def test_native_sampling(self):
        g = sample()
        for um in (2.4, 8.64):
            p, base, risk, fixed, info = proposal(scene(), g, um)
            self.assertTrue(np.isfinite(risk).all())
            np.testing.assert_array_equal(p[fixed], g.xyz.reshape(-1, 3))
            self.assertTrue(np.allclose(base, plane()))
            self.assertLess(float(np.max(abs(p-base))), 1.)
            self.assertEqual(info["step"], 2 if um < 4 else 1)

    def test_interactive_flow(self):
        with tempfile.TemporaryDirectory() as folder, contextlib.redirect_stdout(io.StringIO()):
            root = Path(folder)
            path = root/"vol.npy"
            np.save(path, scene())
            marks = root/"marks.json"
            marks.write_text(json.dumps(sample().record()))
            cmd = ["draft", "--fit", "transport", "--volume", str(path),
                   "--anchors", str(marks), "--voxel-um", "8.", "--budget", "4"]
            base, new = root/"first", root/"second"
            self.assertEqual(main(cmd+["--out", str(base)]), 0)
            state, meta = _read(base)
            self.assertEqual(meta["fit"], "transport")
            self.assertEqual(meta["transport"]["step"], 1)
            markers = json.loads((base/"inspect.json").read_bytes())
            markers["collections"]["1"]["points"]["1"]["p"][1] += .5
            changes = root/"moves.json"
            changes.write_text(json.dumps(markers))
            self.assertEqual(main(["revise", "--draft", str(base), "--volume", str(path),
                                   "--edited", str(changes), "--out", str(new)]), 0)
            updated, now = _read(new)
            self.assertEqual(now["transport"], meta["transport"])
            self.assertEqual(now["previous"], meta["surface_uuid"])
            self.assertTrue(updated["fixed"].sum() > state["fixed"].sum())
            np.save(path, np.zeros_like(scene()))
            self.assertEqual(main(cmd+["--out", str(root/"none")]), 3)
            self.assertFalse((root/"none").exists())
