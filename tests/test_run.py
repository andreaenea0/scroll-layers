"""Check reruns, version binding and the separation between inference and scoring."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

from bench.run import _identity, _predict, read_prediction
from scroll_layers.trace import Trace, DEFAULT_LIMIT
from scroll_layers.volume import Window


class ReplayTest(unittest.TestCase):
    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        root = Path(directory.name)
        self.path = root/"a.npz"
        yy, xx = np.mgrid[:13, :37]
        xyz = np.stack((10.*xx, 40.+0*xx, yy*20.), axis=2)
        ok = np.full((13, 37), True)
        self.trace = Trace(xyz, ok, np.ones_like(xx, dtype=float), DEFAULT_LIMIT)
        self.prompt = dict(seed=xyz[0, ::6].tolist(), advance=[[0., 0., 1.]]*7, volume_url="scan")
        self.identity = _identity(self.prompt, "abc")
        self.task = (self.prompt, self.identity, self.path, root, False, 2)

    def test_prompt_and_source_binding(self):
        with patch("bench.run.PublicScan") as scan, patch("bench.run.trace") as solver:
            image = np.zeros((2, 2, 2), dtype=np.uint8)
            start = (0, 0, 0)
            scan.return_value.window.return_value = Window(image, start, (start,), "abc")
            solver.return_value = self.trace
            result = _predict(self.task)
            solver.assert_called_once_with(image, self.prompt["seed"], self.prompt["advance"], origin=start)
            self.assertEqual(result["blocks"], 1)
            self.assertEqual(result, _predict(self.task))
            self.assertEqual(solver.call_count, 1)
            t, _ = read_prediction(self.path, self.identity)
            np.testing.assert_array_equal(t.xyz, self.trace.xyz)
            for identity in (_identity(self.prompt, "xyz"), _identity({}, "abc")):
                with self.assertRaises(ValueError):
                    read_prediction(self.path, identity)

            with np.load(self.path) as data:
                damaged = dict(data)
            damaged["xyz"][4, 5, 1] += 1.
            np.savez(self.path, **damaged)
            with self.assertRaises(ValueError):
                _predict(self.task)

    def test_worker_failure_is_not_saved(self):
        with patch("bench.run.PublicScan", side_effect=ValueError("incomplete")):
            with self.assertRaises(ValueError):
                _predict(self.task)
        self.assertFalse(self.path.exists())


if __name__ == "__main__":
    unittest.main()
