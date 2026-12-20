"""Small offline checks for the geometric selector and sparse input boundary."""

import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from .audit import audit, possible_intersections
from .regions import (ROOT, encode, geometry, guides, inspect, options,
                     separate, sha, source_files)


def surface(bent=True):
    r, c = np.indices((61, 61), dtype=float)
    a = (c-30)*.02
    x = 2000+1000*np.sin(a) if bent else 2000+20*c
    z = 2000+1000*np.cos(a) if bent else np.full_like(r, 2000.)
    return np.stack((x, 2000+20*r, z), axis=-1)


class TestRegions(unittest.TestCase):
    def test_curvature_and_area(self):
        shape = (10000,)*3
        grid = geometry(surface(), shape)
        choices = options(grid, 60, 8.64, "example", "src")
        self.assertEqual(len(choices), 1)
        self.assertEqual(choices[0][1:], (0, 0))
        result, xyz = inspect(grid, 0, 0, 60, 8.64, [])
        self.assertGreater(result["angular_dispersion_deg"], 12)
        area = 3600*20*2000*np.sin(.01)*(.000864**2)
        self.assertAlmostEqual(result["area_cm2"], area, places=7)
        self.assertEqual(audit(xyz, 8.64)["possible_contacts"], 0)
        self.assertFalse(options(geometry(surface(False), shape), 60, 8.64, "case", "src"))
        self.assertFalse(options(grid, 60, 4., "case", "src"))

    def test_invalid_vertices_and_edges(self):
        for v in ([-1, -1, -1], [1e6, 1, 1], [np.nan, 1, 2], [100, 100, 100]):
            xyz = surface()
            xyz[30, 30] = v
            self.assertFalse(options(geometry(xyz, (10000,)*3), 60, 8.64, "case", "src"))
        xyz = surface()
        xyz[30, 30] = xyz[30, 31]
        self.assertFalse(geometry(xyz, (10000,)*3).good[29, 30])

    def test_strict_separation(self):
        box = [(np.zeros(3), np.full(3, 10.))]
        self.assertFalse(separate(np.array([138., 0, 0]), np.full(3, 200.), box))
        self.assertTrue(separate(np.array([139., 0, 0]), np.full(3, 200.), box))

    def test_triangle_contacts(self):
        triangle = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]]
        a = np.array([triangle]*4)
        b = a.copy()
        b[0] += [.1, .1, 0.]
        b[1] += [.8, .8, 0.]
        b[2] = [[.1, .1, 1.], [.1, .1, -1.], [.5, .5, 1.]]
        b[3] += [0., 0., .1]
        self.assertEqual(possible_intersections(a, b).tolist(), [True, False, True, False])

    def test_guide_inputs(self):
        case = dict(scroll="PHerc1203", voxel_um=9.362, volume="20250820131727")
        a = surface()
        doc = guides(case, a)
        self.assertEqual(set(doc), {"rows", "cols", "xyz", "volume_url"})
        self.assertEqual(np.array(doc["xyz"]).shape, (6, 21, 3))
        self.assertEqual(np.array(guides(case, a, 12)["xyz"]).shape, (6, 6, 3))
        a[1, 2] += 500
        self.assertEqual(guides(case, a), doc)
        self.assertEqual(doc["rows"][-1], 60)
        self.assertEqual(doc["cols"][-1], 60)

    def test_pinned_inputs(self):
        source_data = (ROOT / "sources.json").read_bytes()
        selection = json.loads((ROOT / "first/selection.json").read_bytes())
        self.assertEqual(sha(source_data), selection["sources_sha256"])
        for name, stride, expected in (("guides", 3, "all_guides_sha256"),
                                      ("stress", 12, "stress_guides_sha256")):
            raw = (ROOT / "first" / f"{name}.json").read_bytes()
            self.assertEqual(sha(raw), selection[expected])
            cases = json.loads(raw)
            self.assertEqual(cases.keys(), selection["cases"].keys())
            for key, rec in cases.items():
                desc = selection["cases"][key]
                n = desc["cells_per_side"]
                self.assertEqual(set(rec), {"rows", "cols", "xyz", "volume_url"})
                self.assertEqual(rec["rows"], list(range(0, n+1, 12)))
                self.assertEqual(rec["cols"], list(range(0, n+1, stride)))
                self.assertEqual(np.shape(rec["xyz"]), (n//12+1, n//stride+1, 3))
                if stride == 3:
                    self.assertEqual(sha(encode(rec)), desc["guides_sha256"])
        small, large = (np.array(selection["cases"]["1203-"+k]["bbox_xyz"])
                        for k in ("small", "large"))
        self.assertTrue(separate(*small, [large]))

    def test_source_guard(self):
        key = "20251028222030"
        spec = json.loads((ROOT / "sources.json").read_bytes())["PHerc0800"][key]
        with tempfile.TemporaryDirectory(dir=ROOT) as folder:
            cache = Path(folder)
            args = cache, [], False
            with self.assertRaises(FileNotFoundError):
                source_files("PHerc0800", key, spec, *args)
            with self.assertRaises(ValueError):
                source_files("PHerc0800", key, {**spec, "url": "https://example.org"}, *args)
            local = cache / "PHerc0800" / key
            local.mkdir(parents=True)
            (local / "meta.json").write_bytes(b"{}")
            with self.assertRaisesRegex(ValueError, "digest"):
                source_files("PHerc0800", key, spec, *args)


if __name__ == "__main__":
    unittest.main()
