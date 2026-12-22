# SPDX-License-Identifier: MIT
import itertools, unittest
import numpy as np
from pathlib import Path
from types import SimpleNamespace
from . import ink_link as link


def make(center, levels, scores):
    # All boxes see the same grid in YX at slightly different absolute Z.
    obj = SimpleNamespace(
        center=np.zeros(3),
        base=np.array([center, 0, 0]),
        shift=np.array([16, 16]),
        ax=np.eye(3)[[1, 2, 0]],
    )
    a, b = 2 * np.indices((17, 17)) - 16
    g = [np.stack((np.full(a.shape, d - center), a, b), -1).astype("f") for d in levels]
    r = [dict(offset=d, rank_score=s, boxes=1) for d, s in zip(levels, scores)]
    probes = [z[::8, ::8].reshape(-1, 3) + obj.base for z in g]
    return link.Box(Path("."), obj, "test", r, g, probes)


class TestSelection(unittest.TestCase):
    def test_exact(self):
        rng = np.random.default_rng(744)
        for n in range(1, 7):
            for _ in range(6):
                a = {i: rng.normal(size=rng.integers(1, 5)) for i in range(n)}
                b = {
                    (i, j): rng.normal(size=(len(a[i]), len(a[j])))
                    for i in a
                    for j in a
                    if i < j and rng.random() < 0.58
                }

                def score(x):
                    return sum(v[x[i]] for i, v in a.items()) + sum(
                        t[x[i], x[j]] for (i, j), t in b.items()
                    )

                actual, _ = link.eliminate(a, b)
                want = max(score(x) for x in itertools.product(*(range(len(v)) for v in a.values())))
                self.assertAlmostEqual(want, score(actual), places=11)

    def test_limit(self):
        with self.assertRaises(ValueError):
            link.eliminate({0: [1, 2], 1: [2, 1]}, {(0, 1): np.ones((2, 2))}, max_states=3)

    def test_choice(self):
        a, b, c = make(32, [10, 26], [4, 2]), make(96, [10, 26], [3, 4]), make(480, [10, 26], [1, 2])
        e = link.edge(a, b)
        np.testing.assert_allclose(e, link.edge(b, a).T)
        np.testing.assert_allclose(e, [[1, np.exp(-8)], [np.exp(-8), 1]])
        z = link.solve([a, b, c])
        self.assertEqual(z["edges"], [[0, 1]])
        self.assertEqual(z["rules"]["independent"]["choices"], [10, 26, 26])
        self.assertEqual(z["rules"]["linked"]["choices"], [10, 10, 26])
        self.assertEqual(z["rules"]["agreement"]["choices"], [10, 10, 10])

    def test_holes(self):
        a, b = make(32, [10], [4]), make(96, [10], [8])
        b.sheets[0][:] = np.nan
        b.probes[0] = np.empty((0, 3))
        self.assertEqual(link.edge(a, b).item(), 0.0)

    def test_empty(self):
        self.assertEqual(link.solve([make(0, [], [])])["rules"]["linked"]["choices"], [None])
        with self.assertRaises(ValueError):
            link.solve([make(210, [], []), make(210, [], [])])


if __name__ == "__main__":
    unittest.main()
