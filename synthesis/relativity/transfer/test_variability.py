import unittest
import numpy as np
from . import variability as v


class Moments(unittest.TestCase):
    def test_shared_orientation(self):
        z = np.array([[1 + 1j, 3 + 1j, 2 - 2j], [1 - 1j, 3 - 1j, 2 + 2j]])
        idx = np.array([[0], [1], [2]])
        triple = v.triples(z, idx)
        # One orientation for all three baselines in an exposure.
        np.testing.assert_allclose(triple.mean(axis=0), [-4])
        self.assertAlmostEqual(
            v.triples(z.mean(axis=0, keepdims=True), idx)[0, 0].real, 6.0
        )

    def test_panel(self):
        y = v.r.archive(v.r.TRAIN)
        cal = v.m.calibration(y)
        grid = v.panel(y, cal)
        rng = np.random.default_rng(42)
        z = 0.1 * (
            rng.normal(size=(5, len(y.time))) + 1j * rng.normal(size=(5, len(y.time)))
        )
        g = v.quadratic(grid, z)
        self.assertAlmostEqual(g[3, 3], v.m.score(y, z[3], cal, False)["day"], places=7)
        self.assertLess(np.linalg.norm(g - g.T), 1.0e-9)

    def test_optimum(self):
        rng = np.random.default_rng(451)
        a = rng.normal(size=(10, 9))
        p = np.array([0.125, 0.25, 0.25, 0.125])
        expected = v.weights(p, [0.08, -0.05, -0.2, 0.11])
        a -= np.outer(a @ expected, np.ones(9))
        w = v.fit_signs(a.T @ a, p)
        np.testing.assert_allclose(w, expected, atol=1.0e-10)
        w = v.fit_signs(np.eye(9), p)
        self.assertAlmostEqual(sum(w), 1)
        self.assertTrue(min(w) >= 0.0)
        np.testing.assert_allclose(w[1:5], w[5:])
        self.assertRaises(ValueError, v.reduce, [])

    def test_equivalent(self):
        a, b = v.candidates(8)
        self.assertLess(len(a), sum(map(len, b)))
        for first, group in zip(a, b):
            for mass in group:
                np.testing.assert_allclose(
                    [sum(first), first[0] - first[2], first[1] - first[3]],
                    [sum(mass), mass[0] - mass[2], mass[1] - mass[3]],
                )
