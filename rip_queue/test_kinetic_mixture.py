"""Counts, forward contrast, and constraints under a common distribution."""

import unittest
import numpy as np
from . import kinetic_mixture as km


class Mixtures(unittest.TestCase):
    def test_limit(self):
        a = np.array([[[0.45, 1.0], [0.001, 1.0]], [[0.40, 1.0], [0.004, 1.0]]])
        v = km.contrast(a)
        self.assertAlmostEqual(v[0, 0], 0.45)
        np.testing.assert_allclose(v.mean(axis=0), [0.425, 0.0025])
        self.assertLess(v[1, 0] / v[1, 1], km.BAND["lower"])
        self.assertGreater(v[0, 0] / v[0, 1], km.BAND["upper"])
        with self.assertRaises(ValueError):
            km.contrast(a * np.array([[1.0, 2.0], [1.0, 1.0]]))

    def test_joint(self):
        labels = [
            (54.4, 34, 8, dict(lower=0.4, observed=0.5, upper=0.6, priority=True))
        ]
        z = km.decide(np.array([[[0.1, 1.0]], [[0.9, 1.0]]]), labels, np.array([4, 8]))
        self.assertAlmostEqual(z["prediction"][0], 0.5)
        self.assertEqual(len(z["weights"]), 2)
        z = km.decide(np.array([[[0.1, 1.0]], [[0.3, 1.0]]]), labels, np.array([4, 8]))
        self.assertLess(z["maximum"], 0)

    def test_zero_allowed_in_each_family(self):
        for kind in (0, 2, 6):
            use = km.family(np.array([6, 36, 72, 216, 252]), kind, 6)
            self.assertTrue(use[0])
            self.assertTrue(use[-1])
            self.assertEqual(use[1], kind == 0)
            self.assertEqual(use[2], kind <= 2)
