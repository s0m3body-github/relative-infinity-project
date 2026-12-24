"""One probability shared by every return, including spin and low-energy controls."""

import unittest
import numpy as np
from . import coherence_fraction as f


class Fraction(unittest.TestCase):
    def test_move(self):
        names = np.array([1, 4])
        x = np.arange(8 * 2 * 3 * 2).reshape(8, 2, 3, 2)
        x[1] = x[0]
        ids, y = f.mix(names, x, [0.2, 0.7])
        self.assertTrue(np.all(np.diff(ids) > 0))
        self.assertEqual(len(y), 14)
        np.testing.assert_array_equal(y[:2], x[0])
        np.testing.assert_allclose(y[2:4], 0.8 * x[2] + 0.2 * x[3])
        np.testing.assert_allclose(y[-2:], 0.3 * x[6] + 0.7 * x[7])
        with self.assertRaises(ValueError):
            f.mix(names, x, [0.2, 1.1])

    def test_unroll(self):
        n = f.cs.STEP
        t = f.unroll([(10, 0.4), (6 * n + 11, 0.6)], 0.75)
        np.testing.assert_allclose(
            t, [(10, 0.4), (6 * n + 11, 0.15), (7 * n + 11, 0.45)]
        )
