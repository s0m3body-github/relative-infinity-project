import unittest
import numpy as np
from . import visits as v


class Visits(unittest.TestCase):
    def test_slow(self):
        rng = np.random.default_rng(42)
        times = np.r_[np.linspace(1.0, 1.1, 10), np.linspace(1.5, 1.58, 8)]
        y = rng.normal(size=len(times))
        raw = np.column_stack([y, y + 3 * times + 2 * (times > 1.3), times**2])
        r, n = v.filter_visits(times, raw, 1, 1 + times)
        self.assertEqual(n, 2)
        np.testing.assert_allclose(r[:, 0], r[:, 1], atol=1.0e-12)
        self.assertGreater(np.linalg.norm(r[:, 2]), 1.0e-5)
        z, n = v.filter_visits(times, raw, 2, 1 + times)
        np.testing.assert_allclose(z[:, 2], 0, atol=1.0e-12)
        with self.assertRaises(ValueError):
            v.reduce([])
