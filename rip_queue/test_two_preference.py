"""A single conditional probability of choosing the longer flight."""

import unittest
import numpy as np
from . import two_preference as pref


class Preference(unittest.TestCase):
    def test_endpoints(self):
        old = [(0, 0), (1, -0.5), (1, 0.5), (2, 1.0), (2, -1.0)]
        g = pref.groups(old, 0.625, 0.75)
        np.testing.assert_array_equal(g.sum(axis=0), 1.0)
        self.assertEqual(g.shape, (5, 5))
        for i in (2, 3):
            self.assertEqual(sorted(g[i]), [0, 0, 0, 0.625, 0.75])
        g = pref.groups(old, 0.625, 0.625)
        self.assertEqual(g.shape, (5, 3))
        with self.assertRaises(ValueError):
            pref.groups(old, 0.7, 0.6)

    def test_variable_scale(self):
        labels = ["upper", "lower"]
        t = pref.optimize(labels, np.array([[1.1], [-1.0]]), np.array([-1.0, 1.0]))
        self.assertTrue(1.0 < t["level"] < 1.1)
        self.assertEqual(t["mix"], [(0, 1.0)])
        r = pref.optimize(["lower"], np.array([[-1.3]]), np.array([1.0]))
        self.assertLess(r["upper"], 0)

    def test_real_measurement_edges(self):
        for name, lo, hi in [
            ("williams", 2.55, 3.03),
            ("james", 1.917, 2.343),
            ("merged", 1.917, 3.03),
        ]:
            a = np.zeros((3, 1))
            y = np.ones((1, 106, 2))
            y[0, 105] = 2.5, 1.0
            pref.replace(
                ["34/105:upper", "34/105:lower", "34/13:lower"],
                a,
                {"34": (y, None)},
                name,
            )
            np.testing.assert_allclose(a[:, 0], [hi - 2.5, 2.5 - lo, 0.0], atol=1e-6)
