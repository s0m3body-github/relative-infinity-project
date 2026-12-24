"""One common encounter distribution across all nominal data."""

import unittest
from . import transit_union as u


class Union(unittest.TestCase):
    def test_combine(self):
        step = 13 * u.tp.STRIDE
        a = u.decode([[23, 0.2], [step + 23, 0.6], [5 * step + 12, 0.2]])
        self.assertEqual(list(a), ["coherent", "free-spread", "cell-time"])
        self.assertAlmostEqual(sum(w for k, t in a.items() for _, w in t), 1.0)
        with self.assertRaises(ValueError):
            u.decode([[step * 6, 1.0]])
        with self.assertRaises(ValueError):
            u.decode([[2, 0.5], [1, -0.5]])
        cols, pick = u.j.selection("nominal", "both")
        self.assertEqual(len(cols), 398)

    def test_pair(self):
        self.assertEqual(
            u.choose({"coherent+cell": {"weights": [(11, 1.0)]}}, True)["weights"],
            [(11, 1.0)],
        )
        with self.assertRaises(ValueError):
            u.choose({"coherent+cell": {"maximum": -0.1}}, True)
