import unittest
import numpy as np
from . import ambiguity as a


class Witness(unittest.TestCase):
    def test_midpoint(self):
        self.assertEqual(a.relation([0, -2.], [1., 0.], 1.), "overlap")
        self.assertEqual(a.relation([-3., 1.], [1., 0.], 1.), "open")
        self.assertEqual(a.relation([-3., 1.], [.5, 0.], 1.), "disjoint")

    def test_distinct_causes(self):
        (p, l), (q, m) = a.PAIRS["joint"]
        self.assertAlmostEqual(l*p**1.5, m*q**1.5)
        self.assertGreater(abs(l-m), .01)
        self.assertGreater(abs(p-q), .006)
        self.assertEqual(a.PAIRS["law"][0][0], a.PAIRS["law"][1][0])
        self.assertEqual(a.PAIRS["state"][0][1], a.PAIRS["state"][1][1])

    def test_null(self):
        for method, n in (("char", 2048), ("fourier", 64)):
            np.testing.assert_allclose(a.probe(0., .3, method, n), 0., atol=1e-14)
            np.testing.assert_allclose(a.probe(.4, 0., method, n), 0., atol=1e-11)
