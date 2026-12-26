"""Tests of the independent source perturbations before computing their slopes."""
import unittest
import numpy as np

from .metric import MetricRing
from .spectrum import Ring


class MetricTest(unittest.TestCase):
    def test_existing_conformal_operator_including_both_contacts(self):
        for eps in (0., .001, -.001):
            expected = Ring(2.5, 12, 16).solve(eps, "bare")
            actual = MetricRing(2.5, 12, 16, "both").solve(eps, "bare")
            for key in ("even", "odd", "threshold"):
                self.assertAlmostEqual(expected[key], actual[key], places=11)

    def test_site_time_weight_and_staggered_stiffness(self):
        a = MetricRing(2.5, 12, 16, "lapse")
        b = MetricRing(2.5, 12, 16, "strain")
        source = .001*a.cosine
        self.assertAlmostEqual(np.linalg.norm(a.weight(source) @ b.weight(source)
                                              - np.eye(a.n)), 0., places=11)
        for obj in (a, b):
            plus, minus = [obj.solve(e, "bare") for e in (.001, -.001)]
            self.assertAlmostEqual(plus["even"], minus["odd"], places=10)
            self.assertGreater(plus["threshold"], max(plus["even"], plus["odd"]))
            with self.assertRaises(ArithmeticError):
                obj.solve(4., "bare")
            with self.assertRaises(ValueError):
                obj.solve(.001, "half")

    def test_independent_lapse_and_strain(self):
        def difference(src):
            r = MetricRing(2.5, 12, 16, src).solve(1e-5, "bare")
            return (r["even"]-r["odd"])/1e-5
        a, b = difference("lapse"), difference("strain")
        self.assertGreater(a, .001)
        self.assertLess(abs(a+b-difference("both")), 1e-7)
        with self.assertRaises(ValueError):
            MetricRing(2.5, 12, 16, "unknown")
