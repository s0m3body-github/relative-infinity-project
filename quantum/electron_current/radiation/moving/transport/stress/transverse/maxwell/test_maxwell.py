"""Fixed tests for the photon term and the signed interval."""
import unittest
from math import pi, sqrt
from . import electric, interval


class MaxwellTests(unittest.TestCase):
    def test_components_before_adding_matter(self):
        for m in (.2, .5, .8):
            row = electric.direct(m, .25, 192)
            self.assertLess(row["crossL"], -.3)
            self.assertAlmostEqual(row["selfL"], 0., delta=1e-12)
            self.assertLess(row["selfT"], 0.)
            self.assertAlmostEqual(row["crossL"]+row["matterL"], 0., delta=1e-9)
            ref = electric.reference(m, .25)
            self.assertAlmostEqual(row["photon"], ref["photon"], delta=1e-6)
            self.assertGreater(abs(row["photon"]-ref["printedPhoton"]), 10.)
            if m == .5:
                self.assertAlmostEqual(row["total"], 2.620403, delta=1e-6)
                self.assertAlmostEqual(ref["printed"], -89.36475, delta=1e-5)

    def test_crossing_and_coincidence(self):
        for m in (.1, .5):
            beta = m*(1-m)
            z = 2/sqrt(beta)
            for x in (z-.001, z, z+.001):
                ref = electric.reference(m, x)
                self.assertAlmostEqual(electric.direct(m, x, 192)["photon"],
                                       ref["photon"], delta=1e-7)
            self.assertAlmostEqual(ref["printedPhoton"]-ref["photon"],
                                   4/(3*z**3*beta), delta=.001)
            ref = electric.reference(m, 4/(1+sqrt(1+4*beta)))
            self.assertAlmostEqual(ref["photon"], ref["printedPhoton"], places=10)

    def test_missing_self_and_printed_poles(self):
        for m in (.2, .5):
            row = electric.asymptotics(m)[-1]
            self.assertAlmostEqual(row["noSelf"], -pi/2, delta=1e-5)
            self.assertAlmostEqual(row["printed"], -2., delta=1e-5)
            self.assertAlmostEqual(row["slope"], -pi/8, delta=1e-5)

    def test_invalid_inputs(self):
        for m, z in ((1., 1.), (0., 1.), (.2, 0.), (.5, -1.)):
            self.assertRaises(ValueError, electric.direct, m, z, 32)
            self.assertRaises(ValueError, electric.reference, m, z)

    def test_two_distinct_zeros(self):
        q = interval.Q
        for xi in (0., .5):
            self.assertAlmostEqual(interval.reading(0., xi)["beat"], 1., delta=1e-8)
        self.assertAlmostEqual(interval.reading(q, 0.)["beat"], .173535, delta=1e-5)
        self.assertLess(interval.reading(q, .5)["beat"], -10.)
        bracket = interval.bracket()
        self.assertLess(bracket["width"], 1e-10)
        point = interval.reading(bracket["mid"], .5)
        self.assertGreater(min(point["levels"]), 0.)
        self.assertLess(abs(point["beat"]), 1e-7)
        self.assertGreater(interval.reading(.9*bracket["mid"], .5)["beat"], 0.)
        self.assertLess(interval.reading(1.1*bracket["mid"], .5)["beat"], 0.)
