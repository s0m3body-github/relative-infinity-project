"""Tests registered before implementing the stress and ring calculations."""
from math import sqrt
import unittest

from . import continuum as c, response as r


class StressTest(unittest.TestCase):
    def test_constituents_cannot_supply_the_stress(self):
        for q in (0., .5, 2.59951690178, 3.):
            row = c.reading(q)
            self.assertAlmostEqual(row["free11"], -.07016978997, delta=1e-9)
            self.assertGreater(abs(row["free11"]), .06)
            self.assertLess(row["tensor_error"], 1e-9)
            self.assertGreater(row["positive"], 0.)

    def test_distinct_metric_laws_and_charge(self):
        self.assertAlmostEqual(c.reading(0.)["minimal"], 1., delta=1e-9)
        row = c.reading(2.59951690178)
        self.assertAlmostEqual(row["minimal"], 0., delta=1e-9)
        self.assertAlmostEqual(row["half"], .08653590, delta=1e-7)
        self.assertAlmostEqual(row["electric"], .00697697, delta=1e-7)
        self.assertLess(c.numerator(3., 1/32), 0.)
        self.assertGreater(c.numerator(2.**100, 1/32), 0.)

    def test_two_roots_and_threshold_limit(self):
        a,b = c.crossings(32)
        self.assertTrue(2.599 < a < 3 < b)
        self.assertAlmostEqual(c.zero(1e-9, 32), sqrt(6.5), delta=.002)

    def test_counterterm_and_sign(self):
        for h in (.25, .0625):
            pair = r.Zone(h)
            q = 2.59951690178
            row = pair.probe(q)
            self.assertGreater(row["bare"], 0.)
            self.assertLess(abs(row["matched"]), row["bare"])
            self.assertGreater(row["frozen"], .01)
            self.assertAlmostEqual(pair.pole(0.)**.5, .98, delta=1e-12)

    def test_uniform_source_holds_bare_strength_fixed(self):
        for p in (0., 1.):
            row = r.uniform(.25, p)
            self.assertLess(row["pole_error"], 1e-7)
            self.assertLess(row["clock_error"], 1e-5)
