"""Regressions for the pole missed by a positive-energy search and its replacement."""
import unittest

from . import stability as s


class StabilityTest(unittest.TestCase):
    def test_second_pole(self):
        old = s.negative_pole(16)
        self.assertLess(old["root"], 0)
        self.assertLess(old["slope"], 0)
        self.assertGreater(old["physical_slope"], 0)

    def test_finite_filter(self):
        alpha, hop = s.constants()
        self.assertTrue(0 < alpha < 1)
        self.assertGreater(hop, 0)
        pair = s.FilteredPair(.8, .005, 4)
        self.assertGreater(pair.coupling(4*s.pi), 0)
        self.assertGreater(pair.margin(0.), 0)
        self.assertGreater(pair.margin(4*s.pi), pair.margin(0.))

    def test_strength_is_perturbed_in_both_terms(self):
        pair = s.FilteredPair(.2, .02, 4)
        self.assertLess(pair.state(1.)["probe_error"], 1e-7)
        speed = pair.derivatives(1., pair.energy(1.))[1]
        step = 1e-5
        estimate = (pair.energy(1.+step)-pair.energy(1.-step))/(2*step)
        self.assertAlmostEqual(speed, estimate, delta=1e-8)

    def test_link_current(self):
        pair = s.FilteredPair(.2, .02, 4)
        row = pair.current(1., rest=True)
        self.assertLess(abs(row["ward"]), 1e-9)
        self.assertGreater(abs(row["bare"]), 1e-9)
        self.assertAlmostEqual(pair.current(0.)["form"], 1., delta=1e-10)
