"""Predictions registered before the stationary-reference tests."""
from math import pi
import unittest

from . import isolation_bounds as calc


class Bounds(unittest.TestCase):
    def test_signed_lag(self):
        for n, value in calc.BENCH.items():
            self.assertAlmostEqual(calc.lag(n), value, delta=1.e-7)
        self.assertAlmostEqual(calc.lag(0), calc.lag(18), places=13)
        self.assertGreater(calc.lag(0), 0.)
        self.assertLess(calc.lag(9), 0.)

    def test_continuous_error_boxes(self):
        for milli, prediction in calc.GAPS.items():
            x = calc.gap(milli)
            self.assertEqual(x["pair"], [9, 10])
            self.assertAlmostEqual(x["minimum"][0], prediction, delta=1.e-7)
            self.assertLess(x["minimum"][1]-x["minimum"][0], 1.e-12)
            self.assertEqual(x["separated"], milli <= 25)

    def test_time_order_and_power(self):
        for v in (1., 1./3):
            self.assertEqual(calc.overlap(-.1, v), 0.)
            self.assertEqual(calc.overlap(0., v), 0.)
            d = 2.**-10
            self.assertAlmostEqual(calc.overlap(d, v) / (2*(pi**6/(180*v*v))**2*d**12),
                                   1., delta=1.e-3)

    def test_barrier_is_not_a_sign_meter_at_every_speed(self):
        d = calc.lag(0)
        self.assertLess(calc.overlap(d, 1.)*2/3, .25)
        self.assertGreater(calc.overlap(d, 1./3)*2/3, 1./36)
        self.assertEqual(calc.overlap(calc.lag(9), 1./3), 0.)
