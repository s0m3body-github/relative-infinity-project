"""Independent checks for units, heat accounting and the amplitude convention."""

from math import pi
import unittest
from . import energy as e
from .. import profile as p


class Energy(unittest.TestCase):
    def test_radius_cancellation_and_balance(self):
        for mass, temp, radius in (
            (0.5, 8700, 0.0142),
            (0.26, 16530, 0.0371),
            (0.26, 16530, 0.038),
        ):
            omega = 2 * pi / e.r.P
            acceleration = omega * p.C * 1.0e-12 / e.r.P
            R = radius * 695700000
            torque = 0.2 * (mass * 1.9885e30) * R**2 * acceleration
            work = omega * torque
            self.assertAlmostEqual(
                (0.8 * omega * torque + 0.2 * omega * torque) / work, 1.0
            )
            limit = 4 * pi * R**2 * 5.670374419e-8 * temp**4 / work
            cap = e.cap(e.I(e.F(mass)), temp, e.I(e.F(p.C)))
            self.assertTrue(cap.contains(e.F(limit)))
            self.assertGreater(cap.low, 0)
            self.assertLess(float(cap.high - cap.low), 0.00051 * limit)
            # An interval can contain the independent answer but be useless
            # when the reciprocal of a large SI mass rounds down to zero.
            raw = (5 * e.SIGMA * temp**4 * e.F(e.r.P) ** 3 * 10**12) / (
                e.r.PI * e.I(e.F(mass)) * e.SUN * e.I(e.F(p.C))
            )
            self.assertEqual(raw.low, 0)
            self.assertGreater(raw.high, cap.high)

    def test_lag_and_spin_are_different(self):
        # The same torque with half the lag produces half the heat.
        self.assertAlmostEqual(e.heat(0.8, 0.5, 1.0), 2 * e.heat(0.8, 0.25, 1.0))
        self.assertEqual(e.heat(1.0, 0.0, 1.0), 0.0)
        self.assertEqual(e.heat(0.0, 1.0, 1.0), 0.0)
        self.assertEqual(e.heat(1.0, 1.0, 0.0), 0.0)

    def test_modes_and_single_time_use_the_same_geometry(self):
        for state in p.BOUND["winner"]["states"]:
            test = e.evaluate(state)
            self.assertTrue(test["single"]["passes"]["shared"])
            self.assertTrue(test["modes"]["passes"]["shared"])
            self.assertEqual(test["single"]["G"], test["modes"]["G"])
            self.assertNotEqual(test["single"]["power"], test["modes"]["power"])

    def test_origin_and_touch(self):
        with self.assertRaises(ValueError):
            e.cap(e.I(1), 8700, e.I(0))
        self.assertIsNone(e.sign([e.I(-1, 1)]))
        self.assertFalse(e.sign([e.I(-2, -1)]))
        self.assertTrue(e.sign([e.I(1, 2)]))
