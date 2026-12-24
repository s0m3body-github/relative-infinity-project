import unittest
from fractions import Fraction as F


class Gyroscope(unittest.TestCase):
    def test_spin_norm_and_extra_rotation(self):
        from gravity.orbits.geodetic.transport import cayley

        s = (F(3, 5), F(4, 5), F(0))
        rotated = cayley(s, (F(0), F(0), F(1, 20)))
        self.assertEqual(sum(a * a for a in rotated), 1)
        self.assertNotEqual(rotated, s)
        self.assertEqual(cayley(rotated, (0, 0, F(-1, 20))), s)

    def test_geometry_and_axis_sign(self):
        from gravity.orbits.geodetic.transport import circular_rate

        self.assertTrue(-6627 < circular_rate(7018) < -6625)
        self.assertAlmostEqual(
            circular_rate(7018, gamma=0) / circular_rate(7018), 1 / 3
        )
        self.assertEqual(circular_rate(7018, extra=-1.5), 0)

    def test_period_observable_and_independent_orbit_quadrature(self):
        from gravity.orbits.geodetic.records import report
        from gravity.orbits.geodetic.transport import period_bounds, rate

        r = report()
        lower, upper = period_bounds()
        self.assertLess(upper - lower, F(1, 10**12))
        self.assertEqual(period_bounds(extra=F(-3, 2)), (0, 0))
        self.assertAlmostEqual(rate(gamma=0) / rate(), 1 / 3)
        self.assertEqual(len(r["comparison"]["points"]), 1)
        self.assertEqual(len(r["individual_gyros"]), 4)
        quads = r["direct_quadrature"]
        for q in quads:
            self.assertLess(abs(q["numerical_drift_mas_year"] - rate()), 0.003)
            self.assertTrue(7017.9 < q["mean_osculating_semimajor_km"] < 7018.2)
            self.assertGreater(
                q["mean_radius_km"] - q["mean_osculating_semimajor_km"], 4
            )
        self.assertLess(
            abs(
                quads[0]["numerical_drift_mas_year"]
                - quads[1]["numerical_drift_mas_year"]
            ),
            1e-7,
        )
