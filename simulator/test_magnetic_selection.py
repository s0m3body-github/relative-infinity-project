"""Angular reduction, covariance checks, and live rubidium predictions."""

from fractions import Fraction as Q
from math import sqrt
from unittest import TestCase

from foundations.local_dynamics.motion_phase.angular import weight
from foundations.local_dynamics.motion_phase.polarization import selection as s


class MagneticSelectionTests(TestCase):
    def test_exact_angular_strength_and_isotropic_average(self):
        self.assertEqual([weight(1, 1, q) for q in (1, 0, -1)], [1, Q(1, 2), Q(1, 6)])
        self.assertEqual(weight(3, 3, 1) / (2 * weight(3, 0, 0)), Q(7, 8))
        for f in range(9):
            for upper_m in range(-f - 1, f + 2):
                self.assertEqual(
                    sum(
                        weight(f, upper_m - q, q)
                        for q in (-1, 0, 1)
                        if abs(upper_m - q) <= f
                    ),
                    1,
                )
            for q in (-1, 0, 1):
                self.assertEqual(
                    sum(weight(f, m, q) for m in range(-f, f + 1)), Q(2 * f + 3, 3)
                )

    def test_spherical_projection_and_helicity(self):
        for direction in [(1, 0, 0), (0, 1, 0), (-2, 3, 4), s.bias("x"), s.bias("z")]:
            for q in (-1, 0, 1):
                self.assertAlmostEqual(
                    s.component(s.FIELD, direction, q),
                    s.spherical_reference(direction, q),
                )
                self.assertAlmostEqual(
                    s.component(s.FIELD, direction, q),
                    s.component([a.conjugate() for a in s.FIELD], direction, -q),
                )
            self.assertAlmostEqual(
                sum(s.component(s.FIELD, direction, q) ** 2 for q in (-1, 0, 1)),
                sum(abs(a) ** 2 for a in s.FIELD),
            )

    def test_spin_reference_and_anchor(self):
        for q in (-1, 0, 1):
            self.assertAlmostEqual(
                s.spin_moment(q, 0) / s.spin_moment(1, 0), sqrt(s.weight(1, 1, q))
            )
        rows = s.readings()
        expectation = s.transfer(rows)
        for i, r in enumerate(rows):
            if (r["axis"], r["q"]) != ("z", "-1"):
                changed = [dict(t) for t in rows]
                changed[i]["effective_khz"] = "9999"
                self.assertEqual(s.transfer(changed), expectation)
