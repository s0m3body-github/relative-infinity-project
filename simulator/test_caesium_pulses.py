"""Calibration direction, field polarization convention, and the measured pulse checks."""

from fractions import Fraction as Q
from unittest import TestCase
from unittest.mock import patch

from foundations.local_dynamics.motion_phase import coupling, fountain
from simulator import evidence


class CaesiumPulseTests(TestCase):
    def test_projected_moment_and_shared_pulse(self):
        # Walk coefficient squared relative to the m=0 longitudinal clock transition.
        clock = coupling.MU_B_OVER_H * (coupling.G_J - coupling.G_I) / 2
        a, b = coupling.hopping_hz(1)
        self.assertLessEqual((2 * a / clock) ** 2, Q(7, 8))
        self.assertGreaterEqual((2 * b / clock) ** 2, Q(7, 8))
        self.assertEqual(coupling.hopping_hz(0), (0, 0))
        self.assertEqual(coupling.correlation_from_field(0, Q(1, 1000)), (1, 0))
        center = (a + b) / 2
        p, d = coupling.correlation_from_field(
            coupling.WALK_HOPPING_HZ / center, coupling.FAIR_SECONDS
        )
        self.assertLessEqual(abs(p - Q(3, 2)), d)
        exact = [1, Q(33, 32), Q(41, 32), Q(3, 2), Q(41, 32), Q(33, 32)]
        for target, (_, t, _) in zip(exact, coupling.read_walk(), strict=True):
            measured, bound = coupling.walk_correlation(coupling.WALK_HOPPING_HZ, t)
            self.assertLessEqual(abs(measured - target), bound)
        with patch.object(coupling, "WALK_HOPPING_HZ", 0):
            self.assertEqual(evidence.caesium_pulse_walk()["status"], "GAP")

    def test_independent_flight_axes(self):
        rows = fountain.readings()
        times = fountain.transit_times(rows)
        self.assertEqual([sum(r.height == h for r in rows) for h in (32, 45)], [44, 22])
        for h, t in times.items():
            lo, hi = fountain.transit_bounds(rows, h)
            self.assertLessEqual(lo, t)
            self.assertLessEqual(t, hi)
        self.assertEqual(
            times, fountain.transit_times([r._replace(fraction=0) for r in rows])
        )

    def test_shared_reversal_gap(self):
        r = evidence.caesium_reversal()
        self.assertEqual(r["status"], "GAP")
        self.assertEqual(r["standard"]["status"], "GAP")
