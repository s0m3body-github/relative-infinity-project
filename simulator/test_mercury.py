"""Mercury weak-field, published ranging, and causal reachability checks."""

from fractions import Fraction as F
from unittest import TestCase

from gravity.orbits.mercury import orbit
from simulator import evidence


class MercuryTests(TestCase):
    def test_field_result_and_failed_linear_clock(self):
        self.assertEqual(orbit.field_ppn(), (1, 1))
        repaired = orbit.precession(*orbit.field_ppn())
        old = orbit.precession(F(3, 2), 1)
        self.assertEqual(old / repaired, F(5, 6))
        self.assertTrue(F('42.97') < repaired < F('42.99'))

    def test_paired_fitted_parameter(self):
        record, = evidence.evaluate(case="mercury-perihelion")
        point, = record["comparison"]["points"]
        self.assertAlmostEqual(point["hajduch_minus_observed"], 0.000027)
        self.assertEqual(point["hajduch_minus_standard"], 0)

    def test_quadratic_change_in_the_lapse_leaves_a_vacuum_edge_residual(self):
        radius, mass = F(40), F(1)
        self.assertEqual(orbit.radial_vacuum_residual(mass, radius, 0), 0)
        residual = orbit.radial_vacuum_residual(mass, radius, 1)
        lapse_squared = 1-2*mass/radius+(mass/radius)**2
        self.assertEqual(residual, -2*mass**2*(1-mass/radius)/(radius**4*lapse_squared))

    def test_equal_budgets_admit_opposite_escape_records(self):
        from foundations.process_budget.horizon import load_fraction, reachable
        self.assertEqual(reachable(2, 3, 8), {0, 1, 2})
        self.assertIn(9, reachable(2, 3, 10, reopen=3))
        self.assertIn(14, reachable(4, 3, 10))
        self.assertIn(12, reachable(2, 3, 10, saturated=True))
        self.assertEqual(load_fraction(F(1, 3), True), load_fraction(F(1, 3)))
        self.assertLess(load_fraction(F(100), True), 1)
        self.assertEqual(reachable(2, 3, 3), reachable(2, 3, 3, reopen=3))

    def test_forecast_uses_only_late_clocks_and_retains_linear_failure(self):
        repaired = evidence.mercury_ranges()
        linear = evidence.mercury_ranges(beta=F(3, 2))
        self.assertEqual(len(repaired["comparison"]["points"]), 220)
        self.assertTrue(all(p["setting"] >= "2014" for p in repaired["comparison"]["points"]))
        self.assertLess(repaired["comparison"]["hajduch_rmse"], 3)
        self.assertGreater(linear["comparison"]["hajduch_rmse"], 8000)
        self.assertEqual(linear["standard"]["status"], "PASS")
        self.assertEqual(linear["status"], "GAP")
