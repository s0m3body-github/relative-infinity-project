"""One specified exchange, its two variations and the tungsten phase controls."""

import unittest
from fractions import Fraction


class ClockAction(unittest.TestCase):
    def test_autonomous_boundary_counterexample(self):
        from foundations.local_dynamics.free_clock.action import composition_defect

        self.assertEqual(composition_defect(), (Fraction(6, 25), Fraction(9, 800)))

    def test_both_equations_and_the_matched_clock(self):
        from foundations.local_dynamics.free_clock.action import balance, comparison

        data = comparison()
        self.assertIsNone(data["four"]["loaded"])
        self.assertEqual(data["eight_uncut"]["calibration_roots"], 0)
        self.assertLess(Fraction(data["four"]["mass_upper"]), Fraction(1, 25))
        self.assertAlmostEqual(
            data["cut_positive_volume"]["empty"], data["four"]["empty"], places=12
        )
        self.assertLess(data["cut_positive_volume"]["max_residual"], 1e-10)
        self.assertGreater(
            abs(
                data["cut_positive_volume"]["loaded"]
                - data["cut_negative_volume"]["loaded"]
            ),
            1e-8,
        )
        a, x = -2.08, 3.10
        h = 2e-6
        dx = (balance(a, x + h, 0.3, 0.04)[0] - balance(a, x - h, 0.3, 0.04)[0]) / (
            2 * h
        )
        da = (balance(a + h, x, 0.3, 0.04)[1] - balance(a - h, x, 0.3, 0.04)[1]) / (
            2 * h
        )
        self.assertAlmostEqual(dx, da, places=6)

    def test_lab_width_control(self):
        from gravity.tungsten_phase.cloud_shape import broadening

        # The source-free field is harmonic. An isotropic covariance cancels.
        self.assertEqual(broadening(1.0, 1.0, 0.04), 0.0)
        self.assertAlmostEqual(
            broadening(0.003, 0.004, 0.8), 0.5 * (0.003**2 - 0.004**2) * 0.8
        )

    def test_tungsten_force_and_potential_agree_after_cloud_average(self):
        from gravity.tungsten_phase.cloud_shape import report

        row = report(panels=6)
        self.assertLess(abs(row["cloud_minus_reference"]), 2e-7)
        self.assertTrue(0.00029 < row["quadratic_rad"] < 0.00033)
        self.assertLess(row["cloud_residual"], 0)
        self.assertLess(abs(row["transfer_z"] - 1.58), 0.01)
