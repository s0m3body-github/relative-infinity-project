"""Transfer a calibrated mode offset between two source masses."""

from unittest import TestCase

from gravity.torsion_modes import comparison


class TorsionModeTests(TestCase):
    def test_equal_response_and_gain_have_an_exact_null(self):
        fixed = [10.0, 11.0, 20.0, 22.0]
        models = comparison.predictions(fixed, 2.0)
        self.assertAlmostEqual(models["fractional gain"][0], 2.0)
        self.assertAlmostEqual(models["additive torque"][0], 2.0)
        self.assertEqual(
            comparison.predictions([10.0, 10.0, 20.0, 20.0], 2.0)["additive torque"][0],
            0.0,
        )

    def test_signed_contrasts_and_common_covariance(self):
        estimates = comparison.results()
        self.assertAlmostEqual(
            estimates["copper"]["free_minus_servo_ppm"], 56.785, places=2
        )
        self.assertAlmostEqual(
            estimates["sapphire"]["standard_error_ppm"], 91.984, places=2
        )
        for model in estimates["transfers"].values():
            self.assertLess(model["predicted_minus_observed_ppm"], 0)
            self.assertGreater(model["residual_error_ppm"], 0)
