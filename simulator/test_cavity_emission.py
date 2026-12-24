"""Algebra and calibration checks for the three-cavity emission measurement."""

from fractions import Fraction as F
from unittest import TestCase
from unittest.mock import patch

from simulator import evidence


class CavityEmissionTests(TestCase):
    def test_finite_mode_and_standard_calculation_at_the_published_settings(self):
        from quantum.energy_exchange.cavity_emission import pellegrino as p

        for detuning in (p.NEAR, p.FAR, -p.NEAR, F(0)):
            lo, hi = p.mode_response(detuning, p.J_LEFT, p.J_RIGHT)
            self.assertLessEqual(lo, hi)
            self.assertLess(hi - lo, F(1, 10**18))
            self.assertAlmostEqual(
                float((lo + hi) / 2),
                p.reference_response(detuning, p.J_LEFT, p.J_RIGHT),
                places=10,
            )
        self.assertEqual(p.mode_response(F(0), p.J_LEFT, p.J_RIGHT), (0, 0))
        self.assertEqual(p.lifetime(1, p.T_FAR, p.T_LEAK), p.T_FAR)
        self.assertEqual(p.lifetime(0, p.T_FAR, p.T_LEAK), p.T_LEAK)

    def test_only_the_near_lifetime_is_scored_and_never_used_for_calibration(self):
        from quantum.energy_exchange.cavity_emission import pellegrino as p

        (report,) = evidence.evaluate(case="pellegrino-cavity-lifetime")
        (point,) = report["comparison"]["points"]
        self.assertEqual((point["observed"], point["observed_se"]), (1.14, 0.03))
        self.assertEqual(report["comparison"]["unit"], "ns")
        self.assertGreater(report["metrics"]["combined_error_ns"], point["observed_se"])
        self.assertEqual(
            point["hajduch_minus_observed"], point["hajduch"] - point["observed"]
        )
        self.assertEqual(
            point["standard_minus_observed"], point["standard"] - point["observed"]
        )
        self.assertEqual(
            point["hajduch_minus_standard"], point["hajduch"] - point["standard"]
        )
        # An observation agreeing with the forecast must close the live criterion.
        with patch.object(p, "T_NEAR", F(str(point["hajduch"]))):
            (matching,) = evidence.evaluate(case="pellegrino-cavity-lifetime")
        (changed,) = matching["comparison"]["points"]
        self.assertEqual(
            (changed["hajduch"], changed["standard"]),
            (point["hajduch"], point["standard"]),
        )
        self.assertEqual(matching["status"], "PASS")
