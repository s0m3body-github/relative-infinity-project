"""Regression tests for metastable one-electron atoms and the detected photon pair."""

from fractions import Fraction as F
from unittest import TestCase
from unittest.mock import patch

from gravity.quantum_exchange.hydrogen_source import atom
from quantum.electromagnetism.two_photon import ions, polarization
from simulator.evidence import evaluate


class MetastableTests(TestCase):
    def test_zero_one_photon_dipole_and_finite_two_photon_rate(self):
        self.assertEqual(atom.decay_coefficient((2, 0), "current"), 0)
        lo, hi = ions.unit_rate_bounds()
        self.assertTrue(F("8.228") < lo <= hi < F("8.231"))
        self.assertLess(hi - lo, F("0.0005"))
        for z in (2, 8, 9, 16, 18):
            self.assertEqual(ions.rate_bounds(z), (lo * z**6, hi * z**6))

    def test_resolved_intermediate_states_and_interchange_of_photons(self):
        for x in (F(0), F(1, 8), F(1, 2), F(7, 8), F(1)):
            lo, hi = ions.spectrum_bounds(x, 20)
            self.assertEqual((lo, hi), ions.spectrum_bounds(1 - x, 20))
            self.assertLessEqual(lo, hi)
            fine_lo, fine_hi = ions.spectrum_bounds(x, 26)
            self.assertLessEqual(max(lo, fine_lo), min(hi, fine_hi))
            if x in (0, 1):
                self.assertEqual((lo, hi), (0, 0))
            else:
                self.assertGreater(lo, 0)
        amplitude, error = ions.weighted_amplitude(0, 20)
        # The isolated 2p pole equals the product of the two radial dipoles.
        norms = atom.radial((1, 0))[1] * atom.radial((2, 0))[1]
        self.assertEqual(error, 0)
        self.assertEqual(
            amplitude**2 * norms,
            atom.radial_square((2, 1), (1, 0), 1)
            * atom.radial_square((2, 0), (2, 1), 1),
        )

    def test_independent_calibration_and_retention_of_signed_runs(self):
        controls, angles = polarization.runs()
        self.assertEqual(len(controls), 8)
        self.assertEqual(
            len({p.run for p in controls + angles}), len(controls + angles)
        )
        self.assertEqual({p.angle for p in angles}, {F(45 * i, 2) for i in range(9)})
        (negative,) = [p for p in angles if p.run == 210]
        self.assertEqual((negative.rate, negative.error), (F("-14.8"), F(18)))
        (result,) = evaluate(case="deuterium-pair-polarization")
        self.assertEqual(len(result["comparison"]["points"]), len(angles))
        self.assertGreater(result["metrics"]["mean_squared_pull_flat"], 2)
        low = result["metrics"]["min_shared_calibration_corner_pull"]
        high = result["metrics"]["max_shared_calibration_corner_pull"]
        self.assertLess(low, result["metrics"]["mean_squared_pull"])
        self.assertGreater(high, 2)
        self.assertGreater(result["metrics"]["half_contrast_mean_squared_pull"], 10)
        self.assertEqual(result["status"], "PASS")

    def test_joint_readout_is_invariant_under_rotation_of_both_axes(self):
        for angle in (0, F(45, 2), 45, 90, 135, 180):
            prob = polarization.transmission(0, angle)
            rotated = polarization.transmission(37, 37 + angle)
            self.assertAlmostEqual(float(prob), float(rotated), places=10)
            self.assertAlmostEqual(
                float(prob), polarization.reference(angle), places=10
            )
        ideal = (F(1), F(0), F(1))
        self.assertEqual(polarization.transmission(0, 0, ideal), F(1, 2))
        self.assertEqual(polarization.transmission(0, 90, ideal), 0)

    def test_loss_of_pair_correlation_and_a_wrong_charge_exponent_are_detected(self):
        with patch.object(polarization, "transmission", return_value=F(1, 4)):
            (broken,) = evaluate(case="deuterium-pair-polarization")
        self.assertEqual(broken["status"], "GAP")
        self.assertEqual(broken["standard"]["status"], "PASS")
        base = ions.unit_rate_bounds()
        with patch.object(
            ions, "rate_bounds", side_effect=lambda z: tuple(v * z**4 for v in base)
        ):
            (broken,) = evaluate(case="hydrogenic-2s-helium-rate")
        self.assertEqual(broken["status"], "GAP")
        self.assertEqual(broken["standard"]["status"], "PASS")

    def test_observation_units_and_high_charge_reference(self):
        (helium,) = evaluate(case="hydrogenic-2s-helium-rate")
        (ions_report,) = evaluate(case="hydrogenic-2s-ion-lifetimes")
        self.assertEqual(helium["comparison"]["unit"], "s⁻¹")
        self.assertEqual(ions_report["comparison"]["unit"], "ns")
        points = ions_report["comparison"]["points"]
        self.assertEqual({p["observed"] for p in points}, {453, 237, 7.3, 3.487})
        (argon,) = [p for p in points if p["observed"] == 3.487]
        self.assertEqual(argon["observed_se"], 0.036)
        self.assertAlmostEqual(argon["standard"], 3.497, places=3)
        for point in points + helium["comparison"]["points"]:
            self.assertEqual(
                point["hajduch_minus_observed"], point["hajduch"] - point["observed"]
            )
            self.assertEqual(
                point["hajduch_minus_standard"], point["hajduch"] - point["standard"]
            )
