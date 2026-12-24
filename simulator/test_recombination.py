"""Material scattering, sound and the calibrated polarization forecast."""

from fractions import Fraction as F
from unittest import TestCase

from cosmology.expansion_rate.acoustic.recombination import (
    collision,
    records,
    reservoir,
)


class CollisionTests(TestCase):
    def test_angular_quadrature_stops_before_the_sixth_moment(self):
        self.assertEqual(
            sum(w * (1 - p[2][2]) ** 2 for w, p in collision.directions()), F(1, 5)
        )
        discrete = sum(w * (1 - p[2][2]) ** 3 for w, p in collision.directions())
        self.assertEqual(discrete - F(1, 7), F(4, 315))

    def test_external_calibration_and_conventional_control_share_the_fifty_bands(self):
        from simulator.evidence import evaluate

        (report,) = evaluate(case="spt-electron-scale")
        self.assertEqual(
            (report["status"], report["standard"]["status"]), ("PASS", "GAP")
        )
        alt = report["alternative_forecasts"]
        self.assertEqual(alt["WMAP standard"]["status"], "PASS")
        self.assertEqual(len(alt["alpha rival"]["points"]), 50)
        self.assertAlmostEqual(report["metrics"]["chi_squared"], 47.6815, places=3)

    def test_firas_frequency_covariance_and_transition_branch(self):
        from simulator.evidence import evaluate

        (report,) = evaluate(case="firas-electron-energy")
        self.assertEqual(
            (report["status"], report["standard"]["status"]), ("GAP", "PASS")
        )
        fit = report["same_sky_checks"]["table_4_fit"]
        self.assertEqual(fit["channels"], 43)
        self.assertAlmostEqual(fit["statistical_error_micro"], 3.8958, places=3)
        self.assertGreater(
            report["metrics"]["added_micro_y"]
            - 1.96 * report["metrics"]["external_error_micro_y"],
            15.0,
        )

    def test_energy_per_photon_scales_with_the_transition_and_the_recipient(self):
        inputs = ("1.05", ".02264", ".2453")
        full = reservoir.release(*inputs, redshift=50)
        self.assertEqual(reservoir.release(1, *inputs[1:])["delta_rho_over_photons"], 0)
        self.assertEqual(
            reservoir.release(*inputs, redshift=101)["delta_rho_over_photons"],
            full["delta_rho_over_photons"] / 2,
        )
        self.assertEqual(full["y_if_all"], full["delta_rho_over_photons"] / 4)
        self.assertTrue(0 < full["keV_per_nucleon"] < full["keV_per_electron"])

    def test_gain_transfer_cancels_correlated_noise(self):
        # A common gain fluctuation with shape (1, 1, 2) cancels through the control bins.
        shape = [1.0, 1.0, 2.0]
        obs = [2.0, 2.0, 4.2]
        diag = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
        cross = [
            [c + shape[i] * shape[j] for j, c in enumerate(row)]
            for i, row in enumerate(diag)
        ]
        for cov in (diag, cross):
            gain, predicted, propagated = records.transfer(shape, obs, cov, 2)
            self.assertAlmostEqual(gain, 2.0)
            self.assertAlmostEqual(predicted[0] - obs[2], -0.2)
            self.assertAlmostEqual(propagated[0][0], 3.0)

    def test_one_scale_changes_binding_and_area_in_opposite_directions(self):
        self.assertEqual(collision.material_factors(F(3, 2)), (F(3, 2), F(4, 9)))
        self.assertEqual(collision.material_factors(1, F(3, 2)), (F(9, 4), F(9, 4)))

    def test_each_local_drag_step_conserves_momentum_and_reduces_slip(self):
        v, b, ratio, depth = F(3, 7), F(-1, 5), F(3, 5), F(7, 9)
        p, q = collision.drag(v, b, ratio, depth)
        self.assertEqual(p + ratio * q, v + ratio * b)
        self.assertEqual(p - q, (v - b) / (1 + depth * (1 + 1 / ratio)))
        self.assertLess(p**2 + ratio * q**2, v**2 + ratio * b**2)
        self.assertEqual(collision.drag(v, v, ratio, depth), (v, v))

    def test_right_angle_scattering_and_total_energy(self):
        incoming = ((F(1, 2), 0, 0), (0, F(1, 2), 0), (0, 0, 0))
        outputs = collision.scatter(incoming)
        self.assertEqual(sum(collision.trace(x) for x in outputs), 1)
        # First ray points along x. Its only electric polarization is y.
        self.assertGreater(outputs[0][1][1], 0)
        self.assertEqual(outputs[0][1][1], collision.trace(outputs[0]))
        for i in range(0, 14, 2):
            self.assertEqual(outputs[i], outputs[i + 1])

    def test_finite_angular_relaxation_selects_polarized_diffusion(self):
        moments = collision.shear()
        self.assertEqual(moments["retained_tensor"], F(7, 10))
        self.assertEqual(moments["isotropic_quadrupole"], F(4, 45))
        self.assertEqual(moments["polarized_quadrupole"], F(16, 135))
        self.assertEqual(moments["shear_coefficient"], F(16, 15))

    def test_linear_and_circular_polarization_relax_at_different_rates(self):
        # A coherency matrix is Hermitian. Its imaginary part is antisymmetric.
        # Scattering is real-linear on these two parts, so both tests use exact fractions.
        for transpose_sign, retention in ((1, F(7, 10)), (-1, F(1, 2))):
            part = ((0, 1, 0), (transpose_sign, 0, 0), (0, 0, 0))
            outgoing = collision.scatter(part)
            for i in range(3):
                for j in range(3):
                    self.assertEqual(
                        sum(m[i][j] for m in outgoing), retention * part[i][j]
                    )
