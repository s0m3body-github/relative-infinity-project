"""Charge conservation, transverse current profiles and the energy cost of an alternating photon."""

from fractions import Fraction as F
from unittest import TestCase


class ChargeRadiationTests(TestCase):
    def test_free_decay_count_slopes_match_the_independent_source_table(self):
        from quantum.electron_current.radiation.beam import traces

        data = list(traces())
        self.assertEqual(len(data), 23)
        fitted = [r["fit_inverse_cm"] for r in data if r["calibration_point"]]
        for value, quoted in zip(fitted, (1.5079, 1.5138, 1.5120), strict=True):
            self.assertLess(abs(value - quoted), 0.0001)

    def test_equal_mode_density_completion_connects_atomic_size_to_measured_width(self):
        from math import pi

        from quantum.electron_current.radiation import hydrogen, recoil

        for spacing in (".25", "1", "2"):
            self.assertAlmostEqual(hydrogen.sampled_current(spacing, 0), 1)
            box = hydrogen.atomic_staggered(spacing)
            self.assertAlmostEqual(
                hydrogen.sampled_current(spacing, pi), float(box.low)
            )
        limit = float(next(hydrogen.width_records())["upper_two_errors"])
        self.assertLess(recoil.equal_mode_width("1"), limit)
        self.assertGreater(recoil.equal_mode_width("1.2"), limit)

    def test_equal_wavelength_moments_allow_distinct_alternating_currents(self):
        from quantum.electron_current.radiation import current

        for degree in (4, 8, 12):
            smooth = current.orbital(degree, 0)
            modulated = current.orbital(degree, F(4, 5))
            for power in range(degree):
                self.assertEqual(
                    current.moment(smooth, power), current.moment(modulated, power)
                )
            self.assertTrue(all(v > 0 for v in modulated))
            self.assertEqual(current.staggered(smooth), 0)
            self.assertEqual(current.staggered(modulated), F(4, 5))

    def test_kinetic_bound_is_sharp_and_central_differences_have_a_second_rest_state(
        self,
    ):
        from quantum.electron_current.radiation import current

        for high_weight in (F(0), F(1, 10), F(1, 4), F(1, 2), F(3, 4), F(1)):
            self.assertEqual(
                current.parity_rate_bound(4 * high_weight),
                4 * high_weight * (1 - high_weight),
            )
        self.assertEqual(current.recoil_energy(1, -1, "laplacian"), 4)
        self.assertEqual(current.recoil_energy(1, -1, "centred"), 0)
        self.assertEqual(current.half_zone_floor(1, 10, "laplacian"), 4)
        self.assertEqual(current.half_zone_floor(8, 3, "laplacian"), 19)
        self.assertEqual(current.half_zone_floor(1, 10, "centred"), 0)

    def test_hydrogen_current_and_longitudinal_scattering_are_different_matrix_elements(
        self,
    ):
        from quantum.electron_current.radiation import hydrogen

        self.assertEqual(hydrogen.transverse(0), 1)
        self.assertEqual(hydrogen.transverse(F(3, 2)), F(1, 4))
        self.assertEqual(hydrogen.neutral_current(0), 1)
        self.assertEqual(hydrogen.density_squares(0), (0, 0))
        s, p = hydrogen.density_squares(1)
        self.assertEqual(s / p, F(4, 9))
        self.assertLess(hydrogen.neutral_current(100), F(1, 1000))

    def test_both_lifetime_records_constrain_an_extra_full_strength_branch(self):
        from quantum.electron_current.radiation import hydrogen

        foil = list(hydrogen.width_records())[:2]
        for row in foil:
            self.assertGreater(row["upper_two_errors"], 0)
            self.assertLess(row["upper_two_errors"], F(1, 50))
            self.assertLess(row["doubled_ns"], 1)
            self.assertGreater(row["ordinary_ns"], F(159, 100))
        quench = list(hydrogen.width_records())[-1]
        self.assertEqual(quench["observed_ns"], F("1.555"))
        (ion,) = hydrogen.width_records(helium=True)
        self.assertLess(ion["upper_two_errors"], F(1, 500))

    def test_on_shell_recoil_distinguishes_two_laws_below_the_same_threshold(self):
        from quantum.electron_current.radiation.recoil import (
            critical_spacing_squared,
            shell,
        )

        self.assertTrue(
            F("2.851") ** 2 < critical_spacing_squared() * 10**24 < F("2.853") ** 2
        )

        for spacing in ("0.02", "0.1", "1"):
            ordinary, short = shell(spacing, "laplacian")
            self.assertAlmostEqual(
                ordinary["photon_eV"] + ordinary["recoil_eV"], ordinary["gap_eV"]
            )
            self.assertEqual(short is None, spacing == "0.02")
            if short is not None:
                self.assertAlmostEqual(
                    short["photon_eV"] + short["recoil_eV"], ordinary["gap_eV"]
                )
                self.assertLess(short["photon_eV"], ordinary["photon_eV"])
            a, b = shell(spacing, "centred")
            self.assertEqual(a["photon_eV"], b["photon_eV"])

    def test_plaquette_light_has_a_costly_outgoing_root_inside_unit_radius(self):
        from math import acos, sqrt

        from quantum.electron_current.radiation import maxwell

        u = 1.25
        q = 2 * acos(1 / u)
        self.assertAlmostEqual(maxwell.network(q, u), 0)
        self.assertAlmostEqual(maxwell.speed(q, u), u - 1 / u)
        self.assertAlmostEqual(maxwell.photon(q), 2 * sqrt(1 - 1 / u**2))
        for r in (0.64, 0.95, 1, 1.05, 100):
            root = maxwell.outgoing(0.02, 1 / sqrt(r))
            self.assertAlmostEqual(maxwell.network(root, 1 / sqrt(r)), 0.02)
            self.assertGreater(maxwell.speed(root, 1 / sqrt(r)), 0)

    def test_published_angle_and_ratio_records_keep_their_own_units_and_errors(self):
        from simulator.evidence import evaluate

        for case, count in (
            ("hydrogen-extra-width", 3),
            ("helium-ion-extra-width", 1),
            ("hydrogen-impact-angle", 37),
            ("hydrogen-impact-ratio", 6),
        ):
            (report,) = evaluate(case=case)
            points = report["comparison"]["points"]
            self.assertEqual(len(points), count)
            self.assertTrue(all(row["observed_se"] > 0 for row in points))
            for p in points:
                self.assertAlmostEqual(
                    p["hajduch_minus_observed"] - p["standard_minus_observed"],
                    p["hajduch_minus_standard"],
                    places=9,
                )
