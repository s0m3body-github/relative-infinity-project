"""The finite shared charge target, omitted-state bounds and conditional photon readout."""

import unittest
from fractions import Fraction as F


class CollisionLight(unittest.TestCase):
    def test_scattering_aperture_integrates_both_count_rates(self):
        from math import cos, radians
        from quantum.electron_current.collision_light.acceptance import cone_ratio

        def cross_sections(angle):
            x = cos(radians(angle))
            return 2+x, 1-x/2

        for half in (0, 2, 5, 15):
            mean_x = cos(radians(60))*(1+cos(radians(half)))/2
            self.assertAlmostEqual(cone_ratio(cross_sections, 60, half, 40),
                                   (2+mean_x)/(1-mean_x/2), places=11)

    def test_angular_multipoles_and_exchange_symmetry(self):
        from quantum.electron_current.collision_light.angular import (
            coulomb,
            cg,
            three_j,
        )
        from math import sqrt

        self.assertAlmostEqual(cg(1, 0, 1, 0, 0), -1 / sqrt(3))
        self.assertAlmostEqual(coulomb(0, 0, 1, 1, 0, 1), -1 / sqrt(3))
        for L in (0, 1, 7, 18):
            self.assertAlmostEqual(coulomb(0, L, 0, L, L, 0), 1)
            for jp in (L - 1, L + 1):
                if jp >= 0:
                    self.assertAlmostEqual(
                        coulomb(1, jp, 0, L, L, 1), coulomb(0, L, 1, jp, L, 1)
                    )
                    self.assertAlmostEqual(
                        coulomb(1, jp, L, 0, L, 1), coulomb(L, 0, 1, jp, L, 1)
                    )

    def test_dipole_analyser_and_charge_closure(self):
        from quantum.electron_current.collision_light.bounds import (
            closure,
            angular_intensity,
            photon_average,
        )

        for q in (F(0), F(1, 2), 1, 3):
            terms = closure(q)
            self.assertEqual(sum(terms), 1)
            self.assertTrue(all(v >= 0 for v in terms))
        self.assertEqual(photon_average(2, 3, F(-1, 2)), F(10, 3))
        self.assertEqual(
            angular_intensity(2, 3, F(-1, 2), F(3, 5), F(4, 5)),
            F(2) + 3 - (F(2) * 9 + F(3) * 16 - 12) / 25,
        )

    def test_common_target_in_the_published_electron_and_photon_records(self):
        from quantum.electron_current.collision_light import records

        ratios = records.collision("ratio")
        lifetime = records.lifetime()
        self.assertEqual(len(ratios["comparison"]["points"]), 6)
        self.assertEqual(len(lifetime["comparison"]["points"]), 3)
        self.assertTrue(
            all(1.59 < p["hajduch"] < 1.61 for p in lifetime["comparison"]["points"])
        )

    def test_two_directions_integrate_any_planar_dipole(self):
        from quantum.electron_current.collision_light.bounds import (
            planar_ray_average,
            photon_average,
        )

        for xx, zz, xz in ((1, 0, 0), (0, 1, 0), (5, 7, F(3, 2)), (1, 1, -1)):
            self.assertEqual(planar_ray_average(xx, zz, xz), photon_average(xx, zz, xz))

    def test_three_bytes_preserve_every_polarization_probability(self):
        from quantum.electron_current.collision_light.bounds import (
            encode_stokes,
            decode_stokes,
            byte_error,
        )

        for state in (
            (0, 0, 0),
            (1, 0, 0),
            (F(3, 5), 0, F(-4, 5)),
            (F(2, 3), F(2, 3), F(-1, 3)),
            (F(31, 101), F(-91, 101), F(17, 101)),
        ):
            encoded = encode_stokes(state)
            self.assertEqual(len(encoded), 3)
            decoded = decode_stokes(encoded)
            self.assertLessEqual(sum(q * q for q in decoded), 1)
            self.assertLessEqual(
                sum((q - p) ** 2 for q, p in zip(state, decoded)), 4 * byte_error() ** 2
            )
        self.assertLess(byte_error(), F(34, 10000))
        with self.assertRaises(ValueError):
            encode_stokes((1, 1, 1))

    def test_photon_window_and_hidden_states(self):
        from quantum.electron_current.collision_light.bounds import (
            photon_window,
            closure,
            omitted_above,
            density_error,
        )
        from quantum.electron_current.radiation.hydrogen import OPTICAL_K

        box = photon_window((2 * OPTICAL_K / 3) ** 2, 40000, 1024)
        self.assertEqual(box["positive_weights"], 1025)
        self.assertLess(box["total_error"], F(1, 1000))
        self.assertLessEqual(box["lower"], box["upper"])
        self.assertLessEqual(
            max(abs(box["lower"] - 1), abs(box["upper"] - 1)), box["mesh_error"]
        )
        for q in (F(1, 8), F(2), F(5)):
            self.assertLessEqual(omitted_above(q, 20), closure(q)[-1])
        self.assertEqual(density_error(F(3, 5)), F(1, 5))

    def test_two_body_current_has_a_finite_photon_certificate(self):
        from quantum.electron_current.collision_light.bounds import photon_window
        from quantum.electron_current.radiation.hydrogen import OPTICAL_K, B

        box = photon_window((2 * OPTICAL_K / 3) ** 2, 40000, 1024, mass_share=B)
        self.assertLess(box["total_error"], F(4, 10000))
        self.assertGreater(box["continuous_error"], 0)

    def test_born_normalization_and_polarization(self):
        from quantum.electron_current.collision_light.readout import (
            intensities,
            archive,
            DATA,
        )
        from quantum.electron_current.radiation import impact

        for energy, angle in ((54.4, 8), (100, 30), (200, 60)):
            model = archive(DATA / "nominal.json")
            out = intensities(model, energy, angle, born_only=True)
            self.assertAlmostEqual(out["degree"], 1)
            self.assertEqual(out["p3"], 0)
            from math import sqrt, sin, radians

            ki = sqrt(2 * energy / impact.HARTREE_EV)
            kf = sqrt(ki * ki - 0.75)
            q = sqrt((ki - kf) ** 2 + 4 * ki * kf * sin(radians(angle) / 2) ** 2)
            from quantum.electron_current.radiation.hydrogen import density_squares

            analytic = 4 * kf / ki * float(sum(density_squares(str(q)))) / q**4
            self.assertLess(abs(out["excitation"] / analytic - 1), 0.0002)
            self.assertLessEqual(intensities(model, energy, angle)["degree"], 1 + 1e-12)

    def test_charge_gauge_and_density_counterexamples(self):
        from quantum.electron_current.collision_light.bounds import (
            max_pair_transfer,
            analyzer_probability,
        )
        from quantum.electron_current.collision_light.records import detector_stokes

        self.assertEqual(max_pair_transfer(1, 0), 1)
        self.assertEqual(max_pair_transfer(1, 4), F(1, 2))
        for helicity in (1, -1):
            self.assertEqual(analyzer_probability((0, 0, helicity), (1, 0, 0)), F(1, 2))
            self.assertEqual(
                analyzer_probability((0, 0, helicity), (0, 0, 1)),
                (1 + helicity) * F(1, 2),
            )
        raw = detector_stokes(-0.16, -0.38, -0.354)
        # The table rounds two reduced components to hundredths and reports Monte Carlo summaries.
        self.assertTrue(
            all(abs(p - v) < 0.003 for p, v in zip(raw, (0.063, -0.128, -0.277)))
        )
        from math import sqrt

        v1, v2, v3 = raw
        den = 3 - 0.936 * v1
        decoded = (
            (25.72 * v1 - 3) / (3 * den),
            6.295 * sqrt(2) * v2 / den,
            18.59 * sqrt(2) * v3 / (7 * den),
        )
        for value, given in zip(decoded, (-0.16, -0.38, -0.354)):
            self.assertAlmostEqual(value, given)
        from quantum.electron_current.collision_light.readout import (
            intensities,
            archive,
            DATA,
        )

        a = archive(DATA / "nominal.json")
        a0 = intensities(a, 100, 0, born_only=True)["elastic"]
        self.assertLess(
            abs(intensities(a, 100, 1e-7, born_only=True)["elastic"] - a0), 1e-10
        )

    def test_two_photon_analyser_campaigns_remain_separate(self):
        from quantum.electron_current.collision_light import records

        for report, n in ((records.stokes(), 27), (records.corrected(), 24)):
            points = report["comparison"]["points"]
            self.assertEqual(len(points), n)
            for p in points:
                self.assertGreater(p["observed_se"], 0)
                self.assertAlmostEqual(
                    p["hajduch_minus_standard"],
                    p["hajduch_minus_observed"] - p["standard_minus_observed"],
                )
