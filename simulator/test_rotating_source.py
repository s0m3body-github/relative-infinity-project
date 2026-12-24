"""Geometry, harmonic selection and the two Hanford mirror calibrations."""

import unittest
from dataclasses import replace
from fractions import Fraction as F
from math import cos, hypot, pi, sin


class RotatingSource(unittest.TestCase):
    def test_a_pair_cannot_replace_the_third_arm(self):
        from gravity.rotating_source.moments import circle_coefficient, ring_factor

        self.assertEqual(ring_factor(2, 3), 0)
        self.assertEqual(ring_factor(3, 2), 0)
        self.assertEqual(ring_factor(4, 2), 0)
        self.assertEqual(ring_factor(6, 3), 0)
        self.assertEqual(ring_factor(3, 3), 3)
        self.assertEqual(circle_coefficient(2, 0, 2), (F(1, 4), 0))
        self.assertEqual(circle_coefficient(0, 3, 3), (0, F(1, 8)))

    def test_flat_cut_mirror_moments_reduce_to_a_full_disk(self):
        from gravity.rotating_source.moments import disk_moment, clipped_disk

        for j, k in ((0, 0), (2, 0), (0, 2), (4, 2), (4, 4)):
            exact = disk_moment(j, k)
            lo, hi = clipped_disk(j, k, F(1))
            self.assertLessEqual(lo, exact)
            self.assertGreaterEqual(hi, exact)
        y2 = clipped_disk(2, 0, F(4, 5))
        z2 = clipped_disk(0, 2, F(4, 5))
        self.assertLess(y2[1], F(1, 4))
        self.assertGreater(z2[0], F(1, 4))

    def test_certified_ring_encloses_a_direct_newton_sum(self):
        from gravity.rotating_source.model import nominal, certify

        survey = replace(
            nominal(),
            mirror_radius=F(0),
            mirror_length=F(0),
            flat_width=F(0),
            slug_radius=F(0),
            slug_length=F(0),
        )
        phi = float(survey.azimuth_deg) * pi / 180
        x, y = [float(survey.rho) * v for v in (cos(phi), sin(phi))]
        for h, radius in ((2, survey.pair_radius), (3, survey.triple_radius)):
            wave = []
            for step in range(256):
                angle = 2 * pi * step / 256
                dx = x + float(radius) * cos(angle)
                dy = y + float(radius) * sin(angle)
                wave.append(dx / (dx * dx + dy * dy + float(survey.z) ** 2) ** 1.5)
            coeff = [
                sum(v * f(2 * pi * h * i / 256) for i, v in enumerate(wave)) / 128
                for f in (cos, sin)
            ]
            reference = (
                h
                * float(survey.G * survey.slug_mass * survey.mirror_mass)
                * 1e12
                * hypot(*coeff)
            )
            result = certify(h, 10, survey)
            lo, hi = map(float, result.full)
            self.assertLess(lo, reference)
            self.assertGreater(hi, reference)
            self.assertLess(hi - lo, 0.001)
            self.assertEqual(result.partial[h - 1], (F(0), F(0)))

    def test_survey_predicts_both_tones_at_a_tighter_precision(self):
        from gravity.rotating_source.model import certify

        for h, reference in ((2, 19.16), (3, 9.06)):
            result = certify(h)
            self.assertLess(float(result.full[1] - result.full[0]), 0.02)
            self.assertAlmostEqual(float(sum(result.full) / 2), reference, delta=0.07)
            self.assertLessEqual(result.error(result.order_for(F("0.02"))), F("0.02"))
            self.assertGreater(result.error(h - 1), F(1))

    def test_published_runs_and_cross_arm_controls(self):
        from gravity.rotating_source import records

        for h, count in ((2, 4), (3, 5)):
            result = records.force_report(h)
            self.assertEqual(len(result["comparison"]["points"]), count)
            self.assertEqual(result["status"], "PASS")
        experiment = records.calibration_rows()
        self.assertEqual(len(experiment), 8)
        for row in experiment:
            self.assertAlmostEqual(
                row["optical"] - row["gravity"], row["observed"], delta=0.00002
            )
            self.assertGreater(row["se"], 0)
        self.assertEqual(len(records.cross_arm_report()["comparison"]["points"]), 8)

    def test_survey_box_encloses_nominal_and_vector_error_differs_from_magnitude(self):
        from gravity.rotating_source.model import certify
        from gravity.rotating_source.survey import (
            box_errors,
            survey_errors,
            survey_limits,
        )

        lo, hi = survey_limits()
        for h in (2, 3):
            cert = certify(h)
            box = box_errors(h, lo, hi)
            for degree in (h, h + 2):
                self.assertGreater(box[degree], cert.error(degree))
            self.assertLess(float(box[h + 2]), 0.20)
            self.assertLess(survey_errors(h)[h], F("0.20"))
            self.assertLess(survey_errors(h)[h + 2], F("0.02"))
            self.assertGreater(float(cert.vector_error(h)[0]), 0.24)

    def test_two_bytes_predict_the_forces_without_receiver_access_to_slug_dimensions(
        self,
    ):
        from gravity.rotating_source.model import certify, nominal
        from gravity.rotating_source.packet import decode, encode, packet_bound

        s = nominal()
        words = encode(s)
        self.assertEqual(len(words), 2)
        other = replace(s, slug_mass=F(1), slug_radius=F(1, 100), pair_radius=F(1, 20))
        for h in (2, 3):
            low, high = decode(words, h, s)
            self.assertEqual((low, high), decode(words, h, other))
            exact = certify(h).full
            bound = packet_bound(h)
            self.assertLessEqual(max(high - exact[0], exact[1] - low), bound)
            self.assertLess(bound, F("0.20"))
        with self.assertRaises(ValueError):
            encode(replace(s, triple_radius=F(1)))

    def test_swapping_the_lines_cancels_an_affine_gain_at_exactly_matched_frequencies(
        self,
    ):
        from gravity.rotating_source.study import frequency_matching

        self.assertEqual(frequency_matching([23, 24], [24, 23]), (0, 0, 1))
        signed, matched, simultaneous = frequency_matching(
            [37.11, 37.26], [37.21, 37.1094]
        )
        self.assertAlmostEqual(signed, -0.0253)
        self.assertAlmostEqual(matched, 0.0253)
        self.assertGreater(simultaneous, matched)

    def test_equal_mass_and_quadrupole_can_hide_the_measured_third_harmonic(self):
        from gravity.rotating_source.moments import circle_coefficient, ring_factor

        # Replace three equal slugs by six of half the mass at the same radius.
        for a, b in ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2)):
            for h in range(a + b + 1):
                re, im = circle_coefficient(a, b, h)
                self.assertEqual(
                    tuple(ring_factor(3, h) * v for v in (re, im)),
                    tuple(F(1, 2) * ring_factor(6, h) * v for v in (re, im)),
                )
        self.assertNotEqual(ring_factor(3, 3), ring_factor(6, 3))

    def test_force_law_transfer_eliminates_the_common_scale(self):
        from gravity.rotating_source.model import nominal
        from gravity.rotating_source.transfer import ratio_bounds, forecasts

        s = nominal()
        for power in (1, 2, 3):
            low, high = ratio_bounds(power, s)
            scaled = ratio_bounds(
                power, replace(s, G=2 * s.G, slug_mass=3 * s.slug_mass)
            )
            self.assertLess(max(low, scaled[0]), min(high, scaled[1]))
        for row in forecasts():
            self.assertIn(row["spin_Hz"], ("4.16", "9.56"))
            self.assertAlmostEqual(
                row["finite_minus_observed_pN"], row["finite_pN"] - row["observed_pN"]
            )

    def test_power_law_comparison_includes_joint_survey_variation(self):
        from gravity.rotating_source.transfer import ratio_bounds, ratio_box

        for power in (1, 2, 3):
            low, high = ratio_box(power)
            a, b = ratio_bounds(power)
            self.assertLess(low, a)
            self.assertGreater(high, b)
        self.assertLess(ratio_box(1)[1], ratio_box(2)[0])
        self.assertLess(ratio_box(2)[1], ratio_box(3)[0])

    def test_surveyed_rotor_stays_in_the_same_two_bins(self):
        from gravity.rotating_source.packet import encode
        from gravity.rotating_source.survey import survey_limits

        lo, hi = survey_limits()
        self.assertEqual(encode(lo), bytes((196, 186)))
        self.assertEqual(encode(hi), encode(lo))

    def test_interchange_of_shell_forces_fixes_the_finite_radial_table(self):
        from foundations.finite_math.two_body_echo.kernel import shell_average
        from gravity.rotating_source.shell import (
            force_equivalent_table,
            release_coefficient,
        )

        h = F(1, 5)
        radii = [F(1) + i * h for i in range(13)]
        a, b, d = F(7, 11), F(-2, 3), F(4, 17)
        values = [a + b / r + d * r * r for r in radii]
        shift = F(3, 2) * d * h * h
        self.assertEqual(
            force_equivalent_table(radii, values[0], values[-1], shift), values
        )
        for width in (1, 2, 3):
            expected = d * h * h * (width * width + F(1, 2))
            for i in range(width, len(radii) - width):
                self.assertEqual(
                    shell_average(radii, values, i, width) - values[i], expected
                )
        mass = F(13, 7)

        def acceleration(r):
            return mass * (F(2, 3) / r**2 + 2 * d * r)

        self.assertEqual(
            release_coefficient(
                mass, radii[1], acceleration(radii[1]), radii[8], acceleration(radii[8])
            ),
            2 * d,
        )

    def test_uniform_linear_pair_force_is_invisible_to_every_balanced_rotor_tone(self):
        from gravity.rotating_source.moments import circle_coefficient, ring_factor

        # A linear force probes only the constant centre displacement and a single
        # power of the circulating position. The centred rings kill the latter.
        for count in (2, 3, 4, 6):
            for h in range(1, 9):
                for i, j in ((0, 0), (0, 1), (1, 0)):
                    self.assertEqual(
                        tuple(
                            ring_factor(count, h) * v
                            for v in circle_coefficient(i, j, h)
                        ),
                        (0, 0),
                    )

    def test_solar_linear_tide_transfers_between_planets_with_the_inward_sign(self):
        from gravity.orbits.linear_tide.precession import rows, projection

        mars, saturn, inpop = rows()
        self.assertEqual(mars["planet"], "Mars")
        for value in (mars, saturn, inpop):
            low, high = projection(value)
            self.assertLess(low, high)
            self.assertGreater(low, 0)
        ratio = projection(mars)[0] / projection(saturn)[1]
        self.assertTrue(15 < ratio < 16)
        from gravity.orbits.linear_tide.precession import report

        comparison = report()
        self.assertEqual(comparison["case"], "saturn-linear-tide")
        a, b = comparison["comparison"]["points"]
        self.assertLess(a["hajduch"], 0)
        self.assertEqual(a["hajduch"], b["hajduch"])
        self.assertIsNone(b["observed_se"])
        self.assertAlmostEqual(a["hajduch"], -0.314, delta=0.002)


if __name__ == "__main__":
    unittest.main()
