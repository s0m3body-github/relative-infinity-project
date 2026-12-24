from fractions import Fraction as F
from math import hypot
from unittest import TestCase

from foundations.five_dimensional_model.clock_and_fall import clocks, shell
from gravity.compact_binary.strong_fall.moving_shell import shell as link
from gravity.spherical_collapse.exterior.interval import I
from simulator import evidence


class ClockAndFallTests(TestCase):
    def test_spherical_pattern_load_at_the_wall_centre_and_outer_station(self):
        from foundations.five_dimensional_model.clock_and_fall.capacity import surface_load

        for r in (0, F(1, 2), F(9, 10), 1):
            self.assertTrue(surface_load(1, r, 1).contains(1))
        self.assertTrue(surface_load(F(1, 2), 0, 1).contains(2))
        self.assertTrue(surface_load(F(1, 2), 0, 2).contains(4))
        self.assertTrue(surface_load(F(1, 2), 2, 1).contains(F(1, 2)))
        self.assertLess(surface_load(F(1, 2), 2, 2).high, surface_load(1, 2, 2).low)
        with self.assertRaises(ValueError):
            surface_load(1, 1, 2)

    def test_pattern_load_against_uniform_area_rings_and_signed_count(self):
        from foundations.five_dimensional_model.clock_and_fall.capacity import experiment, surface_load

        # Equal surface areas correspond to equal steps in the cosine of polar angle.
        n = 4096
        for r in (F(1, 2), 2):
            for power in (1, 2):
                direct = sum((1 + r*r - 2*r*(-1 + (2*i+1)/n))**(-power/2)
                             for i in range(n))/n
                self.assertAlmostEqual(float(surface_load(1, r, power).low), direct, places=6)
        far = surface_load(1, F(9, 10), 2)
        self.assertGreater(far.low, F("1.63579"))
        self.assertLess(far.high, F("1.63581"))
        self.assertLess(far.high - far.low, F(1, 10**18))
        rules = experiment()["rules"]
        self.assertTrue(rules["inverse_distance"]["tight_minus_wide_counts_per_epsilon"].contains(-1))
        shift = rules["inverse_square"]["tight_minus_wide_counts_per_epsilon"]
        self.assertGreater(shift.low, F("-3.020"))
        self.assertLess(shift.high, F("-3.019"))

    def test_same_measured_boundary_pull_and_zero_central_force(self):
        trial = shell.experiment()["matched_outer_pull"]
        for model in ("hajduch", "standard"):
            for size in ("tight", "wide"):
                site = trial[model][size]
                self.assertTrue(site["outer_release"].contains(F(-1, 40)))
                self.assertEqual(site["centre_release"].low, 0)
                self.assertEqual(site["centre_release"].high, 0)
                self.assertTrue(site["centre_normal"].contains(1))
            self.assertEqual(trial[model]["wide"]["probe_release"].high, 0)
            self.assertLess(trial[model]["tight"]["probe_release"].high, 0)
        for model, expected in (("hajduch", .944216536524449),
                                ("standard", .944419608471582)):
            ratio = trial[model]["tight_over_wide"]
            self.assertAlmostEqual(float(ratio.low), expected, places=14)
            self.assertLess(ratio.high - ratio.low, F(1, 10**18))
        difference = trial["hajduch"]["tight_over_wide"] - trial["standard"]["tight_over_wide"]
        self.assertGreater(difference.low * 10**6, -204)
        self.assertLess(difference.high * 10**6, -202)
        fall = trial["hajduch"]["tight"]["probe_release"]
        self.assertAlmostEqual(float(fall.low), -.185907580976318, places=13)

    def test_fixed_material_energy_predicts_the_boundary_pull_too(self):
        trial = shell.experiment()["fixed_proper_mass"]
        for model, rate, acceleration in (
            ("hajduch", .921973331567640, -.0243338286091904),
            ("standard", .922167935241408, -.0243349871799816),
        ):
            tight, wide = trial[model]["tight"], trial[model]["wide"]
            self.assertAlmostEqual(float(tight["centre_per_outer"].low), rate, places=14)
            self.assertAlmostEqual(float(tight["outer_release"].high), acceleration, places=14)
            self.assertLess(wide["outer_release"].high, tight["outer_release"].low)
        for exterior, transfer in ((shell.hajduch_exterior, shell.hajduch_transfer),
                                   (shell.standard_exterior, shell.standard_transfer)):
            empty = shell.readings(exterior, transfer, I(0), F(1, 4), F(3, 8))
            self.assertEqual(empty["centre_per_outer"].low, 1)
            self.assertEqual(empty["centre_per_outer"].high, 1)
            self.assertEqual(empty["probe_release"].low, 0)

    def test_clock_solution_reproduces_the_original_exchange_on_every_link(self):
        charge = F(1, 40)
        stations = []
        for radius in (F(1, 4), F(3, 8), F(5, 8), F(1)):
            p = shell.hajduch_exterior(I(charge), radius)
            rate = (p.rate.low + p.rate.high) / 2
            stations.append((radius * rate, rate))
        for (r, a), (s, b) in zip(stations, stations[1:]):
            flux = link.series_contact(1 / (1/r - 1/s), a, b)["flux"]
            self.assertLess(max(abs(flux.low-charge), abs(flux.high-charge)), F(1, 10**18))
        # At fixed observed areal radius the first lapse difference is -s³/6.
        s = F(1, 1000)
        difference = shell.standard_exterior(I(s), 1).rate - shell.hajduch_exterior(I(s), 1).rate
        self.assertGreater(difference.low / s**3, F(1, 6))
        self.assertLess(difference.high / s**3, F(17, 100))

    def test_only_one_sided_normals_enter_clock_transfer(self):
        inner, split, outer = I(F(7, 8)), I(F(29, 32)), I(F(15, 16))
        cavity = (I(1), I(1))
        for transfer, expected in ((shell.hajduch_transfer, .939413062813476),
                                   (shell.standard_transfer, 14/15)):
            coarse = transfer((cavity, (inner, outer)))
            fine = transfer((cavity, (inner, split), (split, outer)))
            self.assertTrue(fine.overlaps(coarse))
            self.assertAlmostEqual(float(fine.low), expected, places=14)
            self.assertLess(fine.high, 1)
            self.assertGreater(transfer(((I(1), outer),)).low, 1)

    def test_release_agrees_with_independent_clock_gradient_in_proper_distance(self):
        from math import log

        radius, step, mass = F(3, 8), F(1, 100000), I(F(1, 40))
        for exterior in (shell.hajduch_exterior, shell.standard_exterior):
            low, site, high = (exterior(mass, r) for r in (radius-step, radius, radius+step))
            rise = log(float(high.rate.low / low.rate.low))
            proper_gradient = float(site.normal.low) * rise / float(2*step)
            self.assertAlmostEqual(-proper_gradient, float(site.release.low), places=8)

    def test_four_planar_masses_exclude_a_literal_sheet_in_flat_euclidean_4d(self):
        from foundations.five_dimensional_model.clock_and_fall.curvature import centre_curvatures

        m = F(1, 8)
        crossed = centre_curvatures((m, m, 0), 1)
        self.assertEqual(crossed["balanced_charges"], (F(2, 27), F(2, 27), F(-4, 27)))
        for strength in (m, F(1, 1000)):
            test = centre_curvatures((strength, strength, 0), 1)
            a, b, c = test["exponential"]
            self.assertGreater(a.low, 0)
            self.assertGreater(b.low, 0)
            self.assertLess((a*b*c).high, 0)
        axial = centre_curvatures((m, 0, 0), 1)["balanced_charges"]
        self.assertGreater(axial[0]*axial[1]*axial[2], 0)
        self.assertEqual(centre_curvatures((m, m, m), 1)["balanced_charges"], (0, 0, 0))

    def test_zenodo_reduction_and_shared_systematic(self):
        archive = clocks.madison_archive()
        self.assertEqual(archive["runs"], 14)
        self.assertEqual(archive["heights_cm"], [.25, .50, .75, 1.0])
        self.assertAlmostEqual(archive["weighted_gradient"], -12.3624089032)
        self.assertAlmostEqual(archive["reduced_chi_squared"], 1.1615686193)
        self.assertAlmostEqual(archive["scaled_statistical_error"], .7339110537)
        self.assertAlmostEqual(archive["height_fit_through_zero"], -11.9314978121)

    def test_published_gradients_use_independent_local_gravity(self):
        for case, expected, observed, widths in (
            ("boulder-strontium-clock-gradient", -10.8995199491, [-9.8, -12.8], [2.3, 2.7]),
            ("madison-strontium-clock-gradient", -10.9073084995, [-12.4, -11.9], [hypot(.7, 2.5), 2.6]),
        ):
            for prep in ("ideal", "stage-survival"):
                report, = evidence.evaluate(prep, case)
                self.assertEqual((report["status"], report["standard"]["status"]), ("PASS", "PASS"))
                for p, y, error in zip(report["comparison"]["points"], observed, widths, strict=True):
                    self.assertEqual((p["observed"], p["observed_se"]), (y, error))
                    self.assertAlmostEqual(p["hajduch"], expected)
                    self.assertAlmostEqual(p["standard"], expected)
                    self.assertAlmostEqual(p["hajduch_minus_observed"], expected-y)
