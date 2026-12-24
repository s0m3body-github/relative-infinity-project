"""Finite shell work, compact-star differential fall, and the same clock's critical light ray."""

import unittest
from fractions import Fraction as F

from gravity.compact_binary.strong_fall import material, records
from simulator import evidence


class StrongFallTest(unittest.TestCase):
    def test_equilibrium_energy_from_two_independent_variations(self):
        for stages in (1, 3):
            for boundary in (None, 31):
                state = material.equilibrium(
                    [2, 5, 9], [F(1, 10), F(1, 5), F(1, 8)], stages, boundary=boundary
                )
                self.assertEqual(state["field_residual"], [0, 0, 0])
                self.assertEqual(state["radius_residual"], [0, 0, 0])
                self.assertTrue(all(x > 0 for x in state["bare_energies"]))
                stored = state["work"] + (
                    state["charge"] ** 2 / (2 * boundary) if boundary else 0
                )
                self.assertEqual(
                    stored / state["charge"], 1 - state["mean_square"] / (4 * stages**2)
                )

    def test_one_shell_and_universal_limit(self):
        for u in (F(1, 20), F(1, 5), F(1, 3)):
            self.assertEqual(material.rate_and_draw(u, 1)[0], (2 - u) / (2 + u))
            for n in (1, 2, 8):
                f, a = material.rate_and_draw(u, n)
                self.assertEqual(f / a, 1 - u**2 / (4 * n * n))
        self.assertEqual(material.saturation_count(F(1, 4), F(1, 10**6)), 126)
        self.assertEqual(records.fall_floor(None).low, 0)

    def test_white_dwarf_profile_and_separate_limits(self):
        from gravity.spherical_collapse.exterior.interval import I

        self.assertTrue(
            material.white_dwarf_square(I(3), I(10), I(0)).contains(
                F(51, 35) * F(9, 100)
            )
        )
        (paired,) = evidence.evaluate(case="j0337-reciprocal-fall")
        self.assertEqual(
            (paired["status"], paired["standard"]["status"]), ("GAP", "PASS")
        )
        self.assertAlmostEqual(
            paired["minimum_differential_inertia_correction_PL3_ppm"], 22.5668, places=4
        )
        for point in paired["comparison"]["points"]:
            self.assertEqual(point["observed_limit"], "upper")
            self.assertGreater(point["hajduch"], 20)
        self.assertGreater(records.fall_floor(3).low, F("2.6e-6"))

    def test_critical_ray_tracks_matter_clock(self):
        self.assertGreater(records.shadow_excess(1).low, F(".065"))
        self.assertTrue(F(".046") < records.shadow_excess(None).low < F(".048"))
        self.assertEqual(
            records.shadow_report()["table_2_inclusions"],
            {"one_transfer": 5, "exponential": 7, "Schwarzschild": 15},
        )
        self.assertGreater(
            records.shadow_excess(3).low, records.shadow_excess(None).high
        )
        self.assertLess(records.shadow_excess(3).high, records.shadow_excess(1).low)

    def test_inertia_of_a_translating_material_and_its_field(self):
        for size in (1, 100):
            state = material.equilibrium(
                [2, 5, 9], [F(1, 2000 * size), F(1, 1600 * size), F(1, 3200 * size)], 1
            )
            lower, upper = material.translating_inertia(state)
            u_max = max(state["loads"])
            mu = 2 * state["field_energy"] / state["charge"]
            self.assertLessEqual(1 - 4 * mu - 64 * u_max * mu, state["charge"] / upper)
            self.assertLessEqual(state["charge"] / lower, 1 - 4 * mu + 64 * u_max * mu)
            self.assertGreater(lower, state["work"])
        self.assertEqual(material.binding_coefficient(F(1, 2)), 8)
        self.assertEqual(material.binding_coefficient(F(-3, 2)), 0)
        self.assertEqual(material.binding_coefficient(F(1, 2), 0), F(22, 3))

    def test_lunar_coefficient_and_error_budget(self):
        (report,) = evidence.evaluate(case="lunar-scalar-inertia")
        self.assertEqual(
            (report["status"], report["standard"]["status"]), ("GAP", "PASS")
        )
        low, high = report["trial_interval_1e13"]
        self.assertTrue(low < -35600 < high < -31000)

    def test_matching_boundary_and_support_sensitivity(self):
        self.assertTrue(
            F("25.61") < records.fall_floor(1, boundary=10**9).low * 10**6 < F("25.63")
        )
        radius, density = records.escape_requirements("2.29")
        self.assertTrue(204960 < radius.low < radius.high < 204980)
        self.assertTrue(3 * 10**15 < density.low < density.high < 4 * 10**15)
        self.assertLess(records.fall_floor(4).high, F("2.29e-6"))
        self.assertGreater(records.fall_floor(4).low, F("1.46e-6"))

    def test_later_apollo_echo_check(self):
        study = records.lunar_report()["later_synodic_range_check"]
        self.assertEqual(
            (study["normal_points"], study["nights"], study["months"]), (620, 69, 22)
        )
        for key in ("de421_s", "degree4_s"):
            self.assertAlmostEqual(study[key]["unit_injection_recovery_m"], 1)
            self.assertGreater(study[key]["allowed_scalar_min_max_error_m"], 58)
            self.assertLess(abs(study[key]["observed_minus_baseline_amplitude_m"]), 0.1)
