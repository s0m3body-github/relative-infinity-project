"""Common boosts, two stationary variations and a radius-resolved light return."""

import unittest
from fractions import Fraction as F

from foundations.local_dynamics.contact_clock.law import combine, rate
from gravity.compact_binary.strong_fall.moving_shell import shell
from gravity.spherical_collapse.exterior.interval import I
from simulator import evidence


class MovingShellTest(unittest.TestCase):
    def test_exact_series_reduction_predicts_the_same_clock_with_one_contact(self):
        middle, inner = F(4, 5) ** 4, F(4, 5) ** 6
        inside = shell.series_contact(15, inner, middle)
        outside = shell.series_contact(F(15, 2), middle, 1)
        whole = shell.series_contact(5, inner, 1)
        for link in (inside, outside):
            self.assertTrue(link["flux"].overlaps(whole["flux"]))
        self.assertTrue((inside["work"] + outside["work"]).overlaps(whole["work"]))
        for t in (F(1, 64), shell.TENSION, F(124999, 1000000)):
            eps = F(1, 10**80)
            a, b = shell.series_echo(t, eps)
            self.assertLessEqual(b - a, eps)
            self.assertTrue(a**4 - a * a + 2 * t <= 0 <= b**4 - b * b + 2 * t)
        a, b = shell.series_echo(shell.TENSION, F(1, 10**36))
        refined = shell.equal_echo(None)
        self.assertTrue(refined.low <= a <= b <= refined.high)

    def test_two_retarded_contacts_share_one_clock(self):
        for v in [(0, 0, 0), (F(3, 5), 0, 0), (F(3, 13), F(4, 13), 0)]:
            links = [(3, 4, 0), (-2, 0, 0)]
            legs = [shell.lab_separation(r, v) for r in links]
            action, delays = shell.retarded_tree(legs, v)
            self.assertTrue(action.overlaps((1 - sum(I(t) * t for t in v)).sqrt() / 10))
            for d, tau in zip(legs, delays, strict=True):
                distance = sum(
                    (x - tau * t) * (x - tau * t) for x, t in zip(d, v, strict=True)
                )
                self.assertTrue((tau * tau - distance).contains(0))
            self.assertTrue(all(t.low > 0 for t in delays))

    def test_absolute_shell_is_stable_and_the_kinetic_correction_vanishes(self):
        s = shell.absolute_shell()
        self.assertEqual((s["work"], s["charge"]), (F(99, 100), 1))
        self.assertEqual(s["forces"], (0, 0))
        self.assertGreater(s["hessian_determinant"], 0)
        self.assertTrue(s["echo"].overlaps(I(F(79, 99)).sqrt()))
        self.assertEqual(
            s["charge"] - s["work"], s["charge"] ** 3 / (4 * s["radius"] ** 2)
        )
        result = shell.coasting_reading(s["work"], F(3, 5))
        self.assertTrue(result["mass_from_action"].contains(F(99, 100)))
        self.assertTrue(result["momentum"].contains(F(297, 400)))

    def test_measured_clock_ratios_compose_at_both_ends(self):
        a, b, w = F(1, 5), F(1, 8), F(1, 3)
        f, g = rate(a), rate(b)
        for t in (a, b):
            self.assertEqual(rate(combine(t, w)), rate(w) * rate(t))
        self.assertEqual(
            shell.link_work(f, g),
            shell.link_work(rate(combine(a, w)), rate(combine(b, w))),
        )
        self.assertNotEqual((a - b) ** 2, (combine(a, w) - combine(b, w)) ** 2)
        self.assertEqual(shell.link_work(f, g), shell.link_work(g, f))

    def test_loaded_ratio_shell_balances_field_material_and_momentum(self):
        for parts in ((F(1),), (F(1, 4), F(1, 4), F(1, 2)), (F(1, 8),) * 8):
            s = shell.partition_shell(parts)
            self.assertTrue(s["radial_residual"].contains(0))
            self.assertTrue(s["source_residual"].contains(0))
            self.assertTrue(s["work"].overlaps(s["charge"]))
            self.assertTrue(
                s["echo"].overlaps(
                    s["radius"] / s["rate"] / (I(shell.WAVE / shell.TENSION)).sqrt()
                )
            )
            self.assertTrue(s["stable_slope"].low > 0)
        s = shell.partition_shell((F(1),))
        self.assertTrue(F(".89764") < s["echo"].low < s["echo"].high < F(".89765"))
        self.assertTrue(
            shell.coasting_reading(s["work"], F(3, 5))["mass_from_action"].overlaps(
                s["charge"]
            )
        )

    def test_all_subdivisions_have_a_sharp_accuracy_threshold(self):
        for n in (1, 2, 7, 38):
            e, lo = shell.equal_echo(n), shell.equal_echo(None)
            explicit = shell.partition_shell((F(1, n),) * n)["echo"]
            self.assertTrue(e.overlaps(explicit))
            refined = shell.partition_shell(
                (F(1, n),) * (n - 1) + (F(1, 3 * n), F(2, 3 * n))
            )["echo"]
            self.assertLess(refined.high, e.low)
            self.assertGreater(refined.low, lo.high)
        self.assertEqual(shell.required_parts(F(1, 10**6)), 38)
        self.assertGreater(
            (shell.equal_echo(37) - shell.equal_echo(None)).low, F(1, 10**6)
        )
        self.assertLess(
            (shell.equal_echo(38) - shell.equal_echo(None)).high, F(1, 10**6)
        )
        with self.assertRaises(ValueError):
            shell.partition_shell((F(1, 4), F(1, 2)))

    def test_closed_and_clamped_boundaries_are_distinguishable(self):
        q, b = F(1), F(20)
        energy, stress = shell.tail_terms(q, b)
        self.assertEqual(energy, 3 * stress)
        self.assertEqual(energy, F(1, 40))
        outer = shell.link_work(F(3, 4), F(1))
        self.assertNotEqual(5 * outer, 5 * shell.link_work(F(3, 4) * F(4, 5), F(1)))

    def test_same_bare_body_has_different_second_order_gravitational_charge(self):
        for u in (F(1, 1000), F(1, 2000), F(1, 10000)):
            for n in (1, 4, 8):
                result = shell.weak_mass_ratios(u, n)
                s = result["bare_compactness"]
                for key, coefficient in (
                    ("absolute_charge", F(1, 8)),
                    ("absolute_inertia", F(-1, 8)),
                    ("ratio_charge_and_inertia", F(-1, 8)),
                ):
                    observed = (result[key] - 1 + s / 2) / (s * s)
                    self.assertLess(
                        max(
                            abs(observed.low - coefficient),
                            abs(observed.high - coefficient),
                        ),
                        2 * s,
                    )

    def test_archived_observations_keep_the_old_counterexample(self):
        (old,) = evidence.evaluate(case="j0337-reciprocal-fall")
        (new,) = evidence.evaluate(case="j0337-ratio-exchange")
        for w in new["exact_stationary_witnesses"]:
            self.assertEqual(w["charge_from_boundary"], w["charge_from_scale"])
            self.assertEqual(w["charge_from_boundary"], w["inertia"])
        self.assertEqual(
            (old["status"], new["status"], new["standard"]["status"]),
            ("GAP", "PASS", "PASS"),
        )
        for a, b in zip(
            old["comparison"]["points"], new["comparison"]["points"], strict=True
        ):
            self.assertEqual(a["signed_measurement_ppm"], b["signed_measurement_ppm"])
            self.assertEqual(b["hajduch"], 0)

    def test_extremal_shadow_bound_includes_an_explicit_mesh(self):
        bounded = shell.shadow_band(F(1, 8), F(1, 1000))
        self.assertGreater(bounded.low, F(".043"))
        self.assertLess(bounded.high, F(".047"))
        self.assertGreater(bounded.high, bounded.low)

    def test_scale_response_uses_the_same_material_at_three_radii(self):
        rr = (2, 5, 11)
        ff = (F(4, 5), F(9, 10), F(19, 20))
        bare, stiff = shell.layer_material(rr, ff)
        for b in (F(1), F(9, 11), F(7, 8)):
            cfg = shell.layer_variations(
                tuple(b * r for r in rr), tuple(b * f for f in ff), b, bare, stiff
            )
            self.assertEqual(cfg["load_variations"], [0, 0, 0])
            self.assertEqual(cfg["radius_variations"], [0, 0, 0])
            self.assertEqual(cfg["work"], cfg["outer_charge"])
            self.assertTrue(all(x > 0 for x in cfg["source"]))
            self.assertTrue(all(x > 0 for x in bare + stiff))

    def test_ratio_pdf_and_separate_angular_observation(self):
        from gravity.compact_binary.strong_fall.moving_shell import m87

        flat = m87.Density([(1.0, 1.0), (2.0, 1.0)])
        self.assertAlmostEqual(m87.ratio_cdf(flat, flat, 0.0), 0.5)
        self.assertAlmostEqual(m87.ratio_cdf(flat, flat, -0.5), 0.0)
        (case,) = evidence.evaluate(case="m87-ratio-exchange-shadow")
        self.assertEqual((case["status"], case["standard"]["status"]), ("PASS", "PASS"))
        data = case["published_angular_curves"]
        self.assertAlmostEqual(
            data["stellar"]["angular_quantiles_16_50_84_uas"][1], 3.16, places=2
        )
        self.assertAlmostEqual(data["combined"]["angular_mode_uas"], 3.62, places=2)
        self.assertEqual(len(case["late_ring_check"]["dates"]), 4)

    def test_single_mesh_shadow_includes_the_weak_mass_calibration(self):
        # Equal resistance steps give one constant optical slope, also felt by the orbit.
        from gravity.compact_binary.strong_fall.records import shadow_excess

        equal = shell.mesh_shadow((F(1, 8),) * 8)
        self.assertTrue(equal.overlaps(shadow_excess(None)))
        graded = shell.mesh_shadow((F(1, 1000), F(124, 1000), *(F(1, 8),) * 7))
        bound = shell.shadow_band(F(1, 8), F(1, 1000))
        self.assertTrue(bound.low <= graded.low < graded.high <= bound.high)
        self.assertLess(graded.high, shadow_excess(None).low)

    def test_identical_bright_diameter_within_the_published_emission_range(self):
        from gravity.compact_binary.strong_fall.moving_shell import m87

        witness = m87.late_rings()["calibration_witness"]
        pred = shell.shadow_band(F(1, 8), F(1, 1000))
        for delta, alpha in zip(
            (pred.high, pred.low), witness["trial_alpha"], strict=True
        ):
            self.assertTrue(10.67 < alpha < 12.06)
            self.assertAlmostEqual(
                alpha * (1 + float(delta)), witness["reference_alpha"]
            )
        self.assertAlmostEqual(
            witness["maximum_fractional_half_width_for_disjoint_diameters"],
            float(pred.low / (2 + pred.low)),
        )
