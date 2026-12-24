"""Finite local workload, a material clock and a signal crossing two endpoints."""

from fractions import Fraction as Q
import unittest


class ContactClock(unittest.TestCase):
    def test_equal_transfer_counts_and_reverses(self):
        from foundations.local_dynamics.contact_clock.law import rate, combine, active

        for u, v in [(Q(1, 3), Q(1, 7)), (Q(-1, 4), Q(1, 4))]:
            self.assertEqual(rate(u), (2 - u) / (2 + u))
            self.assertEqual(rate(u) * rate(-u), 1)
            self.assertEqual(rate(combine(u, v)), rate(u) * rate(v))
            self.assertEqual(active(u), 4 / (2 + u) ** 2)
        self.assertNotEqual(
            rate(Q(1, 4), "two checks") * rate(Q(-1, 4), "two checks"), 1
        )

    def test_one_load_varies_the_same_work_that_the_clock_reads(self):
        from foundations.local_dynamics.contact_clock.law import root, rate, active

        for s in (Q(1, 997), Q(3, 10), Q(1)):
            for rule in ("transfer", "two checks"):
                lo, hi = root(s, rule)
                self.assertLessEqual(lo - s * active(lo, rule), 0)
                self.assertGreaterEqual(hi - s * active(hi, rule), 0)
                self.assertLessEqual(hi - lo, Q(1, 10**18))
                eps = Q(1, 10**6)

                def energy(z):
                    a, b = root(z, rule)
                    u = (a + b) / 2
                    return u * u / 2 + z * rate(u, rule)

                derivative = (energy(s + eps) - energy(s - eps)) / (2 * eps)
                self.assertLess(
                    abs(derivative - rate((lo + hi) / 2, rule)), Q(1, 10**11)
                )

    def test_series_parallel_and_radial_splits_preserve_the_clock(self):
        from foundations.local_dynamics.contact_clock.law import (
            resistance,
            shell,
            load_ratio,
            remote,
        )

        base = [("s", "rim", 3), ("s", "rim", 4)]
        split = [("s", "cut", 5), ("cut", "rim", Q(15, 2)), ("s", "rim", 4)]
        self.assertEqual(resistance(base, "s", {"rim"}), Q(1, 7))
        self.assertEqual(resistance(split, "s", {"rim"}), Q(1, 7))
        self.assertEqual(
            load_ratio(Q(1, 25) / 7),
            load_ratio(Q(1, 25) * resistance(split, "s", {"rim"})),
        )
        radii = [Q(2), Q(7, 3), Q(13), Q(19)]
        self.assertEqual(
            sum(1 / shell(a, b) for a, b in zip(radii, radii[1:])), 1 / shell(2, 19)
        )
        for law in ("transfer", "two checks"):
            self.assertEqual(remote(2, 19, 19, Q(1, 25), law), (Q(1), Q(1)))
        with self.assertRaises(ValueError):
            load_ratio(9, "transfer")
        self.assertEqual(load_ratio(9, "two checks"), (Q(4, 121), Q(4, 121)))

    def test_two_boundaries_same_mean_and_a_different_clock(self):
        from foundations.local_dynamics.contact_clock.study import patch

        a, b = patch((8, 8, 8)), patch((6, 8, 10))
        self.assertEqual(a["empty_clock"], b["empty_clock"])
        self.assertLess(Q(a["clocks"]["transfer"][1]), Q(b["clocks"]["transfer"][0]))
        self.assertLess(Q(b["clocks"]["transfer"][1]), Q(b["empty_clock"][0]))

    def test_optical_and_orbital_predictions_follow_from_the_count_rules(self):
        from foundations.local_dynamics.contact_clock.measurements import observables

        report = observables()
        for row in report["eclipses"]:
            self.assertLess(abs(row["signed_error_units"]), 2)
        self.assertGreater(
            max(abs(row["one_end_error_units"]) for row in report["eclipses"]), 10
        )
        m = report["mercury"]
        self.assertEqual(m["transfer"]["beta_minus_one"], 0)
        self.assertEqual(m["two checks"]["beta_minus_one"], -0.25)
        self.assertLess(abs(m["transfer"]["signed_error_units"]), 1)
        self.assertGreater(m["two checks"]["advance_minus_fitted"], 3.5)
        self.assertLess(
            abs(m["transfer"]["advance_minus_fitted"]), m["advance_standard_error"]
        )

    def test_refined_optical_time_has_a_finite_one_sided_error(self):
        from foundations.local_dynamics.contact_clock.law import light_time

        coarse = light_time(0, 1, 1, 1)
        fine = light_time(0, 1, 1, 64)
        self.assertEqual(coarse[0], 3)
        self.assertEqual(light_time(0, 1, 1, 2)[0], Q(10, 3))
        self.assertLess(fine[0], coarse[1])
        self.assertLessEqual(fine[1] - fine[0], Q(1, 3072))
        self.assertLess(fine[0], Q("3.454823"))
        self.assertGreater(fine[1], Q("3.454822"))

    def test_self_gravitating_source_strength_and_total_work_can_differ(self):
        from foundations.local_dynamics.contact_clock.law import rate, active

        u = Q(1, 2)
        for rule, expected in [("transfer", Q(16, 19)), ("two checks", Q(1))]:
            q = active(u, rule)
            total = rate(u, rule) + u * q / 2
            self.assertEqual(q / total, expected)

    def test_finite_circular_orbit_without_an_outer_infinite_radius(self):
        from foundations.local_dynamics.contact_clock.study import circular

        a, b = circular("0.1", "0.01", "transfer")
        self.assertLess(Q(a), Q("0.517180137083"))
        self.assertGreater(Q(b), Q("0.517180137082"))
        c, d = circular("0.1", "0.01", "two checks")
        self.assertGreater(Q(c) - Q(b), Q("0.14"))

    def test_echo_defined_shell_returns_its_support_work_to_the_source(self):
        from foundations.local_dynamics.contact_clock.shell_body import shell_state
        from foundations.local_dynamics.contact_clock.law import rate, shell

        for support in ("fixed rods", "echo rods"):
            s = shell_state(Q(1, 200), 3, 100000, "transfer", support)
            self.assertEqual(s["source_residual"], 0)
            self.assertEqual(s["radius_residual"], 0)
            self.assertEqual(s["echo"] * s["rate"], 2 * s["radius"])
            if support == "echo rods":
                self.assertEqual(s["echo"], 6)
            else:
                self.assertEqual(s["radius"], 3)
            # Vary the exterior and interior together along two trial paths.
            # Stationarity makes both derivatives the negative outgoing flux.
            for slope in (Q(1, 3), Q(3, 2)):

                def energy_at(background):
                    load = Q(1, 200) + slope * background
                    radius = 3 * rate(load) if support == "echo rods" else 3
                    work = shell(radius, 100000) * (load - background) ** 2 / 2
                    return work + s["mass"] * rate(load)

                eps = Q(1, 10**8)
                derivative = (energy_at(eps) - energy_at(-eps)) / (2 * eps)
                self.assertLess(abs(derivative + s["exterior"]), Q(1, 10**13))
            weak = shell_state(Q(1, 10**8), 3, 10**12, "transfer", support)
            coefficient = (weak["exterior"] / weak["work"] - 1) / (-weak["mass"] / 6)
            expected = 0 if support == "echo rods" else 1
            self.assertLess(abs(coefficient - expected), Q(1, 10**6))

    def test_lunar_fall_selects_the_material_length_given_the_mercury_clock(self):
        from foundations.local_dynamics.contact_clock.shell_body import lunar_fall

        c = lunar_fall()
        self.assertEqual(c["status"], "PASS")
        self.assertEqual(c["standard"]["status"], "PASS")
        self.assertEqual(c["comparison"]["points"][0]["observed"], -0.8)
        branches = c["material_alternatives"]
        for rule, support, coefficient in [
            ("transfer", "fixed rods", 1),
            ("transfer", "echo rods", 0),
            ("two checks", "fixed rods", 0),
            ("two checks", "echo rods", -1),
        ]:
            self.assertEqual(
                branches[rule][support]["self_energy_coefficient"], coefficient
            )
        self.assertLess(branches["transfer"]["fixed rods"]["prediction"], -4000)
        self.assertGreater(branches["two checks"]["echo rods"]["prediction"], 4000)

    def test_trapped_signal_and_calibrated_tension_select_the_echo_length(self):
        from foundations.local_dynamics.contact_clock.shell_body import rod_work
        from foundations.local_dynamics.contact_clock.law import rate

        for load in (Q(0), Q(1, 8), Q(1, 2)):
            f = rate(load)
            r0, tension = 3, Q(2, 5)
            minimum = 2 * r0 * tension * f
            for radius in (r0 * f, r0 * f / 2, 2 * r0 * f, Q(11, 6)):
                total = rod_work(load, radius, r0, tension)
                self.assertEqual(
                    total - minimum, tension * (radius - r0 * f) ** 2 / radius
                )
                self.assertEqual(total == minimum, radius == r0 * f)

    def test_self_gravitating_standing_signal_predicts_radius_and_tick_together(self):
        from foundations.local_dynamics.contact_clock.shell_body import relaxed_rod
        from foundations.local_dynamics.contact_clock.law import rate, active, shell

        for rule in ("transfer", "two checks"):
            result = relaxed_rod(Q(1, 25), rule)
            u0, u1 = result["load"]
            y0, y1 = result["radius"]
            self.assertLess(u1 - u0, Q(1, 10**14))
            self.assertLess(y1 - y0, Q(1, 10**13))
            u, y = (u0 + u1) / 2, (y0 + y1) / 2
            f, a = rate(u, rule), active(u, rule)
            c = shell(y, 100)
            self.assertLess(abs(c * u - Q(1, 25) * f * a / y), Q(1, 10**14))
            self.assertLess(
                abs(Q(1, 25) * (1 - f**2 / y**2) + (100 / (100 - y)) ** 2 * u**2),
                Q(1, 10**14),
            )
            work = Q(1, 50) * (y + f**2 / y) + c * u**2 / 2
            exact_ratio = a / (f - a * u * y / (2 * (100 - y)))
            self.assertLess(abs(c * u / work - exact_ratio), Q(1, 10**13))
            self.assertLess(y1, rate(u1, rule))
            self.assertLess(u1, Q(1, 16))
            self.assertEqual(relaxed_rod(0, rule)["radius"], (1, 1))
        with self.assertRaises(ValueError):
            relaxed_rod(1, "transfer")
