"""Finite two-body contact, moving work and a single-event bounded readout."""

import unittest
from fractions import Fraction as Q

ROOT = (0, 0, 0)


class ContactRecoil(unittest.TestCase):
    def test_force_transmitted_across_a_finite_internal_sphere_matches_clocked_recoil(
        self,
    ):
        from foundations.local_dynamics.contact_clock.recoil.echo import (
            interface_force,
            experiment,
        )

        speed = (Q(3, 5), 0, 0)
        for rule in ("relative", "external"):
            expected = experiment(speed, rule)["impulses"][0] / 16
            for radius in (Q(5, 4), 2, 3, 5):
                edges = [8 - radius, 8 - Q(1, 3), 8, 8 + Q(1, 9), 8 + radius]
                pieces = interface_force(speed, rule, radius, bands=edges)
                self.assertEqual(sum(pieces), expected)
                self.assertEqual(sum(pieces), sum(interface_force(speed, rule, radius)))
        with self.assertRaises(ValueError):
            interface_force(speed, "relative", 7)

    def test_public_laser_files_are_identifiable_before_orbit_reduction(self):
        from foundations.local_dynamics.contact_clock.recoil.records import ranging_day

        day = ranging_day()
        self.assertEqual(
            [(r["normal_points"], r["sessions"], r["stations"]) for r in day],
            [(116, 15, 10), (145, 24, 12)],
        )
        self.assertTrue(
            all(
                r["flight_seconds"][0] > 0
                and r["flight_seconds"][0] < r["flight_seconds"][1]
                for r in day
            )
        )

    def test_moving_and_static_sources_against_two_independent_path_integrals(self):
        from foundations.local_dynamics.contact_clock.recoil import flight
        from foundations.local_dynamics.contact_clock.recoil.pair import weight
        from foundations.finite_math.relative_infinity_toolkit_v02 import log_interval
        from gravity.static_fields.compare_static_gravity import root_bounds

        moving, probe = (Q(-21, 221), 0, 0), (Q(1, 5), 0, 0)
        sources = [(3, (0, 1, 0), moving), (7, (-1, 0, 0), ROOT)]
        # Proper distance to the passing source is sqrt(1+(q t)^2).
        q = Q(163, 550)
        root = root_bounds(1 + q * q, 10**24)
        a = log_interval(q + root[0], Q(1, 10**18))["low"]
        b = log_interval(q + root[1], Q(1, 10**18))["high"]
        line = log_interval(Q(6, 5), Q(1, 10**18))
        mean = tuple(
            (3 * weight(moving, probe) * v / q + 7 * Q(65, 12) * line[k]) / 10
            for v, k in [(a, "low"), (b, "high")]
        )
        code = flight.final_code(sources, ROOT, probe, 1, 1)
        trace = flight.record(sources, ROOT, probe, 1, 1)
        for value in mean:
            self.assertLessEqual(
                abs(flight.final_read(code) - value), flight.final_error(1, 1)
            )
            self.assertLessEqual(
                abs(flight.average(trace, probe) - value), flight.error_bound(1, 1)
            )

    def test_seven_bits_suffice_for_one_prescribed_flight_reading(self):
        from foundations.local_dynamics.contact_clock.recoil.flight import (
            final_code,
            final_read,
            final_error,
        )
        from foundations.finite_math.relative_infinity_toolkit_v02 import log_interval

        probe = (Q(1, 5), 0, 0)
        code = final_code([(7, (-1, 0, 0), ROOT)], ROOT, probe, 1, 1)
        self.assertIn(code, range(128))
        exact = log_interval(Q(6, 5), Q(1, 10**18))
        self.assertLess(final_error(1, 1), Q(1, 200))
        for side in ("low", "high"):
            self.assertLessEqual(
                abs(final_read(code) - Q(65, 12) * exact[side]), final_error(1, 1)
            )
        with self.assertRaises(ValueError):
            final_read(128)

    def test_six_bits_cannot_distinguish_65_allowed_flights_in_one_finite_region(self):
        from foundations.local_dynamics.contact_clock.recoil.flight import (
            final_code,
            final_read,
        )

        # All preparations share the same moving probe, mass, window and clearance.
        # Co-moving sources at transverse distances give constant exact means j/80.
        p = (Q(1, 20), 0, 0)
        codes = set()
        for j in range(1, 66):
            w = Q(j, 80)
            code = final_code([(7, (0, 1 / w, 0), p)], ROOT, p, 1, 1, samples=1)
            self.assertLessEqual(abs(final_read(code) - w), Q(1, 200))
            codes.add(code)
        self.assertEqual(len(codes), 65)

    def test_stationary_source_does_not_decide_the_moving_pair(self):
        from foundations.local_dynamics.contact_clock.recoil.pair import (
            weight,
            current_strength,
        )

        a = (Q(3, 5), 0, 0)
        for rule in ("relative", "external"):
            self.assertEqual(weight(ROOT, a, rule), Q(17, 8))
            self.assertEqual(weight(a, ROOT, rule), Q(17, 8))
        self.assertEqual(weight(a, a, "relative"), 1)
        self.assertEqual(weight(a, a, "external"), Q(289, 64))
        self.assertEqual(current_strength("relative"), 4)
        self.assertEqual(current_strength("external"), 0)
        with self.assertRaises(ValueError):
            weight((1, 0, 0), ROOT, "relative")

    def test_common_motion_keeps_the_relational_weight_for_noncollinear_streams(self):
        from foundations.local_dynamics.contact_clock.recoil.pair import weight

        def transverse(v):
            # Sources initially move in the xy plane. Apply a common boost along z.
            return (Q(4, 5) * v[0], Q(4, 5) * v[1], Q(3, 5))

        a, b = (Q(1, 5), Q(1, 7), 0), (Q(-2, 9), Q(1, 11), 0)
        self.assertEqual(
            weight(a, b, "relative"), weight(transverse(a), transverse(b), "relative")
        )
        self.assertNotEqual(
            weight(a, b, "external"), weight(transverse(a), transverse(b), "external")
        )

    def test_moving_binding_and_support_give_the_inertial_response(self):
        from foundations.local_dynamics.contact_clock.recoil.pair import inertia

        terms = [(Q(3, 8), (Q(3, 5), Q(4, 5), 0)), (Q(1, 7), (0, 1, 0))]
        for axis in (ROOT[:2] + (1,), (1, 0, 0), (Q(3, 5), Q(4, 5), 0)):
            r = inertia(3, terms, axis, "relative")
            p = inertia(3, terms, axis, "external")
            binding = sum(w for w, n in terms)
            self.assertEqual(r["inertia"], 3 - binding)
            self.assertEqual(p["inertia"] - r["inertia"], 8 * binding)
            self.assertEqual(r["interaction"] + r["support_stress"], -binding)

    def test_recoil_echo_and_absolute_clock_survive_internal_cuts(self):
        from foundations.local_dynamics.contact_clock.recoil.echo import experiment

        v = (Q(3, 5), 0, 0)
        coarse = experiment(v, "relative")
        fine = experiment(
            v, "relative", cuts=[0, Q(1, 3), 1, Q(9, 7), 3, 6, 7, 8], zero=Q(5, 71)
        )
        self.assertEqual(coarse, fine)
        self.assertEqual(coarse["release_minus_held"], -4)
        self.assertEqual(coarse["impulses"], (Q(1, 2), Q(-1, 2)))
        self.assertEqual(coarse["clock"], tuple(x - 4 for x in coarse["held"]))
        pref = experiment(v, "external")
        self.assertEqual(pref["release_minus_held"], Q(-289, 16))
        self.assertEqual(pref["impulses"], (Q(289, 128), Q(-289, 128)))
        self.assertEqual(experiment(ROOT, "external"), experiment(ROOT, "relative"))
        for x, y in zip(pref["clock"], coarse["clock"]):
            self.assertEqual(x, Q(289, 64) * y)
        with self.assertRaises(ValueError):
            experiment(v, "relative", cuts=[0, 5, 4, 8])

    def test_four_bytes_bound_all_allowed_queries_and_keep_the_direction(self):
        from foundations.local_dynamics.contact_clock.recoil.packet import (
            encode,
            read,
            bound,
        )
        from foundations.local_dynamics.contact_clock.recoil.pair import weight

        self.assertEqual(bound(), Q(607, 608256))
        self.assertLess(bound(), Q(1, 1000))
        v = (Q(1, 10), 0, 0)
        cloud = [(2, v), (1, (0, Q(-1, 15), Q(1, 24))), (5, (0, 0, Q(1, 10)))]
        code, total = encode(cloud)
        self.assertEqual((len(code), total), (4, 8))
        self.assertEqual(code, encode([(7 * w, s) for w, s in reversed(cloud)])[0])
        for p in (ROOT, (Q(1, 5), 0, 0), (Q(-2, 15), Q(1, 10), 0), (0, 0, Q(-1, 5))):
            exact = sum(w * weight(s, p, "relative") for w, s in cloud) / total
            self.assertLessEqual(abs(read(code, p) - exact), bound())
        mirror = encode([(1, (-v[0], 0, 0))])[0]
        self.assertNotEqual(encode([(1, v)])[0], mirror)
        with self.assertRaises(ValueError):
            encode([(1, (Q(1, 9), 0, 0))])
        with self.assertRaises(ValueError):
            read(code, (Q(2, 9), 0, 0))
        with self.assertRaises(ValueError):
            encode([(0, v)])
        with self.assertRaises(ValueError):
            read(b"", ROOT)

    def test_exact_angular_information_and_sharp_omission_witness(self):
        from foundations.local_dynamics.contact_clock.recoil.packet import (
            rank_witness,
            encode,
        )
        from foundations.local_dynamics.contact_clock.recoil.pair import weight

        self.assertEqual(rank_witness(), 10)
        x, y = (Q(1, 10), 0, 0), (0, Q(1, 10), 0)

        def pair(v):
            return [(1, v), (1, tuple(-s for s in v))]

        cx, cy = pair(x), pair(y)
        self.assertEqual(encode(cx), encode(cy))
        q = (Q(1, 5), 0, 0)
        diff = (
            sum(weight(v, q, "relative") for _, v in cx)
            - sum(weight(v, q, "relative") for _, v in cy)
        ) / 2
        self.assertEqual(diff, Q(1, 1188))

    def test_lunar_and_gyroscope_are_independent_signed_comparisons(self):
        from foundations.local_dynamics.contact_clock.recoil.records import gyro_report
        from foundations.local_dynamics.contact_clock.shell_body import lunar_fall

        moon = lunar_fall()["moving_contact"]
        self.assertEqual(moon["relative"]["prediction"], 0)
        self.assertEqual(moon["external"]["prediction"], -35600)
        gyro = gyro_report()
        point = gyro["comparison"]["points"][0]
        self.assertAlmostEqual(point["hajduch"], -39.21975, places=4)
        self.assertEqual(
            (point["observed"], point["observed_se"], point["standard"]),
            (-37.2, 7.2, -39.2),
        )
        self.assertEqual(gyro["external_frame"]["residual"], 37.2)
        self.assertLess(abs(point["hajduch_minus_observed"]), point["observed_se"])

    def test_two_identical_positive_scalar_vertices_cannot_mediate_the_pair(self):
        from foundations.local_dynamics.contact_clock.recoil.pair import weight

        a, b = ROOT, (Q(3, 5), 0, 0)

        def determinant(rule):
            return weight(a, a, rule) * weight(b, b, rule) - weight(a, b, rule) ** 2

        self.assertEqual(determinant("relative"), Q(-225, 64))
        self.assertEqual(determinant("external"), 0)

    def test_node_sum_uses_actual_orbits_and_keeps_systematics_separate(self):
        from foundations.local_dynamics.contact_clock.recoil.records import (
            node_report,
            node,
        )

        r = node_report()
        p = r["comparison"]["points"][0]
        self.assertEqual((p["observed"], p["observed_se"]), (2.352, 0.0019))
        self.assertAlmostEqual(p["hajduch"], 2.35271552, places=8)
        self.assertEqual(p["hajduch_minus_standard"], 0)
        self.assertEqual(r["external_frame"]["residual"], -2.352)
        self.assertEqual(r["orbit_fit"]["normalized_statistical_error"], 0.001)
        self.assertEqual(r["orbit_fit"]["normalized_systematic_budget"], 0.002)
        lo, hi = node(12000000, 0, 4)
        self.assertEqual(node(24000000, 0, 4), (lo / 8, hi / 8))
        self.assertEqual(node(12000000, 0, 0), (0, 0))

    def test_prepared_shell_separates_velocity_work_and_stationary_shape(self):
        from foundations.local_dynamics.contact_clock.recoil.pair import guide_motion

        # Rest length 1; elongating it changes the wave and tension oppositely.
        # C is the coefficient of translation in L=-E + C v^2/2 (c=1).
        for parallel in (0, Q(3, 5), 1):
            wave, tension = guide_motion(Q(3, 2), 1, parallel)
            self.assertEqual(wave, Q(3, 2) * (1 + parallel**2))
            self.assertEqual(tension, 1 - parallel**2)
            self.assertEqual(sum(guide_motion(1, 1, parallel)), 2)
            # At unit length, +1/2 binding force balances the guide's -1/2.
            binding_inertia = -Q(1, 2) * (1 + parallel**2)
            self.assertEqual(wave + tension + binding_inertia, 2)

    def test_a_bounded_flight_includes_distance_weights_in_the_record(self):
        from foundations.finite_math.relative_infinity_toolkit_v02 import log_interval
        from foundations.local_dynamics.contact_clock.recoil.flight import (
            record,
            average,
            error_bound,
        )

        p = (Q(1, 5), 0, 0)
        path = record([(7, (-1, 0, 0), ROOT)], ROOT, p, 1, 1, 64)
        self.assertEqual(len(path), 320)
        self.assertEqual(path, record([(3, (-1, 0, 0), ROOT)], ROOT, p, 1, 1, 64))
        value = average(path, p)
        # Integral of F(0,p)/(1+t/5) on [0,1] with d=1.
        exact = log_interval(Q(6, 5), Q(1, 10**18))
        err = error_bound(1, 1, 64)
        self.assertLess(err, Q(1, 200))
        for side in ("low", "high"):
            self.assertLessEqual(abs(value - Q(65, 12) * exact[side]), err)
        with self.assertRaises(ValueError):
            record([(1, (Q(1, 10), Q(1, 50), 0), ROOT)], ROOT, p, 1, Q(1, 25), 6)
        far = record([(1, (2**24, 0, 0), ROOT)], ROOT, ROOT, 1, 1, 2)
        self.assertLessEqual(
            abs(average(far, ROOT) - Q(1, 2**24)), error_bound(1, 1, 2)
        )

    def test_the_same_instantaneous_field_even_with_its_gradient_cannot_advance_itself(
        self,
    ):
        from foundations.local_dynamics.contact_clock.recoil.flight import (
            static_symmetric_pair,
        )

        self.assertEqual(static_symmetric_pair(0), (1, (1, 1)))
        self.assertEqual(static_symmetric_pair(Q(3, 4)), (Q(16, 7), (Q(4, 5), Q(4, 5))))

    def test_retarded_distance_uses_source_proper_time(self):
        from foundations.local_dynamics.contact_clock.recoil.flight import (
            record,
            average,
            error_bound,
        )

        speed = (Q(21, 221), 0, 0)  # gamma=221/220
        for offset, expected, strength_byte in [
            ((1, 0, 0), Q(220, 221), 254),
            ((0, 1, 0), Q(1), 255),
        ]:
            data = record([(7, offset, speed)], ROOT, speed, 1, 1, 64)
            self.assertEqual(set(data[::5]), {strength_byte})
            self.assertEqual(data[:5] * 64, data)
            self.assertLessEqual(
                abs(average(data, speed) - expected), error_bound(1, 1, 64)
            )

    def test_leg_sum_matches_an_independent_weak_spherical_calculation(self):
        from foundations.local_dynamics.contact_clock.recoil.echo import experiment
        from gravity.budget_exchange.records import echo_leg_solution
        from foundations.finite_math.relative_infinity_toolkit_v02 import log_interval

        args = dict(length=12, radii=(1, Q(3, 2)), masses=(2, 1))
        path = experiment(ROOT, "relative", **args)
        a = log_interval(12, Q(1, 10**24))
        b = log_interval(8, Q(1, 10**24))
        for end in ("low", "high"):
            optical = 3 + 2 * a[end] + b[end]
            value = echo_leg_solution(Q(12), Q(2), Q(1), Q(1), optical, Q(25, 12), True)
            self.assertLessEqual(path["clock"][0], value)
            self.assertLessEqual(value, path["clock"][1])
        v = (Q(3, 5), 0, 0)
        self.assertEqual(
            experiment(v, "external", **args),
            experiment(v, "external", axis=(0, 1, 0), **args),
        )
