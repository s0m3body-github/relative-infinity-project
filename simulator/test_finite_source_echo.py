"""Finite radial source information for matter motion, clocks and binding."""

import unittest
from fractions import Fraction as F

A = [(1, F(1, 6)), (4, F(5, 6))]
B = [(2, F(2, 3)), (8, F(1, 3))]
OTHER = [(1, F(2, 5)), (3, F(1, 7))]
TOL = F(1, 10**13)


class FiniteSourceEcho(unittest.TestCase):
    def assert_overlaps(self, x, y):
        self.assertLessEqual(max(x[0], y[0]), min(x[1], y[1]))

    def test_equal_source_moments_hide_different_binding_and_interior_fall(self):
        from foundations.finite_math.two_body_echo.radial import (
            summarize,
            enclosed_mass,
        )

        a, b = [summarize(p, TOL) for p in (A, B)]
        self.assertEqual((a.mass, a.centre), (F(1), F(3, 8)))
        self.assertEqual((b.mass, b.centre), (a.mass, a.centre))
        self.assert_overlaps(a.log_radius, b.log_radius)
        self.assertEqual((a.binding, b.binding), (F(13, 96), F(7, 48)))
        self.assertEqual(enclosed_mass(B, 3), 4 * enclosed_mass(A, 3))

    def test_joining_radially_ordered_blocks_preserves_the_cross_binding_work(self):
        from foundations.finite_math.two_body_echo.radial import summarize, join

        layers = [(1, 2), (2, 3), (3, 5), (4, 7)]
        a, b, c = [summarize(s, TOL) for s in (layers[:1], layers[1:3], layers[3:])]
        self.assertEqual(join(join(a, b), c), join(a, join(b, c)))
        self.assertEqual(join(a, b).binding, a.binding + b.binding + a.mass * b.centre)
        with self.assertRaises(ValueError):
            join(c, a)

    def test_compact_echo_matches_split_ray_with_independently_moving_endpoints(self):
        from foundations.finite_math.two_body_echo.radial import summarize
        from foundations.finite_math.two_body_echo.echo import echo, resolved_echo

        for p, q in ((A, B), (OTHER, A), (A, OTHER)):
            for length in (14, 25):
                result = echo(length, summarize(p, TOL), summarize(q, TOL), TOL)
                for k in (-1, 0, F(1, 3), 1):
                    direct = resolved_echo(
                        length, p, q, k, [0, F(1, 2), 5, length], TOL
                    )
                    self.assert_overlaps(result, direct)
                    self.assertLess(direct[1] - direct[0], 10 * TOL)
        with self.assertRaises(ValueError):
            echo(8, summarize(A, TOL), summarize(B, TOL), TOL)

    def test_three_separations_use_only_the_mass_in_the_relative_acceleration(self):
        from foundations.finite_math.two_body_echo.echo import (
            resolved_echo,
            curvature_echo,
        )

        for p, q in ((A, B), (B, A), (OTHER, A), (A, OTHER)):
            mass = sum(m for _, m in p + q)
            mid, half = F(40), F(20)
            raw = [
                resolved_echo(x, p, q, 1, [0, x], TOL)
                for x in (mid - half, mid, mid + half)
            ]
            diff = (
                raw[0][0] - 2 * raw[1][1] + raw[2][0],
                raw[0][1] - 2 * raw[1][0] + raw[2][1],
            )
            expected = curvature_echo(mid, half, -mass / mid**2, TOL)
            self.assert_overlaps(diff, expected)
            self.assertLess(float(expected[1] / mass), -0.57536)
            self.assertGreater(float(expected[0] / mass), -0.57537)

    def test_three_integer_record_covers_both_ends_and_every_certified_baseline(self):
        from foundations.finite_math.two_body_echo.radial import summarize
        from foundations.finite_math.two_body_echo.echo import pack, packed_echo, echo

        a, b = summarize(OTHER, TOL), summarize(B, TOL)
        epsilon = F(1, 10**6)
        words = pack(a, b, 65, epsilon)
        self.assertEqual(len(words), 3)
        self.assertTrue(all(isinstance(word, int) for word in words))
        for length in (12, F(47, 2), 65):
            for reverse in (False, True):
                truth = echo(length, b if reverse else a, a if reverse else b, TOL)
                interval = packed_echo(
                    words, (a.mass, b.mass), length, 65, epsilon, reverse
                )
                self.assertLessEqual(interval[0], truth[0])
                self.assertGreaterEqual(interval[1], truth[1])
                self.assertLessEqual(interval[1] - interval[0], 2 * epsilon)

    def test_density_cap_allows_a_filled_centre_and_bounds_every_radial_refinement(
        self,
    ):
        from foundations.finite_math.two_body_echo.radial import (
            profile_bounds,
            radial_grid,
        )

        last = None
        for level in range(1, 5):
            grid = radial_grid(1, level)
            bins = [b**3 - a**3 for a, b in zip(grid, grid[1:])]
            ans = profile_bounds(grid, bins, 1, TOL)
            for k, value in (
                ("centre", F(3, 2)),
                ("log_radius", F(-1, 3)),
                ("binding", F(3, 5)),
            ):
                self.assertLessEqual(ans[k][0], value)
                self.assertGreaterEqual(ans[k][1], value)
            width = ans["centre"][1] - ans["centre"][0]
            if last:
                self.assertLess(width, last)
            last = width

    def test_dust_shell_gr_mass_reproduces_weak_binding_and_exact_coincident_join(self):
        from foundations.finite_math.two_body_echo.radial import junction_mass

        eps = F(1, 1000)
        for profile, binding in ((A, F(13, 96)), (B, F(7, 48))):
            lo, hi = junction_mass([(r, eps * m) for r, m in profile], 10**18)
            self.assertLess(hi - lo, F(1, 10**18))
            self.assertLess(abs((eps - lo) / eps**2 - binding), eps)
        split = junction_mass([(5, F(1, 4)), (5, F(1, 3))], 10**18)
        single = junction_mass([(5, F(7, 12))], 10**18)
        self.assert_overlaps(split, single)
        with self.assertRaises(ValueError):
            junction_mass([(1, 2)], 10**12)

    def test_external_shell_interchange_selects_affine_r_times_potential_on_finite_grid(
        self,
    ):
        from foundations.finite_math.two_body_echo.kernel import (
            shell_average,
            linear_extension,
            maximum_error,
        )

        radii = [F(i, 3) for i in range(1, 16)]
        potentials = [F(7, 3) + F(5, 2) / r for r in radii]
        self.assertEqual(
            linear_extension(radii, potentials[0], potentials[-1]), potentials
        )
        for i in range(1, len(radii) - 1):
            for h in range(1, min(i, len(radii) - 1 - i) + 1):
                self.assertEqual(shell_average(radii, potentials, i, h), potentials[i])
        curved = [
            u + i * (14 - i) * F(1, 770) / r
            for i, (r, u) in enumerate(zip(radii, potentials, strict=True))
        ]
        cert = maximum_error(radii, curved)
        for i in range(15):
            self.assertEqual(abs(curved[i] - potentials[i]), cert[i])
        self.assertNotEqual(shell_average(radii, curved, 7, 1), curved[7])

    def test_three_separations_are_needed_to_remove_two_independent_profile_inputs(
        self,
    ):
        from foundations.finite_math.two_body_echo.echo import echo_weights

        for lengths in [(10, 20, 40), (F(15, 2), 14, 33)]:
            weights = echo_weights(lengths)
            self.assertEqual(sum(weights), 0)
            self.assertEqual(
                sum(w * l for w, l in zip(weights, lengths, strict=True)), 0
            )
            self.assertEqual(weights[-1], 1)
        with self.assertRaises(ValueError):
            echo_weights((10, 10, 20))

    def test_two_positive_shells_cover_a_radial_profile_with_a_certified_echo_error(
        self,
    ):
        from foundations.finite_math.two_body_echo.radial import two_shells, summarize

        for profile in (
            A,
            B,
            [(1, F(1, 3)), (3, F(1, 7)), (5, F(2, 9)), (9, F(1, 8))],
            [(2, 1)],
            [(1, 1), (3, 2)],
        ):
            reduced = two_shells(profile, F(1, 10**9))
            self.assertLessEqual(len(reduced), 2)
            self.assertTrue(all(m > 0 for r, m in reduced))
            full, compact = [summarize(p, TOL) for p in (profile, reduced)]
            self.assertEqual((full.mass, full.centre), (compact.mass, compact.centre))
            self.assertLess(
                max(
                    abs(compact.log_radius[1] - full.log_radius[0]),
                    abs(full.log_radius[1] - compact.log_radius[0]),
                ),
                F(1, 10**9),
            )

    def test_exact_finite_harmonic_error_at_the_near_turn_and_other_separations(self):
        from foundations.finite_math.two_body_echo.harmonics import (
            force_sum,
            tail,
            order_for,
        )

        d, a, k = F("4.2"), F("1.6"), F(520)
        for n in (1, 3, 4, 5):
            lo, hi = tail(d, a, k, n)
            near = k / (d - a) ** 2
            y0, y1 = force_sum(d, a, k, d - a, n)
            self.assert_overlaps((near - y1, near - y0), (lo, hi))
            for r in (d - a, F(3), d, F("5.8")):
                low, high = force_sum(d, a, k, r, n)
                self.assertTrue(low - hi <= k / r**2 <= high + hi)
        self.assertEqual(order_for(d, a, k, F("0.27")), 4)

    def test_published_distance_and_time_records_are_separate_reductions(self):
        from foundations.finite_math.two_body_echo.records import experiment
        from simulator.evidence import evaluate

        d = experiment()
        self.assertEqual(d["force_bins"], 64)
        self.assertEqual(d["trace_counts"], [6, 6, 4, 1, 7, 5])
        self.assertAlmostEqual(d["pooled_g"], 6.04, delta=0.01)
        self.assertAlmostEqual(d["pooled_se"], 0.06, delta=0.005)
        self.assertAlmostEqual(d["selected_trace_g"], 5.89, delta=0.01)
        self.assertEqual(d["calibration_traces"], 28)
        self.assertGreater(d["affine_rms_fn"], d["inverse_square_rms_fn"])
        for case in ("gold-sphere-force-shape", "gold-sphere-gravity-transfer"):
            (record,) = evaluate("ideal", case)
            for point in record["comparison"]["points"]:
                self.assertAlmostEqual(
                    point["hajduch_minus_standard"],
                    point["hajduch"] - point["standard"],
                )

    def test_lead_pendulum_resolves_finite_baseline_and_next_multipole(self):
        from foundations.finite_math.two_body_echo.gradiometer import (
            MEASUREMENT,
            prediction,
            spatial_bound,
        )
        from simulator.evidence import evaluate

        result = prediction()
        model_gap = abs(result["full_E"] - MEASUREMENT["authors_baseline_E"])
        self.assertGreater(model_gap, MEASUREMENT["authors_baseline_half_width_E"])
        self.assertLess(model_gap, MEASUREMENT["total_2sigma_E"])
        self.assertLess(
            abs(result["leading_E"] - result["full_E"]), float(spatial_bound())
        )
        self.assertLess(float(spatial_bound()), MEASUREMENT["total_2sigma_E"])
        self.assertLess(abs(result["full_E"] - prediction(512)["full_E"]), 0.000001)
        (record,) = evaluate("ideal", "lead-pendulum-gradient-sum")
        self.assertEqual(record["status"], "PASS")
        self.assertLess(record["comparison"]["points"][0]["observed"], -0.003)

    def test_eclipse_star_light_has_a_sharp_finite_ray_length_at_fixed_accuracy(self):
        from foundations.finite_math.two_body_echo.optics import (
            extent,
            ray_fraction,
            eclipse_records,
        )

        for tolerance in (F(1, 2), F(1, 200), F(1, 10**9)):
            n = extent(tolerance)
            self.assertLessEqual(1 - ray_fraction(n, n)[0], tolerance)
            self.assertGreater(1 - ray_fraction(n - 1, n - 1)[1], tolerance)
        self.assertEqual(extent(F(1, 200)), 10)
        self.assert_overlaps(ray_fraction(F(3, 4), F(4, 3)), (F(7, 10), F(7, 10)))
        d = eclipse_records()
        self.assertEqual(len(d["star_rows"]), 40)
        self.assertLess(d["max_star_change_arcsec"], 0.006)
        self.assertGreater(
            d["rms"]["MaxIm DL"]["half"], 4 * d["rms"]["MaxIm DL"]["window"]
        )

    def test_a_fixed_solar_source_radius_is_detectably_different_from_a_ray_window(
        self,
    ):
        from foundations.finite_math.two_body_echo.optics import (
            cutoff_response,
            eclipse_records,
        )

        self.assertEqual(cutoff_response(5, 5), (F(0), F(0)))
        self.assertEqual(cutoff_response(3, 5), (F(4, 5), F(4, 5)))
        result = eclipse_records()["fixed_radius_control"]
        self.assertGreater(result["max_change_arcsec"], 0.04)
        self.assertLess(result["max_after_linear_scale_arcsec"], 0.003)

    def test_one_clock_reads_only_weighted_tides_on_its_finite_path(self):
        from foundations.finite_math.two_body_echo.tides import (
            tidal_echo,
            resolved_static_echo,
        )

        edges = [0, F(3, 5), F(11, 7), 3]
        tides = [F(1, 9), -2, F(4, 5)]
        kicks = [F(-3, 4), F(5, 6)]
        for origin, accel in [(0, 0), (-2, 4), (F(13, 17), F(-9, 100))]:
            for k in (-1, 0, 1):
                self.assertEqual(
                    tidal_echo(edges, tides, kicks),
                    resolved_static_echo(edges, tides, kicks, origin, accel, k),
                )
                self.assertEqual(
                    resolved_static_echo([0, 5], [0], [], origin, accel, k), 0
                )
        q, L, h = F(-2, 59), F(11), F(3)
        self.assertEqual(tidal_echo([0, L], [q], []), F(4, 3) * q * L**3)
        values = [tidal_echo([0, l], [q], []) for l in (L - h, L, L + h)]
        self.assertEqual(values[0] - 2 * values[1] + values[2], 8 * q * L * h**2)

    def test_tidal_uncertainty_has_a_sharp_resolution_independent_time_bound(self):
        from foundations.finite_math.two_body_echo.tides import (
            tidal_echo,
            tidal_enclosure,
        )

        length, delta = F(5), F(1, 3700)
        for edges in ([0, length], [0, 2, 4, length], [0, F(1, 6), F(5, 3), length]):
            curv = [F(1, 7)] * (len(edges) - 1)
            jumps = [(F(-1, 500), F(1, 500))] * (len(edges) - 2)
            lo, hi = tidal_enclosure(
                edges, [(q - delta, q + delta) for q in curv], jumps
            )
            gain = sum((length - z) ** 2 + length**2 for z in edges[1:-1])
            self.assertEqual(hi - lo, F(8, 3) * length**3 * delta + gain * F(2, 500))
            self.assertTrue(lo <= tidal_echo(edges, curv, [0] * len(jumps)) <= hi)

    def test_constant_tide_matches_independent_nonlinear_de_sitter_clock(self):
        from foundations.finite_math.two_body_echo.tides import de_sitter_echo
        from math import atanh, sqrt, tan

        for length, q in [(F(3), F(1, 270)), (F(2), F(1, 1000))]:
            width = F(1, 10**12)
            lo, hi = de_sitter_echo(length, q, width)
            linear = 2 * length + F(4, 3) * q * length**3
            max_remainder = F(8, 5) * q * q * length**5 / (1 - 2 * q * length**2)
            self.assertGreater(lo, linear)
            self.assertLess(hi, linear + max_remainder)
            direct = 2 * atanh(tan(sqrt(float(q)) * float(length))) / sqrt(float(q))
            self.assertTrue(float(lo) <= direct <= float(hi))
            self.assertLessEqual(hi - lo, width)
        self.assertEqual(de_sitter_echo(2, 0, F(1, 1000)), (4, 4))

    def test_tidal_integral_of_shell_interiors_and_gradient_jumps_matches_both_clocks(
        self,
    ):
        from foundations.finite_math.two_body_echo.tides import shell_tidal_echo
        from foundations.finite_math.two_body_echo.echo import resolved_echo

        for length, left, right in [(19, A, B), (29, B, OTHER), (11, OTHER, A)]:
            tidal = shell_tidal_echo(length, left, right, TOL)
            legs = resolved_echo(length, left, right, 1, [0, 1, 7, length], TOL)
            self.assert_overlaps(tidal, legs)
            self.assertLessEqual(tidal[1] - tidal[0], TOL)
