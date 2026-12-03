"""Nonlinear signed-angle clock, matching at a cut and its finite description."""

import math
import unittest


class ClockBlocking(unittest.TestCase):
    def test_layer_and_junction_recover_the_original_eight_cell_equations(self):
        from foundations.local_dynamics.free_clock.blocking.layers import balances
        from foundations.local_dynamics.free_clock.refinement import field

        for a, x, lam, mu in ((-2.09, 3.04, 0.2, 0.04), (-2.04, 3.18, 0.15, 0)):
            length = math.sqrt(-a)
            l, r = balances([length, length], [1, x, 1], lam, mu)
            old_a, old_x = field(a, x, lam, mu, "Regge")
            self.assertAlmostEqual(sum(l), -2 * length * old_a, places=11)
            self.assertAlmostEqual(r[0], old_x, places=11)

    def test_a_straight_split_preserves_volume_and_turn_but_frees_a_radial_equation(
        self,
    ):
        from foundations.local_dynamics.free_clock.blocking.layers import (
            layer,
            junction,
        )

        left = layer(1.0, 1.0, math.sqrt(8.25))
        v = left.start + 0.17 * left.length
        x = left.s - v * v
        a = layer(1.0, x, 0.17 * left.length)
        b = layer(x, 1.0, 0.83 * left.length)
        self.assertAlmostEqual(a.volume + b.volume, left.volume, places=12)
        self.assertAlmostEqual(a.s, b.s, places=12)
        self.assertAlmostEqual(
            junction(a, b, x, 0.2), left.length * left.h(0.2), places=11
        )

    def test_boundary_state_predicts_a_loaded_clock(self):
        from foundations.local_dynamics.free_clock.blocking.study import run

        rows = run((1, 2, 4, 8))
        self.assertAlmostEqual(rows[1]["loaded_clock"], 2.89265603354, places=9)
        for row in rows:
            self.assertLess(row["residual"], 1e-8)

    def test_oriented_cut_force_through_each_causal_type(self):
        from foundations.local_dynamics.free_clock.blocking.layers import bend

        for x, v, w in [
            (1.4, -1.43, -1.23),
            (1.99, 1.0, 1.16),
            (2.3, 0.8, 0.93),
            (3.1, -0.28, 0.19),
        ]:
            k = math.sqrt(2 / abs(3 * x - 8))

            def normal(a):
                q = k * a / math.sqrt(x + a * a - 2)
                if x < 2:
                    return math.acos(q)
                if x < 8 / 3:
                    return math.copysign(math.acosh(abs(q)), q)
                return math.asinh(q)

            self.assertAlmostEqual(
                bend(x, v, w),
                12 * (normal(w) - normal(v)) / math.sqrt(2 * abs(x - 2)),
                places=11,
            )
        for x in (2.0, 8 / 3):
            mid = bend(x, 1.1, 1.24)
            for dx in (-1e-8, 1e-8):
                self.assertAlmostEqual(bend(x + dx, 1.1, 1.24), mid, places=7)

    def test_boundary_action_composes_and_its_mass_derivative_reads_the_clock(self):
        from foundations.local_dynamics.free_clock.blocking.boundary import leg, clock

        lam = 0.1286746661163
        mu = 0.02
        a, cut, b = 2.15, 1.80, 1.5
        full = leg(a, b, lam, mu)
        pieces = [leg(x, y, lam, mu) for x, y in ((a, cut), (cut, b))]
        for i in (0, 1):
            self.assertAlmostEqual(full[i], sum(p[i] for p in pieces), places=11)
        eps = 1e-6
        derivative = (leg(a, b, lam, mu + eps)[0] - leg(a, b, lam, mu - eps)[0]) / (
            16 * math.pi * eps
        )
        self.assertAlmostEqual(-derivative, full[1], places=8)
        self.assertAlmostEqual(clock(lam, 0.04), 2.86966894, places=7)

    def test_exact_common_shape_allows_unequal_flat_splits(self):
        from foundations.local_dynamics.free_clock.blocking.boundary import bisect
        from foundations.local_dynamics.free_clock.blocking.layers import (
            balances,
            deficit,
            response,
        )

        lam = 0.1286746661163
        s = bisect(lambda r: response(r, lam), 3.0, 3.1)
        mu = 2 * deficit(s) / (3 * math.pi * math.sqrt(s))
        v = math.sqrt(s - 1)
        self.assertAlmostEqual(mu, 0.02499220, places=7)
        for fraction in (
            [0.0, 0.04, 0.23, 0.49, 0.5, 0.89, 1.0],
            [0.0, 0.19, 0.41, 0.76, 1.0],
        ):
            speeds = [(2 * f - 1) * v for f in fraction]
            xs = [s - u * u for u in speeds]
            hs = [b - a for a, b in zip(speeds, speeds[1:])]
            time, radial = balances(hs, xs, lam, mu)
            self.assertLess(max(map(abs, time + radial)), 2e-12)
            self.assertAlmostEqual(sum(hs), 2.87371968, places=7)

    def test_certified_coarse_sign_change_and_explicit_fine_bounds(self):
        import json
        from decimal import Decimal
        from fractions import Fraction
        from pathlib import Path
        from foundations.local_dynamics.free_clock import blocking
        from foundations.local_dynamics.free_clock.blocking.certificate import (
            finite_bound,
        )
        from foundations.local_dynamics.free_clock.blocking.finite_roots import verify
        from foundations.local_dynamics.free_clock.blocking.interval import point

        path = Path(next(iter(blocking.__path__))) / "results" / "direct.json"
        rows = json.loads(path.read_text(), parse_float=Decimal)
        bounds = [
            verify(row)["loaded_clock"] for row in rows if row["layers"] in (4, 8)
        ]
        target = point("8.25").sqrt().strings()
        self.assertGreater(Fraction(bounds[0][0]), Fraction(target[1]))
        self.assertLess(Fraction(bounds[1][1]), Fraction(target[0]))
        self.assertEqual([finite_bound(mu) for mu in (0, Fraction(1, 25))], [237, 101])

    def test_equal_average_outer_rods_can_give_different_loaded_counts(self):
        from fractions import Fraction
        from foundations.local_dynamics.free_clock.blocking.shape import compare

        regular, deformed = compare()
        self.assertEqual(
            sum(regular["opposite_squared_lengths"]),
            sum(deformed["opposite_squared_lengths"]),
        )
        short = Fraction(deformed["matched_loaded_clock"][1])
        long = Fraction(regular["matched_loaded_clock"][0])
        self.assertGreater(long - short, Fraction(44, 10000))
        self.assertGreater(
            Fraction(regular["fixed_change"][0]), Fraction(deformed["fixed_change"][1])
        )

    def test_short_rule_reads_the_clock_using_only_rational_data(self):
        from fractions import Fraction as Q
        from foundations.local_dynamics.free_clock.blocking.readout import predict

        for mu, reading in [
            ("0", "2.8722813233"),
            ("0.02", "2.8741444700"),
            ("0.04", "2.8696689396"),
        ]:
            lo, hi = predict(mu)
            self.assertLessEqual(lo, Q(reading))
            self.assertLessEqual(Q(reading), hi)
            flo, fhi = predict(mu, "0.0000008")
            self.assertEqual(lo - flo, 1021 * Q("0.0000008"))
            self.assertLess((fhi - flo) / 2, Q("0.001"))
        for invalid in ("-0.001", "0.041"):
            with self.assertRaises(ValueError):
                predict(invalid)
        with self.assertRaises(TypeError):
            predict(0.02)
        with self.assertRaises(ValueError):
            predict("0.02", "0.002")
