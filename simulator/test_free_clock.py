"""Finite two-echo clocks, gravitational response and the dated Saturn check."""

import unittest
from fractions import Fraction as F


class FallingClock(unittest.TestCase):
    def test_two_returns_determine_a_constant_axial_tide_without_a_ruler(self):
        from foundations.local_dynamics.free_clock.radar import returns, infer_tide

        for tide in (F(-1, 40), F(0), F(1, 32)):
            for spacing in (F(1), F(3, 4)):
                first, second = returns(tide, spacing)
                answer = infer_tide(first, second)
                self.assertLessEqual(answer[0], tide)
                self.assertGreaterEqual(answer[1], tide)
                self.assertLess(answer[1] - answer[0], F(1, 10**11))
        self.assertEqual(returns(0, 1), ((1, 1), (2, 2)))

        # Wide readout errors can straddle the certified domain.
        self.assertEqual(infer_tide((1, 1), (F(3, 2), F(5, 2))), (-F(1, 4), F(1, 4)))
        for k in (F(-1, 5), F(1, 5)):
            self.assertLessEqual(infer_tide(*returns(k, 1))[0], k)
            self.assertGreaterEqual(infer_tide(*returns(k, 1))[1], k)

    def test_two_echoes_can_hide_a_time_dependent_tide(self):
        from foundations.local_dynamics.free_clock.radar import hidden_clock

        plain = hidden_clock(F(0))
        changed = hidden_clock(F(1, 400))
        self.assertEqual(plain["returns"], changed["returns"])
        self.assertEqual(changed["initial_scale"], 1)
        self.assertEqual(changed["initial_rate"], 0)
        self.assertNotEqual(plain["initial_tide"], changed["initial_tide"])

    def test_empty_volume_varies_with_the_edge_but_adds_across_a_split(self):
        from foundations.local_dynamics.free_clock.volume import volume_audit

        r = volume_audit()
        self.assertTrue(r["additive"])
        self.assertNotEqual(r["log_volume_gradient"], 0)
        self.assertEqual(r["fixed_geometry_density_change"], 0)
        self.assertGreater(r["gradient_without_area_term"], 0)

    def test_jpl_duplicates_and_cutoff(self):
        from gravity.orbits.linear_tide.cassini.records import range_rows

        rows = range_rows()
        early = [r for r in rows if r.utc < "2011"]
        self.assertEqual((len(early), len(rows) - len(early)), (110, 86))
        self.assertEqual(len({(r.utc, r.station) for r in rows}), 193)
        self.assertTrue(all(r.echo > 7000 for r in rows))

    def test_distance_bound_and_third_echo(self):
        from foundations.local_dynamics.free_clock.radar import (
            exterior_error,
            returns,
            predict_third,
        )

        b, r = F(1, 10), F(4)
        aligned = (1 / (r - b) ** 2 - 1 / (r + b) ** 2) / (2 * b)
        self.assertEqual(aligned - 2 / r**3, exterior_error(1, r, b))
        x, y, z = [
            returns(k, s)
            for k, s in [(F(1, 32), 1), (F(-1, 80), F(2, 3)), (F(-3, 160), F(4, 5))]
        ]
        pred = predict_third(x, y, z[0])
        self.assertLessEqual(pred[0], z[1][0])
        self.assertGreaterEqual(pred[1], z[1][1])
        self.assertLess(pred[1] - pred[0], F(1, 10**11))

    def test_clock_count_with_changed_volume(self):
        from foundations.local_dynamics.free_clock.volume import volume_audit

        r = volume_audit()
        self.assertLess(r["clock_flat"][1], r["clock_curved"][0])
        self.assertGreater(r["curved_lambda"][0], 0)

    def test_archived_station_timing_and_paired_forecasts(self):
        from gravity.orbits.linear_tide.cassini.records import (
            range_rows,
            station_echo_delay,
            report,
        )

        for row in range_rows():
            self.assertAlmostEqual(
                station_echo_delay(row), 154e-6 if row.station in (24, 25, 26) else 0
            )
        case = report()
        pts = case["comparison"]["points"]
        self.assertEqual(len(pts), 86)
        self.assertTrue(
            all(p["setting"].startswith(("2011", "2012", "2013", "2014")) for p in pts)
        )
        self.assertTrue(all(p["observed_se"] is None for p in pts))
        self.assertTrue(
            all(
                abs(p["hajduch"] - p["standard"] - p["hajduch_minus_standard"]) < 1e-10
                for p in pts
            )
        )

    def test_one_byte_for_a_family_of_clock_baselines(self):
        from foundations.local_dynamics.free_clock.radar import (
            encode_tide,
            decode_ratio,
            clock_factor,
            code_budget,
        )

        cert = code_budget()
        self.assertGreater(cert["minimum_width"], F(256, 1000))
        self.assertLess(cert["max_abs_ratio_error"], F(1, 1000))
        self.assertEqual(encode_tide(F(-1, 4)), 0)
        self.assertEqual(encode_tide(F(1, 4)), 255)
        for q in (F(-1, 4), F(-1, 9), F(1, 4)):
            code = encode_tide(q)
            for ratio in (F(1, 7), F(2, 3), F(1)):
                lo, hi = decode_ratio(code, ratio)
                truth = clock_factor(q * ratio**2, 1)
                self.assertLessEqual(lo, truth[0])
                self.assertGreaterEqual(hi, truth[1])
                self.assertLess(hi - lo, F(2, 1000))

    def test_known_signal_recovery_and_date_blind_calibration(self):
        from dataclasses import replace
        from gravity.orbits.linear_tide.cassini.fit import (
            load,
            NOMINAL,
            calibrate,
            predict,
        )

        data = load()
        truth = dict(SatX=0.1, SatVZ=-0.2, lambda27=3.0)
        artificial = [replace(d, observed=predict(d, truth)) for d in data]
        p = calibrate(artificial, columns=NOMINAL + ("lambda27",))
        self.assertAlmostEqual(p["lambda27"], 3, places=7)
        changed = [
            replace(d, observed=1e9) if d.utc >= "2011" else d for d in artificial
        ]
        self.assertEqual(p, calibrate(changed, columns=NOMINAL + ("lambda27",)))

    def test_source_on_clock_forecast_uses_only_unloaded_clock_and_added_mass(self):
        from foundations.local_dynamics.free_clock.volume import (
            loaded_clock,
            effective_mass,
        )

        q0 = F(-33, 4)
        for law in ("Hajduch", "Regge"):
            self.assertEqual(loaded_clock(q0, 0, law)[0], (q0, q0))
            lo, hi = effective_mass(q0, q0, law)
            self.assertLessEqual(lo, 0)
            self.assertGreaterEqual(hi, 0)
            (a, b), time = loaded_clock(q0, F(1, 25), law)
            self.assertLess(b, q0)
            self.assertLess(b - a, F(1, 10**11))
            self.assertGreater(effective_mass(a, q0, law)[0], F(1, 25))
            self.assertLess(effective_mass(b, q0, law)[1], F(1, 25))
        h = loaded_clock(q0, F(1, 25), "Hajduch")[1]
        r = loaded_clock(q0, F(1, 25), "Regge")[1]
        self.assertGreater(h[0], r[1])

    def test_refined_curl_and_refitted_loaded_clock(self):
        from foundations.local_dynamics.free_clock.refinement import (
            curl_squared,
            field,
            comparison,
        )
        from math import sqrt

        a, x = -33 / 16, 49 / 16
        eps = 2e-6
        for law, target in [("Hajduch", sqrt(float(curl_squared()))), ("Regge", 0)]:
            dx = (field(a, x + eps, 0, 0, law)[0] - field(a, x - eps, 0, 0, law)[0]) / (
                2 * eps
            )
            da = (field(a + eps, x, 0, 0, law)[1] - field(a - eps, x, 0, 0, law)[1]) / (
                2 * eps
            )
            self.assertAlmostEqual(dx - da, target, places=7)
            r = comparison(law)
            self.assertLess(r["max_residual"], 1e-10)
            self.assertGreater(r["fine_matched_time"], r["empty_time"])
            self.assertGreater(r["coarse_time"] - r["fine_matched_time"], 0.019)
            self.assertGreater(abs(r["inherited_radial_residual"]), 0.08)
        from foundations.local_dynamics.free_clock.refinement import midpoint_weights

        for x in (F(23, 8), F(3), F(49, 16), F(7, 2)):
            wt, ws, jac = midpoint_weights(x)
            self.assertEqual(wt, ws)
            self.assertGreater(jac, 0)
        self.assertGreater(curl_squared(), 0)
