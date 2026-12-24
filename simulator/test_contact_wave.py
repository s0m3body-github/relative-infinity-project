"""Moving material contacts, a radiating sheet and one returning optical phase."""

import itertools
import unittest
from fractions import Fraction as Q

X = (1, 0)
NEAR = (Q(120, 169), Q(119, 169))
TURNED = tuple(reversed(NEAR))


class ContactWave(unittest.TestCase):
    def test_shear_is_in_the_old_timelike_pair_work(self):
        from foundations.local_dynamics.contact_clock.waves.emission import (
            shear,
            stream_work,
        )

        for arm in (X, NEAR, TURNED):
            for speed in (Q(1, 7), Q(3, 5), Q(11, 13)):
                value = stream_work(6, 2, arm, speed)
                self.assertEqual(value, (arm[0] ** 2 - arm[1] ** 2) * 2 * Q(9, 80))
                self.assertEqual(stream_work(2, 6, arm, speed), -value)
                self.assertEqual(stream_work(6, 2, arm, speed, "external"), 0)
        self.assertEqual(shear(6, 2), Q(9, 80))
        self.assertEqual(shear(4, 4), 0)

    def test_same_reception_and_independent_geometry_benchmark(self):
        from foundations.local_dynamics.contact_clock.waves.emission import shot
        from gravity.vacuum_wave.interferometer import response

        for arm in (X, NEAR, TURNED):
            for signal in ("switch", "smooth"):
                result = shot(arm, source=signal)
                benchmark = response(arm, (1, 0, -1))["tt"]
                self.assertEqual(result["normalized"], benchmark)
                self.assertEqual(result["physical_coefficient"], Q(9, 160) * benchmark)
                self.assertEqual(result["normalized"], result["moving_chart"])
                self.assertEqual(
                    shot(arm, source=signal, reflection=Q(-3, 5))["normalized"],
                    -Q(7, 25) * benchmark,
                )
            self.assertEqual(
                shot(arm, source="switch", interaction="external")["normalized"], 0
            )

    def test_local_port_has_positive_storage_and_the_steady_calibration(self):
        from foundations.local_dynamics.contact_clock.waves.port import advance

        for x, m in [(1, 0), (-1, Q(4, 5)), (Q(1, 7), Q(-2, 3))]:
            y, next_m = advance(x, m, Q(-3, 5), Q(4, 5))
            self.assertEqual(y * y + next_m * next_m, x * x + m * m)
        self.assertEqual(advance(1, 2, Q(-3, 5), Q(4, 5)), (1, 2))
        with self.assertRaises(ValueError):
            advance(1, 0, 1, 1)

    def test_finite_source_and_matching_wave_cells(self):
        from foundations.local_dynamics.contact_clock.waves.emission import (
            cut_check,
            reached_edge,
        )

        self.assertFalse(reached_edge(3, 6, 1, 2))
        self.assertTrue(reached_edge(3, 4, 1, 2))
        for mesh in (1, 2, 3, 7, 16):
            pulse = cut_check(mesh)
            self.assertEqual(pulse["mean"], Q(1, 2))
            self.assertEqual(pulse["energy_per_side"], 2)
            self.assertEqual(pulse["cut_energy"], pulse["energy_per_side"])
            self.assertEqual(pulse["counterpropagating_momenta"], (2, -2))

    def test_population_rounding_is_bounded_for_all_finer_preparations(self):
        from foundations.local_dynamics.contact_clock.waves.emission import (
            counted_smooth,
        )

        for arm in (X, NEAR, TURNED):
            d = arm[0] ** 2 - arm[1] ** 2
            for r, gain in [(1, 1), (Q(-3, 5), Q(-7, 25))]:
                bound = None
                for n, m in [(8, 8), (20, 32), (41, 65), (80, 128)]:
                    value, new_bound = counted_smooth(arm, n, m, r)
                    self.assertLessEqual(abs(value - gain * d), new_bound)
                    if bound is not None:
                        self.assertLess(new_bound, bound)
                    bound = new_bound
                self.assertLess(bound, abs(gain * d))

    def test_early_gate_reads_the_prompt_fraction_of_the_same_pulse(self):
        from foundations.local_dynamics.contact_clock.waves.emission import shot

        for source in ("smooth", "switch"):
            for arm in (X, NEAR, TURNED):
                direct = shot(arm, source=source)
                echo = shot(arm, source=source, reflection=Q(-3, 5))
                self.assertEqual(
                    echo["early_reception"], -Q(3, 5) * direct["early_reception"]
                )
                self.assertEqual(direct["early_reception"], direct["normalized"] / 2)

    def test_tensor_forecast_is_independent_of_basis_and_signal(self):
        from foundations.local_dynamics.contact_clock.waves.network import donor_weights

        sites = ((1, 0), (Q(3, 5), Q(4, 5)), (Q(4, 5), Q(-3, 5)))
        weights = donor_weights(sites)
        self.assertEqual(weights, (Q(3, 5), Q(4, 5)))
        rotated = [(3 * x - 4 * y, 4 * x + 3 * y) for x, y in sites]
        self.assertEqual(donor_weights(rotated), weights)
        wave = (2 + 3j, 1 - 2j)
        observed = [a * wave[0] + b * wave[1] for a, b in sites]
        self.assertAlmostEqual(
            observed[0], sum(a * b for a, b in zip(weights, observed[1:]))
        )
        with self.assertRaises(ValueError):
            donor_weights(((1, 0), (2, 1), (4, 2)))

    def test_public_network_uses_separate_sites_windows_and_signed_residuals(self):
        from foundations.local_dynamics.contact_clock.waves.network import (
            archive,
            report,
        )

        data = archive()
        result = report()
        self.assertEqual(result["case"], "gw170817-hanford-quadratures")
        self.assertEqual(data["filter"]["site"], "L1")
        self.assertLess(data["filter"]["fit_Hz"][1], data["filter"]["score_Hz"][0])
        self.assertGreaterEqual(len(data["controls"]), 40)
        self.assertLess(
            max(v["gps"] for v in data["controls"]) + 16, data["event"]["gps"]
        )
        self.assertEqual(len(result["comparison"]["points"]), 2)
        for row in result["comparison"]["points"]:
            self.assertAlmostEqual(
                row["hajduch_minus_observed"], row["hajduch"] - row["observed"]
            )
            self.assertAlmostEqual(row["hajduch_minus_standard"], 0, places=5)
        self.assertGreater(result["network"]["residual_covariance"][0][0], 0)

    def test_six_bits_suffice_and_five_fail_for_a_fixed_gate(self):
        from foundations.local_dynamics.contact_clock.waves.budget import (
            decode,
            encode,
            gate_moments,
            port_gate,
        )

        for first in range(9):
            for second in range(9):
                history = [(1, Q(first - 4, 4)), (1, Q(second - 4, 4))]
                value, early = gate_moments(history)
                self.assertEqual(value, (3 * history[0][1] + history[1][1]) / 4)
                self.assertEqual(early, history[0][1] / 4)
                self.assertLessEqual(abs(decode(encode(value)) - value), Q(1, 64))
                self.assertEqual(port_gate(history, 1), value)
        witnesses = [gate_moments([(2, Q(k - 16, 16))])[0] for k in range(33)]
        self.assertTrue(all(b - a > Q(2, 64) for a, b in itertools.pairwise(witnesses)))
        h = [(1, Q(1, 4)), (1, Q(-3, 4))]
        self.assertEqual(port_gate(h, 1), port_gate([(2, 0)], 1))
        self.assertEqual(port_gate(h, Q(-3, 5)), Q(1, 25))
        self.assertEqual(port_gate([(2, 0)], Q(-3, 5)), 0)

    def test_frequency_split_reconstructs_both_returned_quadratures(self):
        from foundations.local_dynamics.contact_clock.waves.network import (
            archive,
            as_complex,
            report,
        )

        data = archive()
        for row in [data["event"], *data["controls"]]:
            bands = [as_complex(band) for band in row["bands"]]
            for total, parts in zip(as_complex(row["scores"]), zip(*bands)):
                self.assertAlmostEqual(total, sum(parts), places=11)
        fit = report(data)
        for family, candidate in (
            ("tensor", fit["network"]),
            ("zero", fit["zero_response"]),
            ("breathing_from_L1", fit["pure_breathing_from_L1"]),
        ):
            split = fit["subbands"][family]
            for total, parts in zip(
                candidate["residual"], zip(*split["observed_minus_forecast_by_band"])
            ):
                self.assertAlmostEqual(total, sum(parts), places=11)
            self.assertEqual(len(split["covariance_I_then_Q"]), 6)
            self.assertLessEqual(
                split["squared_distance_with_calibration"], split["squared_distance"]
            )
