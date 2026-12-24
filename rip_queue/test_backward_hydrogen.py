import unittest
from fractions import Fraction as F
from math import pi


class BackwardBudgetTests(unittest.TestCase):
    def test_minimum_flux_and_which_channel_can_supply_it(self):
        from .backward_budget import allowed_yields

        # 2p >= 0.75 and 2s/2p >= 1.92 require a total of at least 2.19.
        result = allowed_yields(
            (F("1.37"), F("3.05")),
            (F(".75"), F("1.31")),
            (F("1.92"), F("2.42")),
            F("1.01"),
            F("1.02"),
        )
        self.assertEqual(result["minimum_total"], F("2.19"))
        self.assertEqual(result["shortfall"], F(".16"))
        self.assertIsNone(result["p_at_fixed_total"])
        self.assertIsNone(result["p_at_fixed_s"])
        self.assertEqual(result["s_at_fixed_p"][0], F("1.9584"))

    def test_measurement_windows_can_be_incompatible(self):
        from .backward_budget import allowed_yields

        with self.assertRaises(ValueError):
            allowed_yields((1, 2), (3, 4), (2, 3), 1, 3)


class EncounterTests(unittest.TestCase):
    def test_antipodal_return_reverses_only_the_odd_sector(self):
        from math import pi
        from quantum.electron_current.collision_light.response.distorted_return.backward_exchange import (
            rotated_packet,
        )

        packet = dict(
            target=dict(edge=[1], overlaps=[[1], [1], [1]]),
            partials={
                "54.4": {
                    str(j): dict(
                        columns=[[0, j, [0, 0], [0, 0], 0], [1, j, [0, 0], [0, 0], 0]]
                    )
                    for j in range(113)
                }
            },
        )
        p, defect = rotated_packet(
            packet, 54.4, "ground", "J0-1", pi / 2, reverse_odd=True
        )
        plus, _ = rotated_packet(packet, 54.4, "ground", "J0-1", pi / 2)
        self.assertAlmostEqual(
            complex(*p["partials"]["54.4"]["0"]["columns"][1][2]), 1j
        )
        self.assertAlmostEqual(
            complex(*p["partials"]["54.4"]["1"]["columns"][1][2]), -1j
        )
        self.assertEqual(p["partials"]["54.4"]["0"], plus["partials"]["54.4"]["0"])
        self.assertEqual(p["partials"]["54.4"]["2"], packet["partials"]["54.4"]["2"])
        self.assertLess(defect, 1e-14)

    def test_probability_change_bounds_every_oscillator_starting_phase(self):
        from math import pi, sqrt
        from .backward_duration import clock_bound

        result = clock_bound((0.0, 0.25), (0.75, 1.0))
        slip = sqrt(54.4 / 50) - 1
        self.assertAlmostEqual(result["minimum_phase_slip_rad"], pi / 6)
        self.assertAlmostEqual(result["minimum_phase_at_54_rad"], pi / 6 / slip)
        self.assertTrue(result["constant_rate_excluded"])
        self.assertFalse(clock_bound((0.2, 0.7), (0.4, 1.0))["constant_rate_excluded"])

    def test_one_population_fraction_must_satisfy_both_energies(self):
        import numpy as np
        from .backward_population import population_gate

        # Half-space at one energy needs w >= .55; another needs w <= .45.
        first = np.array([[-0.55, 0, 0, 0, 0], [0.45, 0, 0, 0, 0]])
        second = np.array([[0.45, 0, 0, 0, 0], [-0.55, 0, 0, 0, 0]])
        self.assertEqual(population_gate(first, second)["possible_cells"], 0)
        alone = population_gate(first[:1], second[:1])
        self.assertAlmostEqual(alone["example"]["probability_interval"][0], 0.55)
        self.assertEqual(alone["example"]["probability_interval"][1], 1)

    def test_training_strength_uses_the_two_asymmetric_error_bars(self):
        import numpy as np
        from .backward_comparison import DEGREES, fit

        rows = [dict(data=dict(observed=2.0, lower=1.6, upper=2.1))]
        numerator = np.array([[1.0, 0, 1, 0, 0]])
        denominator = np.array([[1.0, 0, 0, 0, 0]])
        index, loss = fit(rows, (numerator, denominator))
        self.assertEqual(DEGREES[index], 90)
        self.assertEqual(loss, 0)
        index, _ = fit(rows, (denominator, denominator))
        self.assertEqual(DEGREES[index], 0)

    def test_elastic_identity_is_available_and_triplet_is_a_control(self):
        from quantum.electron_current.collision_light.response.distorted_return.backward_exchange import (
            rotate,
        )

        columns = [
            [0, 0, [0, 0], [0, 0], -0.12],
            [1, 0, [0, 0], [0, 0], 0.2],
            [2, 1, [0, 0], [0, 0], -0.3],
        ]
        out, defect = rotate(columns, 0, "singlet-ground", (1, 1), pi / 2)
        self.assertAlmostEqual(complex(*out[1][2]), 1j)
        self.assertAlmostEqual(complex(*out[0][2]), -1)
        self.assertEqual(out[1][3], [0, 0])
        self.assertEqual(out[2], columns[2])
        self.assertLess(defect, 1e-14)
        zero, _ = rotate(columns, 0, "ground", (1, 1), 0)
        self.assertEqual(zero, columns)

    def test_signed_dipole_is_reversible_and_leaves_the_dark_wave_alone(self):
        from quantum.electron_current.collision_light import angular
        from quantum.electron_current.collision_light.response.distorted_return.backward_exchange import (
            rotate,
        )

        j = 1
        a, b = [angular.coulomb(0, j, 1, ell, j, 1) for ell in (0, 2)]
        cols = [
            [0, 1, [-0.1, 0.2], [0.1, -0.02], 0],
            [1, 1, [0.15, 0.12], [0.05, 0.02], 0.2],
            [2, 0, [b, 0], [0.1, 0.3], -0.1],
            [2, 2, [-a, 0], [0.07, -0.15], 0.1],
        ]
        out, defect = rotate(cols, j, "dipole", (1, 1), 0.71)
        self.assertLess(defect, 1e-14)
        self.assertAlmostEqual(
            b * complex(*out[2][2]) - a * complex(*out[3][2]), b * b + a * a
        )
        self.assertEqual(out[0], cols[0])
        back, _ = rotate(out, j, "dipole", (1, 1), -0.71)
        for before, after in zip(cols, back, strict=True):
            for idx in (2, 3):
                self.assertAlmostEqual(complex(*before[idx]), complex(*after[idx]))
            self.assertEqual(before[-1], after[-1])

    def test_timing_signs_are_averaged_before_forming_the_ratio(self):
        from quantum.electron_current.collision_light.response.distorted_return.backward_exchange import (
            harmonics,
            basis,
            even,
        )
        import numpy as np

        angle = 0.62
        p = np.array([3, 0.1, 1, 0.1, -0.05])
        s = np.array([2, 0.4, -0.6, -0.1, 0.03])
        b = basis([angle, -angle])
        fitted = harmonics(basis(2 * pi * np.arange(5) / 5) @ s)
        np.testing.assert_allclose(fitted, s, atol=1e-14)
        actual = (basis(angle) @ even(s)) / (basis(angle) @ even(p))
        self.assertAlmostEqual(actual, (b @ s).mean() / (b @ p).mean())
        self.assertGreater(abs(actual - ((b @ s) / (b @ p)).mean()), 0.01)

    def test_grid_certificate_retains_a_narrow_passing_interval_between_nodes(self):
        import numpy as np
        from .backward_comparison import circle_gate

        # A tiny admissible arc around half a grid step has no sampled passing angle.
        theta = np.deg2rad(0.125)
        cut = [-1 + 1e-10, np.cos(theta), np.sin(theta), 0, 0]
        result = circle_gate(np.array([cut]))
        self.assertEqual(result["grid_passes"], 0)
        self.assertGreater(result["possible_cells"], 0)
        self.assertEqual(
            circle_gate(np.array([[-0.1, 0, 0, 0, 0]]))["possible_cells"], 0
        )
