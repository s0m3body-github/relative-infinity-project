"""Chronological and calibration controls for the December transfer tests."""

import unittest
import numpy as np


class TransferTests(unittest.TestCase):
    def test_share_fit_reaches_interior_and_physical_edges(self):
        from foundations.five_dimensional_model.clock_and_fall.ring.timing.paired_returns import (
            simplex_fit,
        )

        for target, expected in [
            ([0.2, 0.3], [0.2, 0.3]),
            ([0.8, 0.8], [0.5, 0.5]),
            ([-1, 0.3], [0, 0.3]),
            ([2, -1], [1, 0]),
        ]:
            np.testing.assert_allclose(
                simplex_fit(-np.array(target), np.eye(2)), expected, atol=1e-12
            )
        np.testing.assert_equal(simplex_fit(np.zeros(2), np.zeros((2, 2))), [0, 0])

    def test_lunar_nights_have_equal_weight_and_are_disjoint(self):
        from rip_queue.lunar_chronology import split_nights, score

        rows = [("2021-01-01", 1, 0.0, 1.0)] * 3 + [
            ("2021-01-02", 1, 2.0, 1.0),
            ("2021-01-03", 1, 4.0, 1.0),
            ("2021-01-04", 1, 5.0, 1.0),
        ]
        training = split_nights(rows)
        self.assertEqual(training, {"2021-01-01", "2021-01-02"})
        early = score([r for r in rows if r[0][:10] in training])
        self.assertAlmostEqual(early["candidate_m"], 2**0.5)
        self.assertEqual(early["de421_m"], 1)
        self.assertEqual(early["points"], 4)
        self.assertEqual(
            score([r for r in rows if r[0][:10] not in training])["nights"], 2
        )

    def test_ring_swap_obeys_local_detailed_balance(self):
        from itertools import product
        from rip_queue.shadow_relaxation import defect_change

        q = 0.25
        for seq in product((0, 1), repeat=6):
            if sum(seq) != 3:
                continue
            for i in range(6):
                b = list(seq)
                j = (i + 1) % 6
                b[i], b[j] = b[j], b[i]
                defects = lambda a: sum(a[k] == a[(k + 1) % 6] for k in range(6))
                d = defect_change(seq[i - 1], seq[i], seq[j], seq[(i + 2) % 6])
                self.assertEqual(d, defects(b) - defects(seq))
                self.assertEqual(
                    q ** defects(seq) * min(1, q**d),
                    q ** defects(b) * min(1, q ** (-d)),
                )

    def test_shared_collision_weights_mix_detector_counts(self):
        from rip_queue.encounter_middle import joint_counts
        from rip_queue.hydrogen_mixtures import transfer

        a = dict(two_p=1.0, s_over_p=2.0)
        b = dict(two_p=3.0, s_over_p=0.0)
        num, den = joint_counts(a, [b], "s_over_p", 0.5)
        self.assertAlmostEqual(num / den, 0.5)
        # One shared mixture covers both opposed records only at equal shares.
        n = np.array([[0.0, 2.0], [2.0, 0.0]])
        d = np.ones_like(n)
        test = transfer(n, d, np.array([0.9, 0.9]), np.array([1.1, 1.1]), [], [0, 1])
        np.testing.assert_allclose(test["weights"], [0.5, 0.5], atol=1e-10)
        miss = transfer(n, d, np.array([1.5, 1.5]), np.array([2.5, 2.5]), [], [0, 1])
        self.assertLess(miss["margin"], 0)

    def test_solid_angle_integral_includes_forward_and_backward_cones(self):
        from rip_queue.encounter_forecast import sphere_integral

        for order in (16, 32):

            def density(angles):
                u = np.cos(np.radians(angles))
                values = np.column_stack((1 + u, 2 + u**2, 3 + u + u**2))
                return dict(bare=values, active={"ground": 2 * values})

            result = sphere_integral(density, order)
            expected = 4 * np.pi * np.array([1.0, 2 + 1 / 3, 3 + 1 / 3])
            np.testing.assert_allclose(result["bare"], expected, rtol=1e-12)
            np.testing.assert_allclose(result["ground"], 2 * expected, rtol=1e-12)

    def test_eighth_contact_includes_energy_gate_and_both_signs(self):
        from rip_queue.encounter_forecast import eighth_readout

        b = np.array([1.0, 2.0, 3.0])
        a = np.array([3.0, 4.0, 7.0])
        c = np.array([19.0, 20.0, 39.0])
        np.testing.assert_array_equal(eighth_readout(b, a, c, 0), b)
        np.testing.assert_array_equal(eighth_readout(b, a, c, 0.5), [3, 4, 7])

    def test_coherent_quadrature_has_conjugate_reverse_transfer(self):
        from math import pi
        from quantum.electron_current.collision_light.response.distorted_return.backward_exchange import (
            rotate,
        )

        cols = [
            [0, 0, [0.0, 0.0], [0.0, 0.0], 0],
            [1, 0, [0.0, 0.0], [0.0, 0.0], 0],
            [2, 1, [0.0, 0.0], [0.0, 0.0], 0],
        ]
        for angle in (0.37, -0.83):
            v, err = rotate(cols, 0, "singlet-ground", (1, 1), angle, phase=pi / 2)
            self.assertAlmostEqual(v[1][2][0], -np.sin(angle))
            self.assertAlmostEqual(v[1][2][1], 0)
            back, err2 = rotate(v, 0, "singlet-ground", (1, 1), -angle, phase=pi / 2)
            np.testing.assert_allclose(
                [r[2] for r in back], np.zeros((3, 2)), atol=1e-14
            )
            self.assertLess(max(err, err2), 1e-14)

    def test_exact_two_path_probability_window_respects_both_inequalities(self):
        from rip_queue.hydrogen_mixtures import two_path_window

        v = two_path_window(np.array([[-0.1, 0.9], [0.3, -0.7], [1.0, 1.0]]))
        self.assertAlmostEqual(v[0], 0.1)
        self.assertAlmostEqual(v[1], 0.3)
        self.assertEqual(v[2:], (0, 1))

    def test_total_path_bounds_preserve_orbital_anticorrelation(self):
        from rip_queue.eighth_path_bounds import path_bounds

        values = {
            "bare": [1.0, 9.0, 10.0],
            "dipole": [4.0, 7.0, 11.0],
            "singlet": [6.0, 3.0, 9.0],
        }
        record = path_bounds(values, 0.5)
        self.assertEqual(record["total_interval"], [9.0, 11.0])
        self.assertEqual(record["two_p_interval"], [3.0, 9.0])
        self.assertAlmostEqual(record["frozen"][2], (10.0 + (7 * 11.0 + 9.0) / 8) / 2)
