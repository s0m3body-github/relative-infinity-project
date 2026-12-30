"""Try to beat the proposed bounds without assuming the cluster symmetry."""

from fractions import Fraction
import unittest
import numpy as np
from scipy.stats import binom
from . import scope, tolerance as t


class Tolerance(unittest.TestCase):
    def test_oracle(self):
        for eta in (0, 0.8, 1):
            table = t.witness(eta, 1, 0, 0)
            np.testing.assert_allclose(table, eta * scope.cluster() + (1 - eta) / 16, atol=1e-14)
            self.assertAlmostEqual(t.wins(table), (1 + eta / np.sqrt(2)) / 2)

    def test_three_distinct_limits(self):
        d = (np.sqrt(2) - 1) / 4
        np.testing.assert_allclose(t.bounds(1, 0, 0, 0), [d, d])
        np.testing.assert_allclose(t.bounds(1, 0, d / 2, d / 2), [0, d], atol=1e-14)
        np.testing.assert_allclose(t.bounds(1, 4*d, 0, 0), [0, 0], atol=1e-14)
        np.testing.assert_allclose(t.bounds(0.8, 0, 0, 0), [0, 0.2*np.sqrt(2) - 0.25])

    def test_uniform_needs_no_change(self):
        # A distance from zero instead of the target returned 1/2 for every input.
        same = np.full((2,)*8, 1/16)
        np.testing.assert_allclose(t.relaxed_minima(same, 0, 0, 0), [0, 0], atol=1e-12)

    def test_asymmetric_margins(self):
        for args in [(1, 0.12, 0, 0.05), (0.95, 0, 0.02, 0), (1, 0.05, 0.02, 0.07)]:
            check = t.check(*args)
            self.assertLess(check["max_error"], 1e-9)
            self.assertGreater(check["full"], check["signal"])

    def test_lose_one_and_correct_it(self):
        # Exhaust the late local choices, then check a one-way correction.
        for a, d in t.bits(2):
            scores = []
            for b0, b1, c0, c1 in t.bits(4):
                score = sum(((b0, b1)[y] ^ (c0, c1)[z]) == (d if z else a ^ y)
                            for y, z in t.bits(2))
                scores.append(score)
            self.assertEqual(sorted(scores), [1]*8 + [3]*8)
            for received_y, b, z in t.bits(3):
                c = b ^ (d if z else a ^ received_y)
                self.assertEqual(b ^ c, d if z else a ^ received_y)

    def test_fixed_size(self):
        for n in (1, 32, 256):
            row = t.trial_test(n, 0.8, 0.1)
            self.assertLessEqual(row["size"], 0.05)
            self.assertGreater(binom.sf(row["threshold"] - 2, n, 0.775), 0.05)
            self.assertGreater(row["power_randomized"], 0.05)
        # A persistent bad block is allowed by a marginal-only cap, not a conditional cap.
        row = t.trial_test(256, 1, 0.1)
        self.assertGreater(0.1 + 0.9*binom.sf(row["threshold"] - 1, 256, 0.75), 0.05)
        self.assertIsNone(t.trial_test(256, 0.8, 0.2))

    def test_exact_sizes(self):
        # Integer binomial weights. Include the mass just below the rejection region.
        for row in t.sampling():
            p = (3 + Fraction(str(row["contact"]))) / 4
            a, b = p.numerator, p.denominator
            n, k = row["n"], row["threshold"]
            term, total, den = a**n, 0, b**n
            for i in range(n, k - 1, -1):
                total += term
                term, rem = divmod(term * i * (b-a), a * (n-i+1))
                self.assertEqual(rem, 0)
            self.assertLessEqual(20*total, den)
            self.assertGreater(20*(total+term), den)
            self.assertAlmostEqual(total/den, row["size"], places=11)
            self.assertAlmostEqual((den-20*total)/(20*term), row["tie_at_previous"], places=9)

    def test_input_domain(self):
        for i in range(4):
            for bad in (float("nan"), -0.01, 1.01):
                args = [1, 0, 0, 0]
                args[i] = bad
                with self.assertRaises(ValueError):
                    t.witness(*args)
