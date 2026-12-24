"""Small known margins, including a false cancellation in binary64."""

import unittest
from fractions import Fraction
import numpy as np
from . import packet_exact as pe


class Dyadic(unittest.TestCase):
    def test_exact_input(self):
        self.assertEqual(Fraction(pe.integer(0.1), pe.Q), Fraction(0.1))
        with self.assertRaises(ArithmeticError):
            pe.integer(2.0**-500)

    def test_hidden_margin(self):
        y = np.array([[1.0, 10.0], [2.0, 20.0]])
        a = pe.pair(y, 0.1, "upper")
        self.assertEqual(Fraction(a[0], pe.Q**2), 10 * Fraction(0.1) - 1)
        self.assertGreater(a[0], 0)
        np.testing.assert_array_equal(-a, pe.pair(y, 0.1, "lower"))

    def test_exact_normalization(self):
        a = np.array([-5, 2], dtype=object)
        g = np.array([[0.4], [0.6 - 2.0**-52]])
        exact = (-5 * Fraction(g[0, 0]) + 2 * Fraction(g[1, 0])) / sum(
            map(Fraction, g[:, 0])
        )
        upper = Fraction(pe.group(a, g)[0], pe.Q)
        self.assertGreaterEqual(upper, exact)
        self.assertLess(upper - exact, Fraction(1, pe.Q))

    def test_paths(self):
        a = np.array([1, -3, 4], dtype=object)
        g = np.array([[0.25, 0.5], [0.75, 0.5]])
        r = pe.group(a, g)
        self.assertEqual(list(r), [-2 * pe.Q, -pe.Q, 4 * pe.Q])
