"""A positive partial cross section already exceeds a printed theoretical total."""

import unittest
from . import bridge_source as s


class Source(unittest.TestCase):
    def test_rounding(self):
        self.assertEqual(s.abs_lower("-2.17e-4"), s.Fraction(2165, 10000000))
        self.assertEqual(s.abs_lower("1.56e-2"), s.Fraction(1555, 100000))
        self.assertGreater(s.lower(), s.Fraction("0.2325"))
