"""Cross-check exact design and the safeguards on the public movie reduction."""
from fractions import Fraction
from itertools import product
from unittest import TestCase
from ..duration.reproduce_movie import difference, aggregate
from .sensitivity import critical, design, power


class SignTest(TestCase):
    def test_too_few_people(self):
        for n in range(1, 6):
            self.assertIsNone(design(n)["p80_units"])
        self.assertEqual(critical(6), 6)
        self.assertEqual(critical(20), 15)
        self.assertRaises(ValueError, critical, 0)

    def test_enumerated_signs(self):
        for n in (6, 9, 10):
            for p in (Fraction(1, 4), Fraction(2, 3), Fraction(1)):
                mass = sum(p**sum(s) * (1-p)**(n-sum(s))
                           for s in product((0, 1), repeat=n)
                           if max(sum(s), n-sum(s)) >= critical(n))
                self.assertEqual(mass, power(n, p))
                self.assertEqual(mass, power(n, 1-p))

    def test_both_tails(self):
        for n in range(1, 161):
            self.assertLessEqual(power(n, Fraction(1, 2)), Fraction(1, 20))
            self.assertEqual(power(n, 1), int(n >= 6))

    def test_reject_bad_evidence(self):
        self.assertRaises(ValueError, aggregate, {})
        for bad in ({"k": 3.}, {"k": 4}, {}, {"k": 3, "more": 1}):
            self.assertRaises(ValueError, difference, {"k": 3}, bad)
        for bad in ([2.1], [float("nan")], []):
            self.assertRaises(ValueError, difference, [2.], bad)
        self.assertLess(difference([2.], [2. + 1e-12]), 1e-10)
