from fractions import Fraction as F
from unittest import TestCase
from .pairs import identify, sample, blind, zero_bounds, log, decode, moments


class Repeated(TestCase):
    def test_equal_and_opposite(self):
        for i in range(6):
            world = sample([6*i+i])
            self.assertEqual(identify(world)[0], (int(i>=4),)*2)
            self.assertEqual(decode(log(world)),moments(world))

    def test_dark(self):
        first = sample([0,1,6,7])
        final = sample([28,29,34,35])
        self.assertEqual(log(first),log(final))
        self.assertEqual(identify(first)[0], (0,1))
        self.assertEqual(zero_bounds(decode(log(final)))[:2], (0,1))

    def test_stable_and_renewed(self):
        stable = sample([0,7,28,35])
        self.assertEqual(identify(stable,F(0))[0], (F(1,2),)*2)
        self.assertEqual(blind(decode(log(stable))), (0,1))
        renewed = sample(range(36))
        self.assertEqual(identify(renewed)[0], (0,1))
        with self.assertRaises(ValueError):
            identify(renewed,F(0))
