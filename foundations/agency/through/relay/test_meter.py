from itertools import product
from unittest import TestCase

from .meter import read, mean, expectation
from .word import populations


class MeterTests(TestCase):
    def test_all_two_tick_histories(self):
        for a, b, c in product(range(4), repeat=3):
            self.assertEqual(mean(a, b, c, 2), a == b == c)

    def test_reuse_ignores_first(self):
        self.assertEqual(mean(3, 0, 0, 2, reuse=True), 1)
        self.assertEqual(mean(3, 0, 0, 2), 0)

    def test_one_register(self):
        self.assertEqual(read(3, 2, 3, 1, 2, 2), -1)

    def test_replacement(self):
        left, right = populations(2)
        self.assertEqual(expectation(left, (False, False)), expectation(right, (False, False)))
        self.assertEqual(expectation(left, (True, False)), expectation(right, (True, False)))
        self.assertGreater(expectation(left, (True, True)), expectation(right, (True, True)))
