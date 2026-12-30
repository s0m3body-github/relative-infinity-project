from collections import Counter
from itertools import product
from unittest import TestCase

from .word import bounds, histories, populations, persistent, trace


class WordTests(TestCase):
    def test_fixed_binary_deadline(self):
        for row in product(range(2), repeat=4):
            for x in (0, 1):
                abc = trace(row, x, 1)
                self.assertEqual(bounds(abc), (persistent(abc),)*2)

    def test_all_pairs(self):
        left, right = populations(2)
        for i, j in product(range(4), repeat=2):
            self.assertEqual(Counter((a[i], a[j]) for a in left),
                             Counter((a[i], a[j]) for a in right))
        for x in (0, 1):
            self.assertEqual(sum(persistent(trace(r, x, 2)) for r in left)*3, len(left))
            self.assertFalse(any(persistent(trace(r, x, 2)) for r in right))

    def test_coupled_delivery(self):
        for row in product(range(4), repeat=4):
            for x in (0, 1):
                self.assertEqual(histories(row, x, 2), trace(row, x, 2))
