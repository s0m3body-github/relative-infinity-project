from fractions import Fraction as F
import unittest
from itertools import combinations
from math import comb
from . import orbit as o


class OrbitTests(unittest.TestCase):
    def test_action(self):
        maps = o.maps()
        self.assertEqual(len(set(maps)), 992)
        for perm in maps:
            self.assertEqual(sorted(perm), list(range(32)))
        for i, j in combinations(range(32), 2):
            self.assertEqual(len({(p[i], p[j]) for p in maps}), 992)

    def test_edges(self):
        for name in o.SEEDS:
            for k in (0, 1, 2, 30, 31, 32):
                self.assertEqual(len(o.layer(name, k)), comb(32, k))

    def test_paths(self):
        for name in o.SEEDS:
            for n in (27, 29, 32):
                for r in (F(0), F(1, 4), F(1)):
                    result = o.supersets(name, n)
                    self.assertEqual(o.stay(n, result, r), o.paths(name, n, r))

    def test_delivery_extremes(self):
        # Even a perfect opposite request gives a legal all-fault pattern.
        for n in range(33):
            row = o.supersets("natural", n)
            self.assertEqual(o.stay(n, row, F(0)), 1)
            self.assertEqual(o.stay(n, row, F(1)), 1)
