import unittest
from itertools import product
from collections import Counter
from fractions import Fraction
from . import order as o


class TestOrder(unittest.TestCase):
    def test_exact_tables(self):
        for series in (("100", "110", "001"), ("100", "001", "001", "000"),
                       ("1100", "0110", "1010", "1111")):
            r, c = o.margins(series)
            choices = [tuple(w for w in o.words(len(c), k)) for k in r]
            tables = [v for v in product(*choices) if o.margins(v)[1] == c]
            for metric in o.METRICS:
                truth = Counter(sum(o.score(w, metric) for w in v) for v in tables)
                self.assertEqual(o.distribution(r, c, metric), truth)

    def test_schedule(self):
        self.assertEqual(o.union(3, (1, 1)), Counter({1: 3, 2: 6}))
        self.assertEqual(o.union(4, (2, 0, 4)), Counter({4: 6}))

    def test_contrast(self):
        data = ["01011", "11001", "00000"]
        out = o.record(data)
        self.assertEqual(out["later"], [4, 7])
        self.assertEqual(out["first"], [2, 8])
        self.assertEqual(out["contrast"], str(Fraction(4, 7)-Fraction(2, 8)))
        self.assertEqual(o.score(data[0], "forward"), 3)
        self.assertEqual(o.score(data[0], "adjacent"), 1)
        self.assertEqual(o.score(data[0], "span"), 3)
        self.assertEqual(o.score(data[0], "arrow"), -1)

    def test_reversal(self):
        self.assertEqual(o.score("11000", "arrow"), 3)
        self.assertEqual(o.score("00011", "arrow"), -3)
        self.assertEqual(o.score("00000", "forward"), 0)
        self.assertEqual(o.score("11111", "adjacent"), 4)
        self.assertEqual(o.record(o.table())["people"], 32)
