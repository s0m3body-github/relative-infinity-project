import unittest
from itertools import product
from collections import Counter
from . import paths, order


class SequenceChecks(unittest.TestCase):
    def test_histograms(self):
        for panel in [order.table(), ("1001", "0111", "0101", "0000"),
                      ("101", "111", "110"), ("000", "000"), ("100", "100")]:
            for cols in (panel, [w[::-1] for w in panel]):
                r, c = order.margins(cols)
                self.assertEqual(paths.count(r, c), order.distribution(r, c, "forward"))

    def test_prefix_and_regression(self):
        for raw in product("01", repeat=9):
            panel = ["".join(raw[i:i+3]) for i in range(0, 9, 3)]
            d = paths.check(panel)
            self.assertLessEqual(d["after"], sum(d["cap"]))
            self.assertEqual(d["cross"], d["fixed_cross"])

    def test_figure_bound(self):
        d = paths.check(order.table())
        self.assertEqual(d["cap"], [2, 7, 10, 11])
        self.assertEqual(d["cap"], d["seen"])

    def test_convolution(self):
        self.assertEqual(paths.convolve([Counter({1: 2, 2: 3}), Counter({1: 4, 2: 5})]),
                         Counter({2: 8, 3: 22, 4: 15}))
