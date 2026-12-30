import unittest
import numpy as np
from . import disrupt as d
from . import judgment as j


class Disruption(unittest.TestCase):
    def test_constant_identity(self):
        pair = j.source("first")[0]
        for penalty in (1, 4, 16):
            d.compare(pair, "constant", penalty)

    def test_no_evaluation_mean(self):
        pair = j.source("second")[0]
        altered = [x.copy() for x in pair]
        for x in altered:
            x[55:, 2] = 1
        self.assertTrue(np.array_equal(d.features(pair, "mean")[0],
                                       d.features(altered, "mean")[0]))

    def test_unchanged(self):
        for name in j.NAMES:
            pair = j.source(name)[0]
            self.assertAlmostEqual(d.compare(pair, "main", 4)[0],
                                   j.forecast(pair, "main", 0)[3])
