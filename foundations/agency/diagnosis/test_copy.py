from fractions import Fraction as F
import unittest

from .copy import channels, sensor, experiment, coincidence
from ..calibration.reset import HALF


class Copies(unittest.TestCase):
    def test_any_input(self):
        for u in (F(0), F(3, 5), F(1)):
            for mode in ("full", "life", "hit", "mute"):
                for sense in (0, 1):
                    for row in sensor(mode, sense):
                        i, r = channels(row, sensor(mode, sense)[2], u, 1, F(0))
                        self.assertEqual(i, r)

    def test_one_bit(self):
        row = experiment("full", F(4, 5), 2, F(0))
        self.assertGreater(row["diagnosis"], row["binary"])
        self.assertGreater(row["binary"], HALF)
        self.assertEqual(row["fresh"], HALF)

    def test_shared(self):
        for u in (F(0), F(3, 5), F(1)):
            row = experiment("full", u, 3, F(1))
            self.assertEqual(row["diagnosis"], HALF)
            self.assertEqual(row["gain"], 0)

    def test_support(self):
        m = sensor("full", 0)[2]
        self.assertEqual(coincidence(m, F(0), 2), sum(x*x for x in m))
        self.assertEqual(coincidence(m, F(1), 5), 1)
