from fractions import Fraction as F
import unittest

from . import loan
from .interleave import channels, search, replay


class Switching(unittest.TestCase):
    def test_count(self):
        for t in (1,2,3):
            data = channels(t,16)
            self.assertEqual(sum(row[0] for row in data.values()),9*15**(t-1))
            for matrix in data:
                self.assertEqual([sum(c) for c in zip(*matrix)],[16**t]*4)

    def test_single(self):
        for z in (F(0),F(1,8),F(1,2)):
            best = search(z,1,16)
            self.assertEqual(best["score"],loan.optimize(z,F(1,16))["score"])
            self.assertEqual(replay(best,z,16,6)["score"],best["score"])

    def test_erasure(self):
        for z in (F(0),F(1,4)):
            self.assertEqual(search(z,3,2)["score"],loan.optimize(z,kind="reserve")["score"])
