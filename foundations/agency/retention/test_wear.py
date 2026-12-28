from fractions import Fraction as F
import unittest

from . import loan
from .wear_study import solve, score


class Envelope(unittest.TestCase):
    def test_grid(self):
        for z in (F(0),F(905,7497),F(1,4),F(1,2),F(1)):
            data = solve(z)
            self.assertEqual(data["flags"],[])
            for i in range(17):
                p = F(i,32)
                self.assertEqual(score(data["pieces"],p),loan.optimize(z,p)["score"])

    def test_cutoff(self):
        self.assertEqual(solve(F(1,2))["cutoff"],0)
        aligned = solve(F(0))
        self.assertGreater(aligned["cutoff"],0)
        self.assertLessEqual(aligned["cutoff"],F(1,4))
        self.assertEqual(aligned["cutoff"],solve(F(1))["cutoff"])
