from fractions import Fraction as F
import unittest
from .coins import solve, residue


class Coins(unittest.TestCase):
    def test_silence(self):
        for n in range(1,97):
            self.assertEqual(residue(n,0), [])
            self.assertEqual(residue(n,1), [])
        for n in (1,2):
            for bits in (0,1):
                self.assertIsNone(solve(n,True,bits,True))

    def test_eight(self):
        for size in range(8):
            row = solve(1,False,size,True)
            self.assertTrue(row is None or row["d"] <= 0)
        self.assertEqual(solve(1,False,8,True)["d"], F(1,64))
