from fractions import Fraction as F
import unittest

from .meter import split, free, counts, accuracy, live


class Meter(unittest.TestCase):
    def test_pair(self):
        for j in (2,4,6,7,8):
            for r in (7,8):
                self.assertEqual(free(1,j,r)["signed"],F(1,2))
                self.assertEqual(free(2,j,r)["signed"],(1+F(j*r,64)**2)/2)

    def test_masses(self):
        for j in (0,2,4,6,7,8):
            for i in range(13):
                self.assertEqual(sum(m for d,m in counts(j,i)),2*16**i)
                self.assertEqual(sum(m*live(j,d) for m,d in split(i,j,7)),128*live(j,i))
                self.assertEqual(accuracy(j,i,0),F(1,2))
