from fractions import Fraction as F
import unittest

from . import order as o


class Compression(unittest.TestCase):
    def test_including_boundary(self):
        rows = [o.regions(k,5) for k in range(8)]
        for t,expected in ((F(0),3),(F(905,7497),3),(F(1,8),4),(F(1,2),4),(F(1),3)):
            _,pre,post = o.costs(rows,t)
            self.assertEqual(pre,4)
            self.assertEqual(post,[expected,expected])

    def test_regions(self):
        for k in range(8):
            row = o.regions(k,5)
            self.assertEqual(row,o.regions(k,6))
            self.assertEqual(sum(len(seq) for _,_,seq in row),327)
