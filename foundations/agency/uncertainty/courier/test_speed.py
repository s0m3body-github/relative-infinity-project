from fractions import Fraction as F
import unittest
import numpy as np
from . import speed as s, ballistic as b


class Cover(unittest.TestCase):
    def test_sweep(self):
        for order in s.orders():
            table = s.sweeps(order)
            self.assertEqual(len(table),s.M)
            self.assertTrue(np.array_equal(s.identity(),s.gate_seq(order)[table[-1]]))

    def test_unrolled(self):
        for v in (0,-2,-12,6,9,13):
            for l,r in b.cells(v):
                x = (l+r)/2
                sector = s.sector(v,x)
                self.assertTrue(np.array_equal(sector[0],s.direct(v,x)))
                self.assertTrue(np.array_equal(sector[1],s.direct(v+(s.L if v>5 else -s.L),x)))

    def test_mixed(self):
        self.assertTrue(s.witness(4,F(151,224),"+I")["both"])
        self.assertFalse(s.witness(4,F(151,224),"+I")["copy"])
