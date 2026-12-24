import unittest
from fractions import Fraction as F

import numpy as np
from . import sensor as d
from . import optical as o


class Accuracy(unittest.TestCase):
    def test_quartic_direction_bound(self):
        angles = np.arange(16384)*np.pi/8192
        for h in (F(1,32),F(1,10),F(1,7)):
            for bits in (16,20,28,0):
                z, ok = d.direction(angles,float(h),bits)
                self.assertTrue(ok.all())
                u = o.quartic(d.I(h),bits)
                self.assertLess(float(np.max(z.imag**2)),float(u.high))
                self.assertLess(u.high,d.error2(d.I(h),bits).high)

    def test_edge_is_unresolved(self):
        self.assertEqual(o.status(d.I(1,2),1,2),"pass")
        self.assertEqual(o.status(d.I(1,2),2,3),"edge")
        self.assertEqual(o.status(d.I(1,2),3,4),"miss")
        self.assertEqual(o.status(d.I(1,2),0,F(3,2)),"edge")
