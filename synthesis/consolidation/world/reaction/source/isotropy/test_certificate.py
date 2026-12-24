"""Cross-check every polynomial on independent choices and reconstruct the cover."""
from fractions import Fraction as F
import unittest
import numpy as np
from . import certificate as k, survey as a


class Cover(unittest.TestCase):
    def test_quadratics(self):
        for v in ((1,F(1,8),F(1,96),0),(1,F(3,40),F(1,100),F(-1,30)),
                  (1,F(5,8),F(-1,8),F(5,4))):
            spatial = k.compose(v)
            val = k.values(v)
            for key in k.KEYS:
                self.assertEqual(val[key],spatial.get(key,0))
            self.assertEqual(val["angle"],sum(c*F(x**4-3*x*x*y*y,6*(x*x+y*y+z*z))
                            for (x,y,z),c in spatial.items() if (x,y,z)!=(0,0,0)))
            b,d,y = map(float,v[1:])
            np.testing.assert_allclose([float(val[r]) for r in k.KEYS],a.bonds(a.rule(b,d,y)),
                                       atol=1.e-10,rtol=1.e-10)

    def test_corners(self):
        v = (1,F(7,80),F(1,120),F(-1,80))
        spatial = k.compose(v)
        for j in (1,2,3):
            _,b,d,y = v
            t = F(149,120)-6*j*b+16*j*j*d+(8-F(120*j,11))*y
            self.assertEqual(4*j*t*t,-sum(c*(-1)**(sum(r[:j])%2) for r,c in spatial.items()))

    def test_bound(self):
        for tag,poly in k.FORMS:
            m = (320,40,-9,-24)
            r = (0,15,12,40)
            lo,hi = k.interval(poly,m,r)
            for x in k.vertices(m,r):
                v = k.interval(poly,x,(0,0,0,0))
                self.assertTrue(lo<=v[0]==v[1]<=hi)
