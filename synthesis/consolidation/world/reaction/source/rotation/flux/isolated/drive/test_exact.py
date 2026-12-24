"""Short-lag contrasts independent of the mechanical subtraction or a field meter."""
import unittest
from fractions import Fraction as F
import numpy as np
from . import exact as x


class Exact(unittest.TestCase):
    def test_root(self):
        a,b = x.bracket()
        self.assertTrue(0<a<b<F(1,24))
        self.assertLess(x.poly(b),0)
        self.assertGreater(x.poly(a),0)
        self.assertLess(b-a,F(1,2**120))
        self.assertEqual(x.multiply((0,1),(0,1)),(-x.C/x.A,-x.B/x.A))
        self.assertLess(abs(float(a)-x.s.c.ALPHA),1.e-15)

    def test_single_site(self):
        m = x.Moments(2)
        self.assertEqual(m.value((0,0,0)),1)
        self.assertEqual(m.value((2,1,0)),12)
        self.assertEqual(m.value((0,2,2)),36)

    def test_transforms(self):
        for size in (4,7,16):
            raw = x.calculate(size)
            for place in ("pair","four"):
                self.assertEqual(set(raw[place]),set(x.s.c.TIMES))
                for row in raw[place].values():
                    self.assertLess(row["error"],1.e-10)
                    self.assertTrue(all(v!=0 for v in row["sign"]))
                    self.assertEqual(row["sign"],np.sign(row["fourier"]).tolist())

    def test_endpoints(self):
        # The first acceleration is commanded before the first displacement.
        e = np.array([1.,1.])/np.sqrt(2.)
        for P in (np.array([[2.,5.],[-4.,2.]]),np.array([[8.,8.],[1.,1.]])):
            diff = []
            for sign in (1,-1):
                q = np.outer([0.,1.,0.,sign,0.,0.],e)
                a = np.roll(q,1,axis=0)-2*q+np.roll(q,-1,axis=0)
                f = a*np.array([9.,2.])+q*np.array([3.,7.])
                for j in (1,2):
                    f[j:] -= q[:-j]*P[j-1]
                diff.append(sum(q[:,0]*f[:,1]-q[:,1]*f[:,0]))
            self.assertAlmostEqual(diff[0]-diff[1],P[1,0]-P[1,1])
