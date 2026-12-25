"""The orientation of the square and impulse signs matter."""
import unittest
import numpy as np
from . import contour as c


class Boundary(unittest.TestCase):
    def test_area(self):
        x,y,w = c.boundary(12)
        self.assertAlmostEqual(c.integral(x,y,w),4*c.W**2,places=12)
        self.assertAlmostEqual(c.integral(y,x,w),-4*c.W**2,places=12)
        self.assertAlmostEqual(c.integral(x,x*x,w),0.,places=12)

    def test_profile(self):
        for j in range(2):
            q,w = np.polynomial.legendre.leggauss(8)
            S = np.array([c.profile(j,(q+1)/2+i) for i in range(4)])
            self.assertAlmostEqual(float(np.sum(S[:,0]*w)/64),[1/42,11/168][j])
            self.assertAlmostEqual(float(np.sum(S[:,1]*w)/64),0.)

    def test_rest(self):
        x = np.zeros(2)
        q,v,p,t = c.back(x,x,x+8.,8.,1)
        np.testing.assert_allclose(t,42.25)
        np.testing.assert_allclose(p,8.)
        np.testing.assert_allclose(q,0.)
