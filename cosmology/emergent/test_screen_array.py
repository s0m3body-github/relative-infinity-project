"""Reduced positive load problem and forces of the extended patches."""
import unittest
import numpy as np
from . import screen_array as q


class Array(unittest.TestCase):
    def test_collocated(self):
        z = np.linspace(.1,.4,6)
        x,c = q.matrix(z,np.zeros(6))
        np.testing.assert_allclose(c,1/(1+x.sum()),rtol=1.e-12)
        np.testing.assert_allclose(x/z,np.exp(-x.sum()))

    def test_differentiation(self):
        z = np.array([.06,.12,.23,.29])
        for length in (None,9.):
            p = np.array([0.,1.,1.5,4.])
            x,c = q.matrix(z,p,length)
            def log_load(h):
                return np.log(q.matrix(z*np.exp(h),p,length)[0])
            np.testing.assert_allclose(c,(log_load(1.e-5)-log_load(-1.e-5))/2.e-5,atol=1.e-9)

    def test_centre(self):
        for d in (.001,.1,1.,10.):
            x,c = q.matrix(np.ones(3)*.2,np.arange(3)*d)
            self.assertLess(x[1],x[0])
            self.assertGreater(x[1],-np.expm1(-d)*x[0])
            self.assertLess(c[1],c[0])
            self.assertAlmostEqual(c[0],c[2])

    def test_held(self):
        v = q.trial("XXX_strong_half_64_base")
        self.assertGreater(v["contrast"],0.)
        self.assertLess(v["stress"],1.e-5)
        self.assertLess(v["mirror"],1.e-8)
