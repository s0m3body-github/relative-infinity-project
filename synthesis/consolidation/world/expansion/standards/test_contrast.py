"""An acoustic counterexample without a fixed absolute scale."""
import unittest
from . import contrast as c, standards as s


class Contrast(unittest.TestCase):
    def test_extreme_matter_densities(self):
        for p in (0.,.01,.1,1.):
            for q in (0.,-p):
                span = c.support(p+q)
                for m in (0.,.1,.3,.7,1.):
                    x = s.radial(c.HI.z,m,p,q)/s.radial(c.LO.z,m,p,q)
                    self.assertLessEqual(span[0]-1.e-14,x)
                    self.assertLessEqual(x,span[1]+1.e-14)
                    if m in (0.,1.):
                        self.assertAlmostEqual(x,span[1-int(m)])

    def test_correlated_contrast(self):
        a,b = c.statistic(2.,3.,5.,4.,.25,1.)
        self.assertAlmostEqual(a,-1.)
        self.assertAlmostEqual(b*b,16.)
        self.assertEqual(c.support(0.),c.support(1.-1.))

    def test_inverted_measurement(self):
        low,high = c.band(1.96)
        self.assertLess(low,c.HI.value/c.LO.value)
        self.assertGreater(high,c.HI.value/c.LO.value)
        for k,r in zip((-1,1),(low,high)):
            a,b = c.measure(r)
            self.assertAlmostEqual(a/b,-k*1.96)
        self.assertEqual(c.screen(0.)["min_squared"],0.)
        self.assertGreater(c.screen(1.)["min_squared"],s.records.THRESHOLD)
