"""Preserve the linear control and both angular moment conditions."""
import unittest
import numpy as np
from . import survey as a


class Geometry(unittest.TestCase):
    def test_linear(self):
        v = a.old()
        stencil = a.links.stencil(a.c.ALPHA)
        for k,r in zip(a.KEYS,a.bonds(v)):
            self.assertAlmostEqual(r,float(stencil.get(tuple(k),0.)),places=13)
        self.assertAlmostEqual(a.angular(v),0.,places=13)

    def test_low_frequency(self):
        for y in (0.,-.012,.016):
            b,d = .08,.003
            v = a.rule(b,d,y)
            z = np.array([4.,9.,16.])/29
            x = .02
            p = 4*np.sin(x*np.sqrt(z)/2)**2
            g = p*np.array([a.factors(np.roll(p,-j))@v for j in range(3)])**2
            target = (b*b+2*d-5*y*sum(z*z)/11-10*y*z/11+y*z*z)
            np.testing.assert_allclose(g/(z*x*x),1-2*b*x*x+target*x**4,atol=x**6*.1,rtol=0.)

    def test_geometry(self):
        for v in (a.old(),a.rule(.073,.004,.003)):
            r = a.bonds(v)
            x,y,z = a.KEYS.T
            w = a.MULT*r*(x*x+y*y+z*z)/6
            self.assertAlmostEqual(sum(w),1.,places=11)
            self.assertAlmostEqual(sum(w*(x*x+y*y+z*z)),40*v[1],places=10)
            # A row represents all permutations, including the transverse axes.
            moment = (x**4+y**4+z**4)/3-(x*y)**2-(y*z)**2-(z*x)**2
            self.assertAlmostEqual(sum(a.MULT*r*moment),0.,places=10)

    def test_root(self):
        for b in (.04,.06,.10):
            for d in a.roots(np.array([b]),0.):
                if np.isfinite(d[0]):
                    self.assertLess(abs(a.angular(a.rule(b,d[0],0.))),1.e-10)
