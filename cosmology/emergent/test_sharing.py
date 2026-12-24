"""Independent pinned-clock and pressure tests."""
import unittest
from . import sharing as p


class Sharing(unittest.TestCase):
    def test_force_on_both_patches(self):
        # The first run used the scalar bilinear for the cubic term. It gave
        # an apparently good frequency contrast but 13.79% stress mismatch.
        q = p.trial("XY_strong_half_8_base")
        for support in q["force"]:
            self.assertLess(abs(support/q["stress"]-1),2.e-6)

    def test_limits(self):
        a = p.angles("XY")
        x,c = p.point(a,.15,0.)
        self.assertAlmostEqual(c[0],c[1],places=13)
        self.assertAlmostEqual(c[0],.768949,delta=1.e-6)
        _,c = p.point(a,.15,p.np.log(2.))
        self.assertAlmostEqual(c[0]-c[1],.047233,delta=2.e-6)
        self.assertAlmostEqual(float((x[1]-x[0])/(1+sum(x))),.098015,delta=2.e-6)

    def test_same(self):
        q = p.trial("XX_strong_half_16_base")
        self.assertAlmostEqual(q["contrast"],0.,delta=5.e-9)
        self.assertLess(q["stress_error"],2.e-6)

    def test_supported(self):
        a = p.angles("XY")
        sol = p.held(a,.15,p.np.log(2.),16,48,1.e-7,0.)
        self.assertLess(float(max(abs(sol.y[5::6,-1]))),1.e-9)
        self.assertTrue(p.np.all(sol.p.reshape(2,3)[:,1]>0.))
