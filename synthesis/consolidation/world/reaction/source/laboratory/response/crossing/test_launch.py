"""Inputs to the launch reconstruction must not contain any phase reading."""
import unittest
import numpy as np
from . import launch as l, common as c


class Launch(unittest.TestCase):
    def test_integer_recovery(self):
        for kind in ("release","ramp","blue"):
            model = l.lattice(kind)
            x = np.array([-17,-13,-6,0,4,7])
            h = .07+l.rise(x,1.336,model)
            fit = l.fit(h,model)
            self.assertEqual(fit["index"],x.tolist())
            self.assertAlmostEqual(fit["time"],1.336)
            self.assertLess(fit["max"],1.e-12)
            q = l.fit(h[:5],model)
            self.assertAlmostEqual(q["time"],1.336)
            self.assertEqual(q["index"],x[:5].tolist())

    def test_release(self):
        v,g = c.p.RECOIL,c.p.GRAVITY
        x = np.array([-17,-13,-6,0,4,7])
        t = 2200*v/(80*g)
        u = t+2*x*v/(80*g)
        peak = 79*g*u*u/2+(79*g*u+54*v)**2/(2*g)
        delta = l.rise(x,79*t+54*v/g,l.lattice("ramp"))
        np.testing.assert_allclose(delta,peak-peak[3],atol=2.e-14)

    def test_inverse(self):
        t = c.p.T+c.p.APEX_DELAY-26*c.p.RECOIL/c.p.GRAVITY+.38082
        np.testing.assert_allclose(l.delay(np.full(6,t),0,0),c.p.APEX_DELAY,atol=1.e-13)
        self.assertAlmostEqual(l.distance("flight",0,0),.38041*110*c.p.RECOIL)
        self.assertAlmostEqual(l.distance("rounded",.002,0),.24+.002*27*56*c.p.RECOIL)
        self.assertAlmostEqual(l.distance("flight",0,.01)-l.distance("flight",0,0),
                               .02*c.p.RECOIL)

    def test_frozen(self):
        a,b = l.paths(np.full(6,c.p.APEX_DELAY),0,.24,72)
        np.testing.assert_allclose(a,c.BASE,atol=2.e-9)
        self.assertAlmostEqual(b,52*c.p.RECOIL*c.p.T)
        np.testing.assert_allclose(c.score(a)["pull"][21],2.341245819,atol=1.e-7)
        self.assertEqual(c.score(a)["miss"],[17,19,21])
