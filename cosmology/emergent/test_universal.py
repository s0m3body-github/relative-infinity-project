"""Universal charge dependence, continuity identities and a signed test gradient."""
from math import cos,log,sin,tan
import unittest
import numpy as np
from . import universal as u


class Universal(unittest.TestCase):
    def test_derivatives_and_composition(self):
        for a in u.ANGLES.values():
            for eta in u.ETAS.values():
                for x in (-.1,0.,.1):
                    f = u.frozen(a,x,eta)
                    left,right = [u.frozen(a,x+i*1.e-6,eta) for i in (-1,1)]
                    for name,slope in (("mass","weight"),("omega","clock")):
                        self.assertAlmostEqual((log(right[name])-log(left[name]))/2.e-6,f[slope],delta=1.e-8)
                    if eta==0:
                        self.assertAlmostEqual(f["clock"],1/(1+x))
                        self.assertAlmostEqual(f["weight"],f["clock"])
            self.assertAlmostEqual(u.frozen(a,0.,1.)["weight"],a/tan(a))
        self.assertAlmostEqual(u.frozen(.6,0.,1.)["clock"]-u.frozen(.85,0.,1.)["clock"],
                               .85*tan(.85)-.6*tan(.6))

    def test_linear_gradient_force(self):
        for eta in (0.,1.):
            for a in (.35,.6,.85):
                s = u.prepare(a,.0012,eta,24,"live")
                v = u.moments(s)
                expected = u.frozen(a,0.,eta)
                self.assertAlmostEqual(v["E"],expected["mass"],delta=2.e-7)
                self.assertAlmostEqual(-v["force"]/.0012,expected["mass"]*expected["weight"],delta=2.e-8)
                self.assertAlmostEqual(v["power"],0.)
                self.assertLess(v["force"],0.)

    def test_response_sign(self):
        for mode in ("fixed","passive","live"):
            x = u.shot(.6,.0012,0.,24,mode,4)
            self.assertLess(x["momentum"],0.)
            self.assertLess(x["X"],0.)
            self.assertLess(x["charge_error"],1.e-10)
            self.assertLess(abs(x["force_error"]),1.e-4)

    def test_zero_field_and_adverse_replay(self):
        out = u.history_check()
        self.assertEqual(len(out["early"]),14)
        self.assertEqual(len(out["reverse"]),13)
        self.assertEqual(out["missed"],["time_broad_gradient_0_weak"])
        self.assertLess(out["null"],1.e-6)
