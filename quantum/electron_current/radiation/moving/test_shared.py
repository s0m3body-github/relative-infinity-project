"""The rule for moving matter must face velocity and spectroscopy constraints together."""
import unittest
from math import sqrt
import numpy as np
from . import shared as s


class SharedTest(unittest.TestCase):
    def test_speeds(self):
        for c in (0.,1/6):
            for d in (1,3):
                self.assertFalse(s.state(380000.,1.,d,c,.709)["ready"])
                v = s.state(380000.,2**-28,d,c,.709)
                self.assertTrue(v["ready"])
                self.assertAlmostEqual(v["speed"],.709,delta=2.e-13)
                self.assertGreater(v["G"],1/sqrt(1-.709**2))

    def test_no_decay_and_convex_control(self):
        for i in range(3):
            r = s.triangle(i)
            self.assertEqual(r["collinear"]<0,i==2)

    def test_finite_differences(self):
        p = np.array([4.,-.9,.2])
        step = np.array([1.,2.,3.])
        for c in (0.,1/6):
            for h in (.2,.01):
                diff = s.change(p,step,h,c)
                K = s.current.symbol
                exact = np.sum(K(p+step,h,c)[0]**2-K(p,h,c)[0]**2)
                self.assertAlmostEqual(diff,exact,delta=3.e-13)

    def test_common_limit(self):
        for i in (0,1):
            for c in (0.,1/6):
                a = s.ion(i,380000.,2**-28,1,c)
                self.assertTrue(a["primary"]["pass"])
                self.assertAlmostEqual(a["rate"],a["soft"],delta=1.e-8)
                self.assertTrue(s.lithium(12800.,2**-28,1,c)["decision"]["pass"])
