"""Independent finite-range response formula and chronological checks."""
import unittest
import numpy as np
from . import ring_check as c


class Check(unittest.TestCase):
    def test_strict_order(self):
        for L in (2.,32.,64.,128.):
            a = np.linspace(.35,1.56,100)
            self.assertTrue(np.all(np.diff(c.response(a,L))<0.))

    def test_limit(self):
        with self.assertRaises(ValueError):
            c.response(.01,2.)
        for k in c.m.ANGLES.values():
            self.assertAlmostEqual((c.response(k,1000)-1)*1.e6,c.m.bare(k)[0],delta=2.e-5)

    def test_analytic(self):
        result = c.form_check()
        self.assertLess(result["ratio"],1.e-8)
        self.assertLess(result["clock"],1.e-8)

    def test_speed(self):
        t = np.arange(600.)/4
        a = np.exp(-.6j*t)
        p = c.inspect(t,0*t,.01*t+10,a,a,96)
        self.assertEqual(p["reason"],"horizon")
        q = c.inspect(t,0*t,1.01*t+10,a,a,96)
        self.assertEqual(q["reason"],"speed")
        self.assertEqual(q["first"],.25)
