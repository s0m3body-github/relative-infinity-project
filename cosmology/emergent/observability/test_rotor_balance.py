"""Sampled translations are not generally symmetries of a nonlinear grid energy."""
import unittest
import numpy as np
from . import rotor, rotor_balance as rb


class Translation(unittest.TestCase):
    def test_signed_directional_derivative(self):
        n = 8
        m = rotor.Model(n,32,1,1/3,False)
        rng = np.random.default_rng(59)
        data = tuple(rng.normal(size=(2,32))+1j*rng.normal(size=(2,32)) for _ in range(2))
        y = data+tuple(rng.normal(size=32) for i in range(6))
        dy = m.rhs(y)
        spatial = tuple(m.ops.dx(a) for a in y)
        def shifted(step,vec):
            return m.totals(tuple(a+step*b for a,b in zip(y,vec)))
        h = 2.e-7
        rate = sum(rb.rates(m,y))
        self.assertGreater(abs(rate),1.e-3)
        for key,direction in (("P",dy),("H",spatial)):
            predicted = (shifted(h,direction)[key]-shifted(-h,direction)[key])/(2*h)
            self.assertAlmostEqual(predicted,rate,delta=2.e-6)

    def test_integrated_sign(self):
        a = np.zeros((33,3))
        a[:,0] = 2.
        a[:,2] = -3.
        times = np.arange(3)/8
        d = rb.ledger(a,1/128,3-times)
        self.assertLess(d["unexplained"],1.e-13)
        self.assertEqual(d["first"],.125)
        self.assertEqual(d["at_peak"]["observed"],-.25)
        self.assertAlmostEqual(d["at_peak"]["coupling"],-.75)

    def test_no_alias(self):
        t = 2*np.pi*np.arange(128)/128
        m = rotor.Model(64,len(t),1,1/3,False)
        y = (np.array([np.sin(t), np.cos(3*t)]),np.array([np.cos(2*t),np.sin(t)]),
             .1*np.cos(t),t*0,t*0,t*0,t*0,t*0)
        self.assertLess(max(abs(v) for v in rb.rates(m,y)),1.e-12)
