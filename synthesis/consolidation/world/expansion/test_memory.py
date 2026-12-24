"""Cross-check strain, a dated optical reading and both heat reservoirs."""
from math import exp,expm1
import json
import unittest
from . import memory as m

H = m.b.r.H["local0"]


class Memory(unittest.TestCase):
    def test_receipt(self):
        for matter in m.MODELS.values():
            for warm in (False,True):
                z = m.simulate(H,matter,1e8,1e4,warm,24)
                packet = json.loads(json.dumps(m.evaluate(z),allow_nan=False))
                self.assertIs(packet["strong"]["budget"],True)

    def test_constant(self):
        for age,tau in ((1e5,1e9),(1e8,1e8),(4e9,1/365.25)):
            z = m.simulate(H,0.,age,tau,False,32)
            x = -H*tau*expm1(-age/tau)
            self.assertAlmostEqual(z["x"]/x,1.,places=11)
            self.assertAlmostEqual(z["rate"]/H,exp(-age/tau),places=11)
            self.assertLess(z["error"],1e-10)
            self.assertAlmostEqual(z["d"]*tau/x**2,1.,places=10)

    def test_warm(self):
        for age in (1e5,4e9):
            tau = 1.e4
            z = m.simulate(H,0.,age,tau,True,32)
            self.assertEqual(z["rate"],0.)
            self.assertEqual(z["optical"],0.)
            self.assertAlmostEqual(z["w"]/(age*tau*H**2),1.,places=11)
            self.assertAlmostEqual(z["d"]/(tau*H**2),1.,places=11)
            for u,flux in zip(m.DELAYS,z["heat"]):
                self.assertAlmostEqual(flux/z["d"],-expm1(-age/u),places=11)

    def test_clock(self):
        for sign in (-1,1):
            # A common frequency history disappears in each equal-date pair.
            response = m.project(lambda t:sign*H+0*t)
            self.assertAlmostEqual(response/H,sign,places=11)
        z = m.simulate(H,.3,4e9,1.,False,32)
        self.assertAlmostEqual(z["rate"]/(-.45*H**2),1.,places=8)
        self.assertAlmostEqual(z["optical"]/z["rate"],-1.,places=8)

    def test_history(self):
        for matter in (0.,.3,1.):
            a,g = m.history(H,matter,0.)
            self.assertAlmostEqual(float(a/H),1.,places=14)
            self.assertAlmostEqual(float(g/H**2),-1.5*matter,places=14)
        # Exact matter solution, including nonzero past slope.
        h,d = m.history(H,1.,-4e9)
        self.assertAlmostEqual(h/H,1/(1-6e9*H),places=13)
        self.assertAlmostEqual(d/h**2,-1.5,places=13)
