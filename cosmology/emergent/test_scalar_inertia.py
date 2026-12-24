"""Momentum is measured on the complete translating state."""
import unittest
from . import scalar_inertia as m


class Inertia(unittest.TestCase):
    def test_free(self):
        state = m.moving(.6,0.,128,48,.01)
        self.assertAlmostEqual(state["P"]/state["E"],.01,delta=1.e-9)
        self.assertAlmostEqual(state["Q"],2.4,places=9)
        self.assertEqual(state["scalar"],0.)

    def test_rest_pressure_and_boost(self):
        row = m.boost(.60,.5,128,48)
        self.assertLess(abs(row["inertia"]-row["analytic"]),2.e-8)
        self.assertGreater(row["scalar_inertia"],0.)
        self.assertLess(row["charge_error"],1.e-9)
        self.assertLess(row["parity"],1.e-10)

    def test_rest_orbit(self):
        a = m.moving(.60,.5,128,48,0.)
        self.assertAlmostEqual(a["E"],2.23816110123,delta=2.e-9)
        self.assertLess(abs(a["P"]),1.e-10)

    def test_incident(self):
        state,f = m.launch(.6,.00374,256,24,.0003)
        self.assertLess(abs(m.location(state,f)["full"]),.01)
        self.assertAlmostEqual(f.phi[len(f.phi)//2+24],.0003,places=10)
        self.assertLess(m.run(state,f,8)["8"]["full"],0.)
