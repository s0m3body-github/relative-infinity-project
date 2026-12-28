from math import pi
import unittest
import numpy as np
from .coupling import run_chain, paths


class Coupling(unittest.TestCase):
    def test_constant_speed_independent(self):
        for v in (.3,-.3,0):
            t=np.arange(0,265,1/16)
            x,a=v*t,.83*t
            z=run_chain(x,a,56,2.,16,"B","both",0.)
            self.assertAlmostEqual(z["late"]["mean"],.83*4*v/(1-v*v),places=9)
            self.assertAlmostEqual(z["late"]["slice"],0.)
            self.assertGreater(z["late"]["minimum_return"],0.)

    def test_whole_turn(self):
        x,a=paths(56,0)
        u=run_chain(x,a,56,2.,16,"E","out",2*pi)
        self.assertAlmostEqual(u["late"]["mean"],2*pi,places=9)
        self.assertAlmostEqual(u["late"]["wrapped"],0.,places=9)

    def test_retarded(self):
        x,a=paths(56,0)
        r=run_chain(x,a,56,2.,16,"E","out",.4)
        self.assertLess(r["late"]["rms"],.0001)
        self.assertGreater(r["first_delay"],1.)
