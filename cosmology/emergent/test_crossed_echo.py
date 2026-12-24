"""Falsification cases for the two final events and branch choice."""
import unittest
import numpy as np
from . import crossed_echo as c


class Echo(unittest.TestCase):
    def setUp(self):
        self.t = np.arange(0.,300.,.125)
        self.x = 2*np.sin(self.t/7)
        self.clock = self.t+self.t**3/1.e4

    def read(self,y,x=None):
        return c.sequence(self.t,self.x if x is None else x,y,self.clock,0.,96.)

    def test_acceleration(self):
        for x in (self.x,0*self.x):
            v = self.read(20+0*self.t,x)
            self.assertAlmostEqual(v["dv"],0.,10)
            self.assertAlmostEqual(v["cycles"],0.,10)

    def test_drift(self):
        for w in (-.05,.05):
            for x in (self.x,0*self.x):
                r = self.read(14+w*self.t,x)
                self.assertAlmostEqual(r["dv"],-192*w/(1-w),10)
                self.assertLess(w*r["cycles"],0.)
                self.assertLess(w*r["relabel"],0.)

    def test_reversal(self):
        r = self.read(20+.001*((self.t-68)**2-48**2))
        self.assertAlmostEqual(r["dv"],0.,10)

    def test_wrong_image(self):
        with self.assertRaisesRegex(ArithmeticError,"branch"):
            self.read(4-self.t*.1)

    def test_rigid_drift(self):
        r = self.read(10+.05*self.t,.05*self.t)
        self.assertLess(r["dv"],-9.)

    def test_recalibration(self):
        with self.assertRaisesRegex(ArithmeticError,"clock"):
            c.sequence(self.t,self.x,10+self.t*.02,-self.clock,0.,96.)
