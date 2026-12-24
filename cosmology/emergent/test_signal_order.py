"""Event comparisons are about endpoints, including for changing material rates."""
import unittest
import numpy as np
from . import signal_order as q


class Signals(unittest.TestCase):
    def setUp(self):
        self.t = np.arange(577.)
        self.x = self.t*0.
        self.s = np.arange(0.,250.,16.)

    def test_static(self):
        for laps in (1,2):
            r = q.order(self.t,self.x,self.x+36,self.t**2,self.s,laps)
            np.testing.assert_allclose(r["a"],self.s+72+96*laps)
            np.testing.assert_allclose(r["phase"],0.,atol=1.e-9)

    def test_mirror(self):
        for v in (.04,-.04):
            for laps in (1,2):
                y = 36+v*self.t
                a = q.order(self.t,self.x,y,self.t,self.s,laps)
                b = q.order(self.t,-self.x,-y,np.expm1(self.t/150),self.s,laps)
                np.testing.assert_allclose(a["dt"],-2*v*96*laps/(1-v))
                self.assertTrue(np.all(np.sign(b["phase"])==-np.sign(v)))

    def test_rigid(self):
        x = self.t*.05
        for laps in (1,2):
            r = q.order(self.t,x,x+36,self.t,self.s,laps)
            np.testing.assert_allclose(r["dt"],0.,atol=2.e-12)
        x = 1.e-5*self.t**2
        r = q.order(self.t,x,x+36,self.t,self.s,1)
        self.assertGreater(max(abs(r["dt"])),.01)

    def test_missing(self):
        with self.assertRaises(ArithmeticError):
            q.order(self.t,self.x,self.x+36,self.t,np.array([400.]),2)
        with self.assertRaises(ArithmeticError):
            q.order(self.t,self.x,self.x+36,-self.t,self.s,1)
        self.assertIsNone(q.changes(np.ones(3),np.ones(3))["beta"])
