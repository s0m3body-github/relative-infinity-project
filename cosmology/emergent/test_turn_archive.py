"""Synthetic conservative controls for the inverse time integral."""
import unittest
import numpy as np
from . import turn_archive as t


class Inversion(unittest.TestCase):
    def test_constant_force(self):
        for method in ("pchip","linear"):
            r = t.predict([(0.,20.),(.01,21.),(.02,24.),(.03,29.)],.015,method)
            self.assertAlmostEqual(r["peak"],22.25,10)
            self.assertAlmostEqual(r["time"],150.,10)

    def test_no_extrapolation(self):
        self.assertIsNone(t.predict([(0.,20.),(.01,21.)],.012))
        self.assertIsNone(t.predict([(0.,20.),(.01,21.),(.02,20.8)],.011))

    def test_integral_screen(self):
        mu,u,v=.25,.4,.02
        grid = np.linspace(0.,.03,151)
        points = [(q,20.-np.log1p(-(q/u)**2*np.exp(20*mu))/mu) for q in grid]
        result = t.predict(points,v)
        exact = t.turn_time(result["peak"]-20.,v,mu)
        self.assertAlmostEqual(result["time"]/exact,1.,delta=5.e-5)
        self.assertAlmostEqual(t.arrival(result["peak"]-20.,v,mu,0.),0.,9)

    def test_velocity_only(self):
        points = {k:dict(turn=[50.+k,20.+k*k/100.],eligible=True) for k in (5,10,15)}
        first = t.alternate(points,20)
        points[10]["turn"] = [900.,40.]
        second = t.alternate(points,20)
        for model in ("pchip","linear"):
            p,q = (z["tests"][0][model] for z in (first,second))
            self.assertEqual((p["peak"],p["time"]),(q["peak"],q["time"]))
            self.assertNotEqual(p["dr"],q["dr"])
            self.assertNotEqual(p["dt"],q["dt"])
        self.assertNotEqual(first["tests"][0]["actual"],second["tests"][0]["actual"])
