"""Bounds on the complex fringe and geometric controls."""
from math import pi, sqrt
import unittest
import numpy as np
from . import smooth as s


class OpticalTest(unittest.TestCase):
    def test_constant_phase_cannot_dilute(self):
        y = np.linspace(-1.,1.,1000)
        baseline = (.5+.5*y)*np.exp(2j*y)
        for u in (y*0+13., y*3.+4., y*y):
            a = abs(baseline.mean())
            b = abs((baseline*np.exp(-.18j*u)).mean())
            self.assertLessEqual(abs(a-b),.18*u.std()+1.e-14)
        self.assertAlmostEqual(s.required(1.)["positive"]["value"],
            max(s.CMIN*max(0.,1-f-2*e)/x for x,f,e in s.DATA if x>0))

    def test_closed_trajectory(self):
        for d in s.SPACING:
            a = s.arms(d)
            self.assertEqual(len(a),59)
            self.assertAlmostEqual(sum(x[2] for x in a),58*pi,places=11)
            self.assertAlmostEqual(a[-1][0],a[-1][1])
            self.assertAlmostEqual(a[29][0],-a[29][1])
            self.assertGreater(a[29][0]-a[29][1],.16)
            self.assertLess(a[29][0]-a[29][1],.19)

    def test_gaussian_derivatives(self):
        x,z = np.meshgrid(np.linspace(-.08,.08,51),np.linspace(-2,2,47)*s.ZR)
        delta = 1.e-5
        for t in (0.,.0005,.005):
            g,h = s.constants(t)
            def slope(x):
                return (s.intensity(x,0.,z+delta,t)-s.intensity(x,0.,z-delta,t))/(2*delta)
            u = x+t*z
            self.assertLessEqual(abs(slope(u)).max(),g)
            self.assertLessEqual(abs(slope(u+delta)-slope(u-delta)).max()/(2*delta),h)

    def test_population_bound(self):
        for t in (0,.5,2,5):
            out = s.example(1000,t,5,1,10)
            self.assertLess(out["sd"],s.cap(1000,t,1)["limit"])
            self.assertAlmostEqual(out["pred"][1],1.)
            self.assertEqual(len(out["pulls"]),6)
