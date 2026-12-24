"""Known limits before the pair search."""
import unittest
import numpy as np
from . import cancellation as p


class Matrix(unittest.TestCase):
    def test_constant_and_mode(self):
        g = p.Grid(384,128)
        k = 6*np.pi/384
        np.testing.assert_allclose(g.green@np.ones(len(g.x)),-1.,rtol=0.,atol=2.e-10)
        np.testing.assert_allclose(g.green@np.cos(k*g.x),-np.cos(k*g.x)/(1+(k/g.mu)**2),
                                   rtol=0.,atol=2.e-10)

    def test_unloaded(self):
        g = p.Grid(256,128)
        row = g.solve(p.BASE,0.)
        np.testing.assert_allclose(row.w,np.cos(p.BASE),rtol=0.,atol=1.e-10)
        self.assertAlmostEqual(row.energy,4*np.sin(p.BASE).sum(),places=9)
        self.assertLess(abs(row.contrast),1.e-10)

    def test_previous_measurements(self):
        g = p.Grid(128,144)
        row = g.solve(p.BASE,.5)
        self.assertAlmostEqual(row.contrast,9.323232723e-5,delta=2.e-10)
        self.assertAlmostEqual(p.gravity(g,p.BASE,.5),-.003252955513,delta=2.e-10)
        self.assertAlmostEqual(g.expansion(p.BASE)[0],2.846885419e-6,delta=2.e-10)

    def test_exchange(self):
        g = p.Grid(384,144)
        a,b = g.solve(p.BASE,.004),g.solve(p.BASE[::-1],.004)
        self.assertAlmostEqual(a.contrast,-b.contrast,delta=2.e-12)
        self.assertAlmostEqual(a.energy,b.energy,delta=2.e-11)
        self.assertLess(abs(g.solve((.6,.6),.5).contrast),1.e-11)
