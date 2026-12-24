"""A signed centre shift needs resolved outgoing pulses and the same incoming record."""
import unittest
import numpy as np
from . import collision as c


class Collisions(unittest.TestCase):
    def test_reflection(self):
        x = c.m.grid(20,66)
        for d in (0.,1/3,1.):
            a = c.m.profile(x+18,.6,.4,d)
            b = c.m.profile(x-18,.6,-.4,d)
            np.testing.assert_allclose(a[::-1,::-1],b,atol=1.e-14)
            step = c.m.stepper(20,d)
            np.testing.assert_allclose(step(a)[::-1,::-1],step(b),atol=1.e-14)

    def test_shift_and_shape(self):
        x = c.m.grid(24,60)
        z = c.m.profile(x-25,.6,.4,0.)*np.exp(.71j)
        r = c.read(x,z,.6,.4,0.,1)
        self.assertAlmostEqual(r["peak"],25.,places=6)
        self.assertAlmostEqual(r["phase"],.71,places=6)
        self.assertGreater(r["shape"],.999999)

    def test_two_pulses(self):
        row = c.run("0","0.55","small/0","16",duration=72,distance=14)
        self.assertLess(row["charge"],1.e-9)
        self.assertLess(abs(row["momentum"]),1.e-8)
        self.assertLess(abs(row["right"]["peak"]+row["left"]["peak"]),1.e-9)
        self.assertGreater(row["right"]["shape"],.99)
        self.assertLess(row["trapped"],.01)
