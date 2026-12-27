import unittest
from math import pi, sqrt, sin
from . import local as m


class Repair(unittest.TestCase):
    def test_equal_rails(self):
        for t in (0.,.2,-.2,pi/4,pi/2):
            c = m.analyse([t]*7)
            self.assertAlmostEqual(c["distance"],3*sqrt(7)/8*sin(2*t)**2)
            self.assertAlmostEqual(c["tv"],0)

    def test_address(self):
        row = m.analyse([pi,pi/2]+[0]*5)
        self.assertAlmostEqual(row["distance"],1.)
        self.assertAlmostEqual(row["ell"][0],0.)
        self.assertAlmostEqual(row["bits"][1],1.)
        self.assertAlmostEqual(row["bits"][0],0.)
        self.assertAlmostEqual(row["bits"][2],0.)

    def test_one(self):
        self.assertAlmostEqual(m.analyse([.7]+[0]*6)["distance"],0.)
