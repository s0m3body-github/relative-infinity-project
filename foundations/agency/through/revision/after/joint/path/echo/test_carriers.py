import unittest
from . import carriers as m


class Carriers(unittest.TestCase):
    def test_program(self):
        for n in (1,2,3):
            z=m.identify(n)
            self.assertAlmostEqual(z["success"],(n+1)/4)
            self.assertLess(z["remainder"],1e-10)
            self.assertAlmostEqual(z["contrast"],1. if n==3 else n/(n+1))
        self.assertAlmostEqual(m.identify(3)["contrast"],1.)

    def test_bit(self):
        for v in (0.,.5,1.):
            p=m.bit(v)
            self.assertAlmostEqual(m.gain(p),(1+v)/2)
        self.assertLess(m.distance(.8218,m.bit(1.)),1e-10)

    def test_extra(self):
        z=m.compare(.8)
        self.assertGreater(z["two"],.001)
        self.assertLess(z["three"],1e-10)
        self.assertLess(z["bit"],1e-10)
