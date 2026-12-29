from math import cos,pi,sqrt
from unittest import TestCase
from .walk import block, full, device


class Ordered(TestCase):
    def test_one(self):
        v = block(1,"ideal")
        self.assertAlmostEqual(v["joint"],.5)
        self.assertAlmostEqual(v["extreme"],0.)

    def test_split(self):
        for n in range(1,9):
            for b in range((n+1)//2):
                v = device(n,b,"ideal")
                self.assertAlmostEqual(v["worst"],0.)
                exact = full(n,b,"ideal")
                self.assertAlmostEqual(exact["worst"],0.)
                self.assertAlmostEqual(exact["joint"],v["joint"])
                self.assertAlmostEqual(exact["local"],v["local"])

    def test_errors(self):
        for mode in ("tilt","reverse","phase","stagger","forget"):
            v = device(9,3,mode)
            self.assertAlmostEqual(v["worst"],full(9,3,mode)["worst"])
        self.assertGreater(device(9,3,"forget")["worst"],.8)
        self.assertGreater(device(15,6,"stagger")["worst"],device(15,6,"tilt")["worst"])

    def test_commuting(self):
        v = device(8,1,"ideal")
        self.assertLess(v["joint"],.025)
        self.assertAlmostEqual(v["joint"],cos(pi/8)**4/32)
