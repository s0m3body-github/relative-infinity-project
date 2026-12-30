import unittest
from . import receiver as m
from math import pi


class Receiver(unittest.TestCase):
    def test_blind(self):
        for phi in (.1,.8):
            z=m.metrics(1.12,.79,phi,2*pi,256)
            for x in z:
                self.assertLess(x["distance"],1e-12)
                self.assertLess(x["information"],1e-20)

    def test_finer(self):
        for row in m.DATA:
            x,y=m.metrics(1.12,.79,row["phase"],row["gamma"],128)
            self.assertLess(x["information"],y["information"])
            self.assertLess(x["distance"],y["distance"])
            self.assertLess(y["distance"],1.)

    def test_order(self):
        q=m.grid(1.12,.79,pi/4,64)
        self.assertGreater(m.posterior(q,900)[0],m.posterior(q,1400)[0])
