from unittest import TestCase
from . import between as b
from flint import arb


class Between(TestCase):
    def test_constant(self):
        for start in range(3):
            self.assertTrue(b.envelope([arb(1)]*4,start,arb(0))<arb("1.000000001"))
            self.assertTrue(b.envelope([arb(-1)]*4,start,arb(0))>arb(".999999999"))

    def test_interior_peak(self):
        peak = b.envelope([arb(0),arb(1),arb(1),arb(0)],1,arb(0))
        self.assertTrue(peak>=arb("1.124999"))
        self.assertTrue(peak<arb("1.125001"))

    def test_moments(self):
        self.assertTrue(b.quantum(36)<3000)
        self.assertTrue(b.quantum(19)>0)
