from unittest import TestCase
from fractions import Fraction as F
from . import reference as r


class Reference(TestCase):
    def test_small_shift(self):
        for n,mode in ((2,"any"),(4,"sum")):
            self.assertLess(r.spectrum(n,mode,F(1,10000)),1e-9)

    def test_solo(self):
        for a in (F(1,8),F(1),F(3)):
            d,p = r.pair(1,"sum",a)
            self.assertEqual((p-F(1,2))**2,d*(1-d))
            self.assertEqual((d,p),r.pair(1,"any",a))

    def test_seven(self):
        lo,hi = r.threshold(7,"sum")
        self.assertLess(lo[1],F(1,100))
        self.assertGreaterEqual(hi[1],F(1,100))
        self.assertLess(hi[0]-lo[0],F(1,10**18))

    def test_shared_preparation(self):
        trial = r.realize(7,"sum",F(1,50))
        self.assertLess(trial["error"],1e-10)
        self.assertGreater(trial["p"],trial["independent"])
