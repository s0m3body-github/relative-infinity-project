from unittest import TestCase
from math import cos,pi,comb,sin
from .meter import pointer,score,physical,counts,binary


class Counts(TestCase):
    def test_return_floor_at_long_horizons(self):
        # Multiplying a rounded 1 - edge by 1024 failed cross-host replay.
        n,b = 2048,512
        self.assertAlmostEqual(score(n,pointer(b,"flat"))["floor"],1/1025,delta=1e-14)
        exact = 1-n*sin(pi/(4*b+4))**2
        self.assertAlmostEqual(score(n,pointer(b))["floor"],exact,delta=1e-14)
        self.assertEqual(score(0,pointer(0))["joint"],1.)

    def test_accuracy(self):
        for n in (3,6,9,24):
            for b in (0,1,2):
                out = score(n,pointer(b))
                self.assertAlmostEqual(out["edge"],cos(pi/(2*b+2)))
                if n>2*b:
                    self.assertAlmostEqual(out["cat"],.5)
            self.assertAlmostEqual(score(n,pointer(0))["joint"],comb(2*n,n)/4**n)

    def test_comparison(self):
        for n in range(1,5):
            for shape in ("sine","flat","alternating"):
                out = physical(n,1,shape)
                self.assertLess(out["error"],1e-12)

    def test_lost_phase(self):
        for b in (1,2,5):
            s = score(12,pointer(b))
            z = score(12,pointer(b,"alternating"))
            self.assertAlmostEqual(s["edge"],-z["edge"])
            self.assertGreater(s["joint"],z["joint"])

    def test_same_capacity(self):
        for n in (3,5,7,9):
            majority,parity = binary(n)
            self.assertEqual(majority["joint"],parity["joint"])
            self.assertGreater(majority["edge"],parity["edge"])
