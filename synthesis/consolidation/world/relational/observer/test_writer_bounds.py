from unittest import TestCase
from math import sqrt
from . import writer_bounds as c
from . import isolation_bounds as flight


class Bounds(TestCase):
    def test_decisions(self):
        for d in (0.,.2,.35,.4,.414):
            low,high = c.action(int(d*c.U),int(d*c.U),512)
            z = flight.overlap(d,1/3)*c.U
            self.assertLessEqual(low,z)
            self.assertGreaterEqual(high,z)

    def test_phase_fold(self):
        for n in (0,1,7,9,10,17,26,1756,8192):
            lo,hi = c.position(*c.fold(*c.phase(n,"irr")))
            d = c.U*flight.lag(n,1/sqrt(2))
            self.assertLessEqual(lo-1.e6,d)
            self.assertGreaterEqual(hi+1.e6,d)
        self.assertEqual(c.fold(-c.U,c.U),(0,c.U))
        self.assertEqual(c.fold(179*c.U,181*c.U),(179*c.U,180*c.U))

    def test_reconstruct(self):
        self.assertEqual(c.grid([0,1,2],"1")["word"],"100")
        self.assertEqual(c.calibration(108)["status"],"ambiguous")

    def test_rotation_domain(self):
        with self.assertRaises(ValueError):
            c.action(0,c.U,16)
