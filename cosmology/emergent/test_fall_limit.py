"""Source reversal and the zero-load finite-size prediction."""
import unittest
from . import fall_limit as q


class Floor(unittest.TestCase):
    def test_isolated(self):
        for L in (32,64,128):
            for tag in "XY":
                v = q.passive(tag,L)
                self.assertGreater(v["R"],1.)
                self.assertGreater(v["moment"],0.)
                self.assertLess(abs(v["R"]-v["series"]),.0002)
                self.assertAlmostEqual(v["M"],v["E"],delta=1.e-7)

    def test_gradient(self):
        for tag,k in (("micro",1.e-5),("nano",1.e-6)):
            p,x,z,h,v,m = q.f.prepare("X",tag,32,6,8,1)
            self.assertAlmostEqual(p.kappa,k/32,delta=1.e-16)
            self.assertGreater(q.f.observe(p,x,z,h,v,8,192)["force"],0.)

    def test_eta(self):
        self.assertAlmostEqual(q.eta(3.,1.),1.)
        self.assertAlmostEqual(q.eta(-1.,-3.),-1.)
        self.assertIsNone(q.eta(0.,0.))
