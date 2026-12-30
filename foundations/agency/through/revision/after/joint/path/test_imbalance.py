import unittest
from . import imbalance as m


class Imbalance(unittest.TestCase):
    def test_signed_sum(self):
        for name,path,k in m.entries():
            z=m.products(path,k,m.ZERO)
            v=m.model(path,True)[k]
            self.assertAlmostEqual(sum(z),v if k=="S" else 1-v)

    def test_baseline(self):
        for fixed in (True,False):
            a=m.s.audit(m.s.ZERO,2.,fixed)
            self.assertAlmostEqual(m.check(1.,fixed,m.ZERO)["margin"],a["margin"])

    def test_gain(self):
        self.assertAlmostEqual(m.change(-.3,1.),-.3)
        self.assertAlmostEqual(m.change(m.change(.8,2.),.5),.8)
        row=m.scan(m.ZERO)
        self.assertGreater(row["fit"],1.)
        self.assertLessEqual(row["fixed"]["ratio"],row["fit"])
