from math import sqrt
import unittest
from . import latch as l


class Latch(unittest.TestCase):
    def test_one(self):
        for w in (1/3,.4,.5):
            z=l.one_side(w)
            self.assertLess(z["upper"]-z["achieved"],1e-8)
            self.assertLessEqual(z["achieved"],l.bounds(w)["kept"]+1e-12)
        self.assertAlmostEqual(l.one_side(1/3)["achieved"],2*(1+4/sqrt(3))/3)
        self.assertAlmostEqual(l.one_side(1/3)["t"],2/3)

    def test_edges(self):
        self.assertGreater(l.bounds(.4)["gap"],0.)
        for w in (.1,.30,.6,.9):
            self.assertAlmostEqual(l.bounds(w)["gap"],0.,places=7)

    def test_blind(self):
        v=l.paths(.8)
        self.assertAlmostEqual(v["clear"]["second"],v["clear"]["first"])
        for k in ("overwrite","ignore","drop","write","fresh","hidden"):
            self.assertAlmostEqual(v[k]["first"],v["clear"]["first"])
        self.assertAlmostEqual(v["overwrite"]["second"],v["clear"]["second"]/2)
        self.assertAlmostEqual(v["hidden"]["second"],v["clear"]["second"])
        self.assertAlmostEqual(v["leak"]["second"],v["clear"]["second"])
        self.assertAlmostEqual(v["fresh"]["second"],0.)
        for k in ("ignore","drop","overwrite"):
            self.assertLessEqual(v[k]["second"],2.)
