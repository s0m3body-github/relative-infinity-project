"""Boundary normalization, independent sources and the first finite-range term."""
import unittest
from . import collective as c


class Collective(unittest.TestCase):
    def test_limit(self):
        for L in (96,384,768):
            m = c.r.limit("XC",.15,L)
            self.assertAlmostEqual(c.convert(m["mechanical"],L),m["rate"],places=13)
        self.assertAlmostEqual(c.convert(.8),2/3)

    def test_single(self):
        for t in ("X","A","B","C"):
            a = c.TYPES[t][0]
            self.assertAlmostEqual(c.distance(t),2*(c.np.sin(a)+a*c.np.cos(a)),places=9)
        self.assertAlmostEqual(c.distance("XX"),4*c.distance("X"),places=9)

    def test_duplicate(self):
        v = c.trial("XX_strong_32_384_176")
        self.assertLess(abs(v["difference"]),1.e-10)
        self.assertLess(abs(v["charge"]-v["tail"]),1.e-7)
        self.assertLess(abs(v["rate"][0]-.83843449),.0002)
        self.assertNotIn("XX",c.b.TYPES)
