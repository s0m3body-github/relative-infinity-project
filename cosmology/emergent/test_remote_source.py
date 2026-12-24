"""Stationary source, normalized incoming scalar and the common probe."""
import unittest
from . import remote_source as r


class Source(unittest.TestCase):
    def test_limit(self):
        for typ in ("X","C","XC"):
            v = r.limit(typ,.15,768)
            self.assertLess(v["rate"],v["mechanical"])
            self.assertLess(v["mechanical"],1.)
            self.assertAlmostEqual(v["mechanical"],1/(1-v["centre"]/2),delta=1.e-8)

    def test_readout(self):
        v = r.trial("XC_strong_8_384_176")
        self.assertLess(v["mechanical"],.95)
        self.assertAlmostEqual(v["charge"],v["tail"],delta=2.e-8)
        self.assertLess(abs(v["energy_check"]),1.e-7)
        self.assertLess(v["q_error"],1.e-9)
        self.assertLess(abs(v["pressure"]),2.e-8)

    def test_separate(self):
        x,c = [r.trial(t+"_strong_32_384_176") for t in ("X","C")]
        self.assertGreater(x["rate"][0],c["rate"][0])
        self.assertGreater(x["mechanical"],c["mechanical"])
