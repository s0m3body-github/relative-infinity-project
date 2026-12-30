import unittest
from . import score as s


class Score(unittest.TestCase):
    def test_failed_first_bound(self):
        z=s.evaluate(.24,.25,1024)
        self.assertGreater(z["sample"],z["caps"])
        self.assertGreater(z["source"],.98645)
        self.assertLess(z["source"],z["white"])
        self.assertLess(z["white"],z["readout"])

    def test_cap(self):
        for b in (.18,.205,.28):
            x=s.evaluate(b,0.,256)
            self.assertAlmostEqual(x["first"],x["second"])
            self.assertAlmostEqual(x["source"],x["readout"])
            self.assertGreaterEqual(x["product"],x["sample"])

    def test_inactive_multiplier(self):
        # If the matched coefficient exceeds the multiplier, it remains.
        u=s.evaluate(.28,.1,128)
        self.assertLess(u["mu"],u["b"])
        self.assertAlmostEqual(u["second"],s.END+s.C*u["c"]+u["b"])

    def test_tilt(self):
        self.assertLess(s.evaluate(.206,0.,512)["white"],.987)
        self.assertGreater(s.evaluate(.16,.68,512)["product"],1.)
