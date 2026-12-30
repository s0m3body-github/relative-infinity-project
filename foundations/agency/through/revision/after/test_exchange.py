from math import sqrt
import unittest
from . import exchange as e


class Exchange(unittest.TestCase):
    def test_primary(self):
        z = e.limits(.5,1/3)
        for key in ("record","prior"):
            self.assertAlmostEqual(z[key],2*sqrt(10)/3)
        self.assertAlmostEqual(z["kept"], (4+2*sqrt(2))/3)
        self.assertAlmostEqual(z["local_first"], z["kept"])
        self.assertLess(z["split"], z["kept"])
        self.assertLess(e.limits(.5,.47)["broad"],e.limits(.5,.47)["kept"])

    def test_endpoints(self):
        for q in (0.,1.):
            for w in (.1,.45,.8):
                r = e.limits(q,w)
                self.assertAlmostEqual(r["kept"],r["record"])

    def test_direct(self):
        for q in (.30,.50,.72):
            for eta in (0.,.45,.8,1.):
                for mode in e.MODES:
                    r=e.direct(q,eta,mode)
                    self.assertAlmostEqual(r["prob"],1.)
                    self.assertLess(r["change"],1e-12)
                    a,b=e.expected(q,eta,mode)
                    self.assertAlmostEqual(r["first"],a)
                    self.assertAlmostEqual(r["second"],b)

    def test_old_cases(self):
        self.assertTrue(e.trial("30")["old"]["beats_record"])
        self.assertFalse(e.trial("50")["old"]["beats_record"])
        self.assertTrue(e.trial("72")["old"]["early_beats_kept"])
        self.assertLess(e.d.quality(32),0.)

    def test_returns(self):
        for q in (.3,.5):
            r=e.direct(q,.8,"return")
            self.assertAlmostEqual(r["second"],e.direct(q,.8,"keep")["second"])
            self.assertGreater(r["second"],e.direct(q,.8,"write")["second"])
            self.assertAlmostEqual(e.direct(q,.8,"fresh")["second"],0.)
