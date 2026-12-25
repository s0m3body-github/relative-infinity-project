import unittest
from . import custody as c


class Custody(unittest.TestCase):
    def test_strip(self):
        import numpy as np
        a = np.array([[.999,0.],[0.,.980]])
        self.assertAlmostEqual(c.differences(a)[1],-.980**2)
        self.assertNotEqual(c.differences(a)[0],1.)

    def test_margin(self):
        states = c.p.advance(c.p.H)
        for loss in (0.,1.e-7):
            stored = c.p.isolated(c.p.c.GS[127])
            stored[0] *= 1-loss
            audit = c.challenge(127,stored,states)
            if not loss:
                self.assertFalse(audit["flags"])
            else:
                self.assertLess(audit["signed_margin"],1.e-8)
