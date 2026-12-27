from unittest import TestCase
from math import sqrt
from . import pair


class TwoRecords(TestCase):
    def test_equal_marginals(self):
        for f in (0.,.5,1.):
            for same in (True,False):
                row = pair.trial(f,1,int(same))
                self.assertFalse(row["flags"])
                self.assertAlmostEqual(row["bare"],.5+f/2**1.5)
                self.assertAlmostEqual(row["both"],.5+(1 if same else f*f)/2**1.5)

    def test_same_vacuum(self):
        self.assertAlmostEqual(pair.trial(0.,1,1)["both"],.5+sqrt(2)/4)
        self.assertAlmostEqual(pair.trial(0.,1,0)["both"],.5)
