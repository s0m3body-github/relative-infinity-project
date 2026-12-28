from fractions import Fraction as F
import unittest

from .reset import B
from .lag import pair, excess, compare


class Timing(unittest.TestCase):
    def test_intervention(self):
        for u in (F(0),F(1),F(1,2),F(499,500)):
            for mode in ("full","hit","life"):
                self.assertEqual(pair(mode,u,1,True),pair(mode,u,1,False))
                self.assertEqual(pair(mode,u,2,True)==pair(mode,u,2,False),u in (0,1))

    def test_crossing(self):
        z = compare("full",F(499,500))
        self.assertGreater(z["memory"],B**21)
        self.assertEqual(z["drift"],B**21)
        self.assertLess(z["mismatched"],B**21)

    def test_prior(self):
        for keep in (False,True):
            self.assertEqual(excess(22,F(1,2),keep),0)
            self.assertGreater(excess(23,F(1,2),keep),0)
