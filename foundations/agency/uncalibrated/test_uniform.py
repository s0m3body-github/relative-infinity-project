from fractions import Fraction as F
import unittest

from .uniform import compare
from .reserve import dispatch,score


class Envelope(unittest.TestCase):
    def test_sensitivity(self):
        for eta,gate in ((F(1,10**5),True),(F(0),False)):
            rows = dispatch((8,8),2,gate)
            result = compare(rows,2,eta,gate)
            for i in (0,1,39,40,41,96):
                self.assertEqual(result["at"][i],score(rows,2,i,eta)["net"])
            self.assertFalse(result["wins"])
