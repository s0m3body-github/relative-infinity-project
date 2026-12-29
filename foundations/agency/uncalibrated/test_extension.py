from fractions import Fraction as F
import unittest

from .extension import continuation
from .reserve import dispatch,score


class Extended(unittest.TestCase):
    def test_alignment(self):
        for i in (18,39):
            eta = F(i,4000000)
            rows = dispatch((8,8),2,True)
            data = continuation(i)
            for n in (1,39,40,41,96,129):
                self.assertEqual(data["check"][n],score(rows,2,n,eta)["net"])
