from fractions import Fraction as F
import unittest

from .channel import counts, physical
from .mark_study import comparison, posterior


class Pulse(unittest.TestCase):
    def test_cells(self):
        for d in (0,1):
            for m in (5,6):
                for b in (0,1):
                    for sign in (0,1):
                        for route in (0,2,3):
                            self.assertEqual(physical(route,d,m,sign,b),counts(route,d))

    def test_evidence(self):
        self.assertEqual(posterior(),(F(15,16),F(1),F(8,9)))

    def test_replay(self):
        case = comparison(F(0),F(0))
        self.assertGreater(case["full"],case["erased"])
        self.assertEqual(case["full"],case["one"])
        self.assertLess(case["replayed"],case["erased"])
        self.assertLess(case["full"],case["passive"])
        for w,e in ((F(1,2),F(0)),(F(0),F(1,2))):
            result = comparison(w,e)
            self.assertEqual(result["full"],result["erased"])
