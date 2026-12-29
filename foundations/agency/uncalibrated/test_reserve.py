from fractions import Fraction as F
import unittest

from .body import STARTS
from .reserve import dispatch,score,rest,shadow
from ..receipts.bridge import transit


class Refill(unittest.TestCase):
    def test_supply(self):
        for z in STARTS:
            self.assertEqual(rest(z,0),transit(z,0))
            if z[0]%2==0:
                self.assertEqual(shadow(transit(z,1)),transit(z,0))

    def test_gates(self):
        for z in ((8,8),(2,6),(4,1)):
            for d in (1,2,3):
                w,a,b = dispatch(z,d,True)
                self.assertEqual(w,shadow(a))
                self.assertLessEqual(sum(b.values()),sum(a.values()))
                s = score((w,a,b),d,0,0)
                self.assertLessEqual(s["donor"],s["wait"])
                if d==1:
                    self.assertEqual(s["intact"],s["donor"])
