from fractions import Fraction as F
import unittest

from . import loan
from .fifth_study import mixture, bound


class Fifth(unittest.TestCase):
    def test_combine(self):
        for code in loan.ENCODERS:
            for pair in loan.PAIRS:
                mat = mixture(code,pair)
                self.assertEqual(list(map(sum,zip(*mat))),[752]*4)
            for u,original in enumerate(code):
                col = [r[u] for r in mixture(code,loan.SWAP)]
                self.assertEqual(col[original^1],4*45)
                self.assertEqual(col[original],4*143)

    def test_key(self):
        for z in (F(0),F(15,12614),F(1,2),F(12599,12614),F(1)):
            control = loan.optimize(z,kind="reserve")["score"]
            self.assertEqual(bound(z),control)
