from fractions import Fraction as F
import unittest

from . import loan
from ..continuity.inherit import compare


class Borrow(unittest.TestCase):
    def test_cells(self):
        self.assertEqual(len(loan.ENCODERS),9)
        self.assertEqual(len(loan.PAIRS),15)
        self.assertEqual({len(set(c)) for c in loan.ENCODERS},{4})

    def test_capacity(self):
        for z in (F(0),F(905,7497),F(1,2),F(1)):
            archive = compare(z)
            old = loan.optimize(z,kind="reserve")
            new = loan.optimize(z)
            self.assertEqual(old["score"],archive["scores"][2])
            self.assertEqual(new["score"],archive["scores"][-1 if z!=F(1,2) else 2])
            self.assertEqual(loan.optimize(z,F(1,2))["score"],old["score"])
            self.assertGreater(new["export"],0)
            self.assertEqual(new["event"],F(9,1024))
            self.assertEqual(len(set(loan.permutation(new))),12)

    def test_worthless_switch(self):
        self.assertEqual(loan.optimize(F(0),price="optional")["paid"],0)
        self.assertLessEqual(len(loan.catalog(3)),3)
        self.assertLessEqual(len(loan.catalog(4)),5)
