"""Four settings, one read per site and no discarded trials."""
from fractions import Fraction as F
import unittest
from . import veto as lab


class Returns(unittest.TestCase):
    def test_projection(self):
        for i, setting in enumerate(lab.SETTINGS):
            for a, pr in lab.measure(setting, 1).items():
                self.assertAlmostEqual(pr, .25 if sum(a) % 2 == (i > 0) else 0.)

    def test_all_returns(self):
        self.assertEqual(lab.coefficients(F(1, 2), 0, 3), (F(7, 8), F(1, 8)))
        self.assertEqual(lab.coefficients(F(1), F(1, 2), 1), (0, 0))
        self.assertLess(lab.statistic(F(3, 4), 0, 1, 1), F(1, 2))
        self.assertGreater(lab.statistic(F(7, 8), 0, 1, 1), F(1, 2))

    def test_counterfeit(self):
        for mode in ("live", "bypass", "wire", "donor", "late", "goal", "cut"):
            self.assertEqual(lab.verify(3, F(1, 8), F(3, 4), mode, 3)["flags"], [])

    def test_receipt(self):
        self.assertEqual(lab.horizon(1)["needed"], 3)
        self.assertEqual(lab.horizon(2)["needed"], 4)
