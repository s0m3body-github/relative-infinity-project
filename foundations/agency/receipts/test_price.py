from fractions import Fraction as F
import unittest

from .contacts import H
from .price import certificate, outcomes


class Bound(unittest.TestCase):
    def test_paid_example(self):
        args = (2, 4), 1, H, False, False, 1
        trial = outcomes(*args, F(3, 4))
        self.assertEqual(trial["learn"][0], F(65599, 262144))
        self.assertEqual(trial["skip"][0], F(1, 4))
        self.assertGreaterEqual(trial["skip"][2], F(3, 16))
        self.assertLessEqual(trial["learn"][1], F(24579, 262144))
        cert = certificate(*args)
        self.assertTrue(cert["wins"])
        self.assertEqual(cert["station_cut"], 0)

    def test_unfunded(self):
        cert = certificate((1, 1), 3, F(1, 8), True, False, 3)
        self.assertFalse(cert["wins"])
        self.assertLessEqual(cert["oracle"][1], 0)
