"""Predictions issued before the switch calculation."""
from fractions import Fraction as F
import unittest

from .switch import experiment, tickets, optimum


class Deployment(unittest.TestCase):
    def test_paid_information_expires(self):
        for p in (F(1, 8), F(1, 2)):
            z = experiment((5, 4), (8, 8), 3, p, True, False)
            self.assertLess(z["frozen"][0], z["skip"][0])
            self.assertTrue(0 < z["cut"] < 1)
            self.assertEqual(z["late"][0], z["frozen"][1])
            self.assertEqual(z["late"][1:], z["intact"][1:])

    def test_known_types(self):
        for p in (F(0), F(1)):
            self.assertIsNone(experiment((5, 4), (8, 8), 3, p, True, True)["cut"])

    def test_delayed_observation(self):
        args = (3, 4), (8, 8), 1, F(2, 5), False, True
        early = optimum(*args, F(0))
        self.assertEqual(early[0], F(1, 2))
        tree = ("keep", "send")
        a = tickets(*args, tree)
        b = tickets(*args, tree, late=True)
        self.assertEqual(a[1:], b[1:])
        self.assertLess(a[0], F(1, 2))
        self.assertEqual(b[0], F(11, 20))
